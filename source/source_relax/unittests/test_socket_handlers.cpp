#include "source_base/constants.h"
#include "test_socket_driver.h"
#ifdef __MPI
#include "source_base/parallel_global.h"
#endif

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <cstdlib>
#include <cstring>
#include <exception>
#include <iostream>
#include <limits>
#include <signal.h>
#include <stdexcept>
#include <sys/socket.h>
#include <sys/un.h>
#include <sys/wait.h>
#include <unistd.h>

namespace SocketTest
{
namespace
{
class UnixSocketServer
{
  public:
    UnixSocketServer()
    {
        sockaddr_un address = {};
        const std::string filename = "/ipi.sock";
        dir_ = testing::TempDir() + "abacus_socket_XXXXXX";
        if (dir_.size() + filename.size() >= sizeof(address.sun_path))
        {
            throw std::runtime_error("socket path exceeds UNIX address length");
        }
        if (::mkdtemp(&dir_[0]) == nullptr)
        {
            throw socket_error("mkdtemp failed");
        }
        path_ = dir_ + filename;

        listen_fd_ = ::socket(AF_UNIX, SOCK_STREAM, 0);
        if (listen_fd_ < 0)
        {
            throw socket_error("socket failed");
        }

        address.sun_family = AF_UNIX;
        const std::size_t path_bytes = path_.size() + 1;
        std::memcpy(address.sun_path, path_.c_str(), path_bytes);
        if (::bind(listen_fd_, reinterpret_cast<sockaddr *>(&address), sizeof(address)) != 0)
        {
            throw socket_error("bind failed");
        }
        if (::listen(listen_fd_, 1) != 0)
        {
            throw socket_error("listen failed");
        }
    }

    ~UnixSocketServer()
    {
        if (listen_fd_ >= 0)
        {
            ::close(listen_fd_);
        }
        if (!path_.empty())
        {
            ::unlink(path_.c_str());
        }
        if (!dir_.empty())
        {
            ::rmdir(dir_.c_str());
        }
    }

    UnixSocketServer(const UnixSocketServer &) = delete;
    UnixSocketServer &operator=(const UnixSocketServer &) = delete;

    std::string address() const { return path_ + ":UNIX"; }

    int accept_once() const
    {
        const int fd = ::accept(listen_fd_, nullptr, nullptr);
        if (fd < 0)
        {
            throw socket_error("accept failed");
        }
        return fd;
    }

  private:
    int listen_fd_ = -1;
    std::string dir_;
    std::string path_;
};

std::string read_pipe(const int fd)
{
    std::string output;
    char buffer[512];
    while (true)
    {
        const ssize_t nread = ::read(fd, buffer, sizeof(buffer));
        if (nread == 0)
        {
            break;
        }
        if (nread < 0)
        {
            if (errno == EINTR)
            {
                continue;
            }
            throw socket_error("pipe read failed");
        }
        output.append(buffer, static_cast<std::size_t>(nread));
    }
    return output;
}
} // namespace

DriverResult run_session(const std::function<void()> &driver_action, const std::function<void(int)> &peer_action)
{
    UnixSocketServer server;
    int output_pipe[2];
    if (::pipe(output_pipe) != 0)
    {
        throw socket_error("pipe failed");
    }

    const pid_t child = ::fork();
    if (child < 0)
    {
        ::close(output_pipe[0]);
        ::close(output_pipe[1]);
        throw socket_error("fork failed");
    }
    if (child == 0)
    {
        ::close(output_pipe[0]);
        ::dup2(output_pipe[1], STDOUT_FILENO);
        ::dup2(output_pipe[1], STDERR_FILENO);
        ::close(output_pipe[1]);
        const std::string endpoint = server.address();
        const int overwrite = 1;
        ::setenv("ABACUS_SOCKET_ADDRESS", endpoint.c_str(), overwrite);

        // The socket peer stays outside MPI; each child owns its MPI runtime.
#ifdef __MPI
        int argc = 0;
        char **argv = nullptr;
        int processes = 1;
        int threads = 1;
        int rank = 0;
        Parallel_Global::read_pal_param(argc, argv, processes, threads, rank);
        // This fixture does not split the DFT communicators; finalize_mpi must not free them.
        POOL_WORLD = MPI_COMM_NULL;
        KP_WORLD = MPI_COMM_NULL;
        INT_BGROUP = MPI_COMM_NULL;
        BP_WORLD = MPI_COMM_NULL;
        GRID_WORLD = MPI_COMM_NULL;
        DIAG_WORLD = MPI_COMM_NULL;
#endif
        driver_action();
#ifdef __MPI
        Parallel_Global::finalize_mpi();
#endif
        std::cout.flush();
        std::cerr.flush();
        ::_exit(0);
    }

    ::close(output_pipe[1]);
    DriverResult session;
    std::exception_ptr peer_error;
    // A rejected request can close the socket while the parent is writing.
    // Report EPIPE to the test and leave the child's signal handling unchanged.
    struct sigaction ignore_pipe = {};
    struct sigaction old_pipe = {};
    ignore_pipe.sa_handler = SIG_IGN;
    ::sigemptyset(&ignore_pipe.sa_mask);
    int installed = -1;
    int peer_fd = -1;
    try
    {
        peer_fd = server.accept_once();
        timeval timeout;
        timeout.tv_sec = 5;
        timeout.tv_usec = 0;
        if (::setsockopt(peer_fd, SOL_SOCKET, SO_RCVTIMEO, &timeout, sizeof(timeout)) != 0)
        {
            throw socket_error("setsockopt failed");
        }
        installed = ::sigaction(SIGPIPE, &ignore_pipe, &old_pipe);
        if (installed != 0)
        {
            throw socket_error("sigaction failed");
        }
        peer_action(peer_fd);
    }
    catch (...)
    {
        peer_error = std::current_exception();
    }
    if (installed == 0)
    {
        ::sigaction(SIGPIPE, &old_pipe, nullptr);
    }
    if (peer_fd >= 0)
    {
        ::close(peer_fd);
    }

    session.diagnostic = read_pipe(output_pipe[0]);
    ::close(output_pipe[0]);
    int status = 0;
    while (::waitpid(child, &status, 0) < 0)
    {
        if (errno != EINTR)
        {
            throw socket_error("waitpid failed");
        }
    }
    if (WIFEXITED(status))
    {
        session.exit_code = WEXITSTATUS(status);
    }

    if (peer_error)
    {
        std::rethrow_exception(peer_error);
    }
    return session;
}

TEST(SocketDriverTest, PublicDriverBindsRequestAndReturnsWindowFeedback)
{
    const DriverResult session = run_cp_session(
        [](const int fd)
        {
            const double counts[] = {8.25, 7.75};
            const double positions[] = {0.0, 0.125};
            for (int frame = 0; frame < 2; ++frame)
            {
                EXPECT_EQ("READY", query_status(fd));
                send_charge(fd, counts[frame]);
                EXPECT_EQ("READY", query_status(fd));
                send_positions(fd, positions[frame]);
                for (int query = 0; query < 2; ++query)
                {
                    EXPECT_EQ("HAVEDATA", query_status(fd));
                }
                const ForceResponse response = request_forces(fd);
                EXPECT_EQ("FORCEREADY", response.header);
                EXPECT_DOUBLE_EQ((4.0 + positions[frame] + counts[frame]) * 0.5, response.energy_hartree);
                ASSERT_EQ(3u, response.forces_ha_bohr.size());
                EXPECT_DOUBLE_EQ(2.0 + positions[frame], response.forces_ha_bohr[0]);
                const double fermi_eV = (positions[frame] - 0.25) * ModuleBase::Ry_to_eV;
                const double reference_eV = 0.25 * ModuleBase::Ry_to_eV;
                const double workfunction_eV = reference_eV - fermi_eV;
                EXPECT_DOUBLE_EQ(counts[frame], extra_number(response.extra, "nelect"));
                EXPECT_DOUBLE_EQ(fermi_eV, extra_number(response.extra, "fermi_level_eV"));
                EXPECT_DOUBLE_EQ(reference_eV, extra_number(response.extra, "electrostatic_reference_eV"));
                EXPECT_DOUBLE_EQ(workfunction_eV, extra_number(response.extra, "workfunction_eV"));
                EXPECT_THAT(response.extra, testing::HasSubstr("\"scf_converged\":true"));
            }
            EXPECT_EQ("READY", query_status(fd));
            send_header(fd, "EXIT");
            EXPECT_EQ("", read_header(fd));
        },
        ElectronicFailure::None,
        ",potential_average_axis:z,potential_average_min_A:0.125,potential_average_max_A:0.375");
    EXPECT_EQ(0, session.exit_code);
    EXPECT_THAT(session.diagnostic, testing::HasSubstr("CP calls: 2 runners"));
}

TEST(SocketDriverTest, ConstantPotentialPositionRequiresFreshCharge)
{
    const DriverResult session = run_cp_session(
        [](const int fd)
        {
            send_header(fd, "POSDATA");
            EXPECT_EQ("", read_header(fd));
        },
        ElectronicFailure::None, "");
    EXPECT_NE(0, session.exit_code);
    EXPECT_THAT(session.diagnostic, testing::HasSubstr("constant-potential POSDATA requires one fresh CHGDATA"));
}

TEST(SocketDriverTest, FailedElectronicFrameCannotReturnPreviousFeedback)
{
    const DriverResult session = run_cp_session(
        [](const int fd)
        {
            send_charge(fd, 8.25);
            send_positions(fd, 0.0);
            const ForceResponse first = request_forces(fd);
            EXPECT_EQ("FORCEREADY", first.header);
            EXPECT_THAT(first.extra, testing::HasSubstr("\"nelect\":8.25"));
            send_charge(fd, 7.75);
            send_positions(fd, 0.125);
            EXPECT_EQ("", read_header(fd));
        },
        ElectronicFailure::SecondFrame, "");
    EXPECT_NE(0, session.exit_code);
    EXPECT_THAT(session.diagnostic, testing::HasSubstr("SCF did not converge"));
}

TEST(SocketDriverTest, ConsumedFrameCannotBeReturnedTwice)
{
    const DriverResult session = run_frame(
        kConverged, kForces, kNoStress,
        [](const int fd)
        {
            request_forces(fd);
            send_header(fd, "GETFORCE");
            EXPECT_EQ("", read_header(fd));
        });
    EXPECT_NE(0, session.exit_code);
    EXPECT_THAT(session.diagnostic, testing::HasSubstr("GETFORCE requires HAVEDATA"));
}

TEST(SocketDriverTest, OrdinaryExitMayDiscardUnconsumedFrame)
{
    const DriverResult session = run_frame(
        kConverged, kForces, kNoStress,
        [](const int fd)
        {
            EXPECT_EQ("HAVEDATA", query_status(fd));
            send_header(fd, "EXIT");
            EXPECT_EQ("", read_header(fd));
        });
    EXPECT_EQ(0, session.exit_code);
}

TEST(SocketDriverTest, ConstantPotentialExitRequiresCompletedRequest)
{
    enum class ExitState
    {
        UnreadResult,
        PendingCharge,
        Ready
    };
    const ExitState phases[] = {ExitState::UnreadResult, ExitState::PendingCharge, ExitState::Ready};
    for (const ExitState phase : phases)
    {
        const DriverResult session = run_cp_session(
            [phase](const int fd)
            {
                if (phase != ExitState::Ready)
                {
                    send_charge(fd, 8.25);
                }
                const char *expected_status = "READY";
                if (phase == ExitState::UnreadResult)
                {
                    send_positions(fd, 0.0);
                    expected_status = "HAVEDATA";
                }
                EXPECT_EQ(expected_status, query_status(fd));
                send_header(fd, "EXIT");
                EXPECT_EQ("", read_header(fd));
            },
            ElectronicFailure::None, "");
        if (phase == ExitState::Ready)
        {
            EXPECT_EQ(0, session.exit_code);
        }
        else
        {
            EXPECT_NE(0, session.exit_code);
            EXPECT_THAT(session.diagnostic, testing::HasSubstr("EXIT with an unfinished request/result"));
        }
    }
}

TEST(SocketDriverTest, BlankHeaderCannotDiscardPendingChargeOrResult)
{
    for (const bool evaluated : {false, true})
    {
        const DriverResult session = run_cp_session(
            [evaluated](const int fd)
            {
                send_charge(fd, 8.25);
                if (evaluated)
                {
                    send_positions(fd, 0.0);
                }
                const char *expected = evaluated ? "HAVEDATA" : "READY";
                EXPECT_EQ(expected, query_status(fd));
                send_header(fd, "");
                EXPECT_EQ("", read_header(fd));
            },
            ElectronicFailure::None, "");
        EXPECT_NE(0, session.exit_code);
        EXPECT_THAT(session.diagnostic, testing::HasSubstr("blank i-PI header"));
    }
}

TEST(SocketDriverTest, InvalidNextFrameCannotReturnPreviousResults)
{
    const DriverResult session = run_frame(
        kConverged, kForces, kNoStress,
        [](const int fd)
        {
            request_forces(fd);
            const double invalid_x = std::numeric_limits<double>::quiet_NaN();
            send_positions(fd, invalid_x);
            EXPECT_EQ("", read_header(fd));
        });
    EXPECT_NE(0, session.exit_code);
    EXPECT_THAT(session.diagnostic, testing::HasSubstr("finite"));
}
} // namespace SocketTest
