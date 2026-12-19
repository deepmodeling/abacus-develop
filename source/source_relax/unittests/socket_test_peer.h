#ifndef ABACUS_SOCKET_TEST_PEER_H
#define ABACUS_SOCKET_TEST_PEER_H

#ifdef __MPI
#include "source_base/parallel_global.h"
#endif
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <sys/socket.h>
#include <sys/un.h>
#include <sys/wait.h>
#include <unistd.h>
#include <vector>

namespace
{
constexpr std::size_t kIpiHeaderLen = 12;

std::string errno_message(const std::string &prefix) { return prefix + ": " + std::strerror(errno); }

void send_all(const int fd, const void *data, const std::size_t nbytes)
{
    const char *cursor = static_cast<const char *>(data);
    std::size_t done = 0;
    while (done < nbytes)
    {
#ifdef MSG_NOSIGNAL
        const int flags = MSG_NOSIGNAL;
#else
        const int flags = 0;
#endif
        const ssize_t sent = ::send(fd, cursor + done, nbytes - done, flags);
        if (sent < 0)
        {
            if (errno == EINTR)
            {
                continue;
            }
            throw std::runtime_error(errno_message("send failed"));
        }
        if (sent == 0)
        {
            throw std::runtime_error("send returned zero");
        }
        done += static_cast<std::size_t>(sent);
    }
}

template <typename T>
void send_value(const int fd, const T &value)
{
    send_all(fd, &value, sizeof(value));
}

void send_header(const int fd, const std::string &header)
{
    std::string padded = header;
    padded.resize(kIpiHeaderLen, ' ');
    send_all(fd, padded.data(), padded.size());
}

bool receive_bytes(int fd, void *data, std::size_t size)
{
    char *buffer = static_cast<char *>(data);
    std::size_t done = 0;
    while (done < size)
    {
        const ssize_t received = ::recv(fd, buffer + done, size - done, 0);
        if (received == 0 || (received < 0 && errno == ECONNRESET))
        {
            if (done == 0)
            {
                return false;
            }
            throw std::runtime_error("socket closed during response");
        }
        if (received < 0)
        {
            if (errno == EINTR)
            {
                continue;
            }
            throw std::runtime_error(errno_message("receive failed"));
        }
        done += static_cast<std::size_t>(received);
    }
    return true;
}

std::string read_header_or_close(int fd)
{
    char header[kIpiHeaderLen];
    if (!receive_bytes(fd, header, sizeof(header)))
    {
        return "";
    }
    std::string value(header, sizeof(header));
    while (!value.empty() && value.back() == ' ')
    {
        value.pop_back();
    }
    return value;
}

class UnixSocketServer
{
  public:
    UnixSocketServer()
    {
        char dir_template[] = "/tmp/abacus_socket_driver_test_XXXXXX";
        char *made_dir = ::mkdtemp(dir_template);
        if (made_dir == nullptr)
        {
            throw std::runtime_error(errno_message("mkdtemp failed"));
        }
        dir_ = made_dir;
        path_ = dir_ + "/ipi.sock";

        listen_fd_ = ::socket(AF_UNIX, SOCK_STREAM, 0);
        if (listen_fd_ < 0)
        {
            throw std::runtime_error(errno_message("socket failed"));
        }

        sockaddr_un address;
        std::memset(&address, 0, sizeof(address));
        address.sun_family = AF_UNIX;
        std::strncpy(address.sun_path, path_.c_str(), sizeof(address.sun_path) - 1);
        if (::bind(listen_fd_, reinterpret_cast<sockaddr *>(&address), sizeof(address)) != 0)
        {
            throw std::runtime_error(errno_message("bind failed"));
        }
        if (::listen(listen_fd_, 1) != 0)
        {
            throw std::runtime_error(errno_message("listen failed"));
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
            throw std::runtime_error(errno_message("accept failed"));
        }
        return fd;
    }

  private:
    int listen_fd_ = -1;
    std::string dir_;
    std::string path_;
};

struct DriverResult
{
    int exit_code = -1;
    std::string diagnostic;
};

struct ForceResponse
{
    std::string header;
    double energy_hartree = 0.0;
    std::int32_t nat = 0;
    std::vector<double> forces_hartree_per_bohr;
    std::vector<double> virial_wire_hartree;
    std::string extra;
};

void send_positions(const int fd, const double x)
{
    const double identity[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    const std::int32_t nat = 1;
    const double position[3] = {x, 0.0, 0.0};
    send_header(fd, "POSDATA");
    send_all(fd, identity, sizeof(identity));
    send_all(fd, identity, sizeof(identity));
    send_value(fd, nat);
    send_all(fd, position, sizeof(position));
}

void send_charge(const int fd, const double nelect)
{
    const std::int32_t flags = 0;
    send_header(fd, "CHGDATA");
    send_value(fd, nelect);
    send_value(fd, flags);
}

void send_init(int fd, const std::string &metadata)
{
    const std::int32_t replica = 0;
    const std::int32_t bytes = static_cast<std::int32_t>(metadata.size());
    send_header(fd, "INIT");
    send_value(fd, replica);
    send_value(fd, bytes);
    send_all(fd, metadata.data(), metadata.size());
}

std::string query_status(int fd)
{
    send_header(fd, "STATUS");
    return read_header_or_close(fd);
}

void read_all(const int fd, void *data, const std::size_t nbytes)
{
    if (!receive_bytes(fd, data, nbytes))
    {
        throw std::runtime_error("socket closed while reading response");
    }
}

template <typename T>
T read_value(const int fd)
{
    T value;
    read_all(fd, &value, sizeof(value));
    return value;
}

std::vector<double> read_doubles(const int fd, const std::size_t count)
{
    std::vector<double> values(count);
    const std::size_t bytes = count * sizeof(double);
    read_all(fd, values.data(), bytes);
    return values;
}

ForceResponse request_forces(int fd)
{
    send_header(fd, "GETFORCE");
    ForceResponse response;
    response.header = read_header_or_close(fd);
    if (response.header.empty())
    {
        return response;
    }
    response.energy_hartree = read_value<double>(fd);
    response.nat = read_value<std::int32_t>(fd);
    const std::size_t components = 3 * response.nat;
    response.forces_hartree_per_bohr = read_doubles(fd, components);
    response.virial_wire_hartree = read_doubles(fd, 9);
    const std::int32_t extra_bytes = read_value<std::int32_t>(fd);
    if (extra_bytes < 0)
    {
        throw std::runtime_error("negative extras length");
    }
    response.extra.resize(static_cast<std::size_t>(extra_bytes));
    if (!response.extra.empty())
    {
        read_all(fd, &response.extra[0], response.extra.size());
    }
    return response;
}

double read_extra_number(const std::string &extra, const std::string &field)
{
    const std::string key = "\"" + field + "\":";
    const std::string::size_type offset = extra.find(key);
    if (offset == std::string::npos)
    {
        const std::string message = "missing GETFORCE field: " + field;
        throw std::runtime_error(message);
    }
    const std::string::size_type value_begin = offset + key.size();
    const std::string value_text = extra.substr(value_begin);
    return std::stod(value_text);
}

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
            throw std::runtime_error(errno_message("pipe read failed"));
        }
        output.append(buffer, static_cast<std::size_t>(nread));
    }
    return output;
}

DriverResult run_driver_session(const std::function<void()> &driver_action, const std::function<void(int)> &peer_action)
{
    UnixSocketServer server;
    int output_pipe[2];
    if (::pipe(output_pipe) != 0)
    {
        throw std::runtime_error(errno_message("pipe failed"));
    }

    const pid_t child = ::fork();
    if (child < 0)
    {
        ::close(output_pipe[0]);
        ::close(output_pipe[1]);
        throw std::runtime_error(errno_message("fork failed"));
    }
    if (child == 0)
    {
        ::close(output_pipe[0]);
        ::dup2(output_pipe[1], STDOUT_FILENO);
        ::dup2(output_pipe[1], STDERR_FILENO);
        ::close(output_pipe[1]);
        ::setenv("ABACUS_SOCKET_ADDRESS", server.address().c_str(), 1);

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
    DriverResult result;
    std::exception_ptr peer_error;
    int peer_fd = -1;
    try
    {
        peer_fd = server.accept_once();
        timeval timeout;
        timeout.tv_sec = 5;
        timeout.tv_usec = 0;
        if (::setsockopt(peer_fd, SOL_SOCKET, SO_RCVTIMEO, &timeout, sizeof(timeout)) != 0)
        {
            throw std::runtime_error(errno_message("setsockopt failed"));
        }
        peer_action(peer_fd);
    }
    catch (...)
    {
        peer_error = std::current_exception();
    }
    if (peer_fd >= 0)
    {
        ::close(peer_fd);
    }

    result.diagnostic = read_pipe(output_pipe[0]);
    ::close(output_pipe[0]);
    int status = 0;
    while (::waitpid(child, &status, 0) < 0)
    {
        if (errno != EINTR)
        {
            throw std::runtime_error(errno_message("waitpid failed"));
        }
    }
    if (WIFEXITED(status))
    {
        result.exit_code = WEXITSTATUS(status);
    }

    if (peer_error)
    {
        std::rethrow_exception(peer_error);
    }
    return result;
}

} // namespace

#endif
