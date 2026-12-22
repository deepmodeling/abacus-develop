#include "test_socket_driver.h"
#include "for_test.h"
#include "source_base/constants.h"
#include "source_esolver/esolver.h"
#include "source_estate/electronic_control.h"
#include "source_estate/module_pot/elpot.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_io/module_parameter/system_parameter.h"
#include "source_relax/socket_cp.h"
#include "source_relax/socket_driver.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <unistd.h>

int XC_Functional::func_type = 2;

// All cells in this socket fixture are cubic. The grid and geometry tests live in source_estate.
double elecstate::checked_window_height(
    const UnitCell &cell,
    int,
    double,
    double)
{
    return cell.lat0 * ModuleBase::BOHR_TO_A;
}

namespace SocketTest
{
void init_cell(UnitCell &ucell)
{
    ucell.lat0 = 1.0;
    ucell.latvec.Identity();
    ucell.omega = 1.0;
    ucell.ntype = 1;
    ucell.nat = 1;
    ucell.atoms[0].na = 1;
    ucell.atoms[0].tau.resize(1);
    ucell.atoms[0].taud.resize(1);
    ucell.atoms[0].dis.resize(1);
}

namespace
{
constexpr int kGga = 2;
constexpr int kFirstStep = 0;

class FrameESolver : public ModuleESolver::ESolver
{
  public:
    explicit FrameESolver(const bool converged) : converged_(converged) {}

    void before_all_runners(BaseCell &, const Input_para &) override {}

    void runner(BaseCell &cell, const int step) override
    {
        UnitCell &ucell = dynamic_cast<UnitCell &>(cell);
        position_ = ucell.atoms[0].tau[0].x;
        this->conv_esolver = converged_ && step == 0;
    }

    void after_all_runners(BaseCell &) override {}

    double cal_energy() override { return 4.0 + position_; }

    void cal_force(BaseCell &cell, ModuleBase::matrix &force) override
    {
        const int nat = dynamic_cast<UnitCell &>(cell).nat;
        force.create(nat, 3);
        force(0, 0) = 4.0 + 2.0 * position_;
    }

    void cal_stress(BaseCell &, ModuleBase::matrix &stress) override
    {
        stress.create(3, 3);
        stress(0, 0) = 2.0 + 3.0 * position_;
        stress(1, 1) = 2.0;
        stress(2, 2) = 2.0;
    }

  private:
    double position_ = 0.0;
    bool converged_;
};

class ControlledESolver : public FrameESolver, public elecstate::ElectronicSlot
{
  public:
    explicit ControlledESolver(const ElectronicFailure failure) : FrameESolver(kConverged), failure_(failure) {}

    void runner(BaseCell &cell, const int step) override
    {
        if (electronic_step == nullptr || electronic_step->request_applied || electronic_step->result_ready)
        {
            throw std::runtime_error("each runner needs one fresh electronic request");
        }
        if (failure_ != ElectronicFailure::IgnoreRequest)
        {
            nelect = electronic_step->requested_nelect;
            electronic_step->request_applied = true;
            ++control_count;
        }
        FrameESolver::runner(cell, step);
        ++runner_count;
        conv_esolver = failure_ != ElectronicFailure::SecondFrame || step == 0;
    }

    double cal_energy() override { return FrameESolver::cal_energy() + nelect; }

    void cal_force(BaseCell &cell, ModuleBase::matrix &force) override
    {
        FrameESolver::cal_force(cell, force);
        elecstate::ElectronicStep *electronic = electronic_step;
        if (!electronic || !electronic->request_applied || electronic->result_ready || !conv_esolver)
        {
            throw std::runtime_error("electronic result requires one converged request");
        }
        if (failure_ == ElectronicFailure::MissingResult)
        {
            return;
        }
        electronic->occupied_nelect = nelect;
        electronic->fermi_ry = -0.125;
        if (electronic->axis >= 0)
        {
            if (electronic->axis != 1 || electronic->minimum_A != 0.125 || electronic->maximum_A != 0.375)
            {
                throw std::runtime_error("solver received the wrong potential window");
            }
            electronic->reference_ry = 0.25;
        }
        electronic->result_ready = true;
        ++feedback_count;
    }

    double nelect = 0.0;
    int control_count = 0;
    int runner_count = 0;
    int feedback_count = 0;

  private:
    ElectronicFailure failure_;
};

void init_cp_input(Input_para &input)
{
    input.cal_force = true;
    input.cal_stress = false;
    input.symmetry = "0";
    input.esolver_type = "ksdft";
    input.basis_type = "pw";
    input.device = "cpu";
    input.precision = "double";
    input.nspin = 1;
    input.nbands = 8;
    input.smearing_method = "gaussian";
}

bool run_driver(FrameESolver &solver, const Input_para &input)
{
    UnitCell cell;
    init_cell(cell);
    System_para system;
    std::ofstream running("/dev/null");
    Socket_Driver driver;
    return driver.socket_driver(&solver, cell, input, system, running);
}
} // namespace

DriverResult run_frame(
    const bool converged,
    const bool cal_force,
    const bool cal_stress,
    const std::function<void(int)> &peer_action)
{
    return run_session(
        [converged, cal_force, cal_stress]()
        {
            Input_para input;
            input.cal_force = cal_force;
            input.cal_stress = cal_stress;
            FrameESolver solver(converged);
            if (!run_driver(solver, input))
            {
                throw std::runtime_error("ordinary socket driver reported no completed frame");
            }
        },
        [&peer_action](const int fd)
        {
            send_init(fd, "");
            send_positions(fd, 0.0);
            peer_action(fd);
        });
}

DriverResult run_cp_session(
    const std::function<void(int)> &peer_action, const ElectronicFailure failure, const std::string &init_options)
{
    return run_session(
        [failure]()
        {
            Input_para input;
            init_cp_input(input);
            if (failure == ElectronicFailure::MissingSlot)
            {
                FrameESolver solver(kConverged);
                run_driver(solver, input);
                return;
            }
            ControlledESolver solver(failure);
            run_driver(solver, input);
            if (solver.electronic_step != nullptr)
            {
                throw std::runtime_error("completed electronic request remained bound to the solver");
            }
            std::cout << "CP calls: " << solver.control_count << " controls, " << solver.runner_count << " runners, "
                      << solver.feedback_count << " collections\n";
        },
        [&init_options, &peer_action](const int fd)
        {
            EXPECT_EQ("NEEDINIT", query_status(fd));
            const std::string metadata = "NELECT:8,neutral_electrons:8" + init_options;
            send_init(fd, metadata);
            peer_action(fd);
        });
}

TEST(SocketDriverTest, RejectsInvalidInputBeforeRunningElectronicStep)
{
    UnitCell cell;
    init_cell(cell);
    Input_para input;
    System_para system;
    init_cp_input(input);
    ControlledESolver solver(ElectronicFailure::None);
    elecstate::ElectronicStep request;
    request.requested_nelect = 8.25;
    SocketCP::ScopedElectronicStep binding(&solver, &request);

    constexpr int next_step = 1;
    int functional = kGga;
    // WARNING_QUIT reports to stdout. Only the test child exits.
    const std::function<void(const char *)> reject = [&](const char *reason)
    {
        EXPECT_EXIT(
            {
                ::dup2(STDERR_FILENO, STDOUT_FILENO);
                SocketCP::run_electronic_step(solver, cell, request, input, system, functional, kFirstStep);
            },
            testing::ExitedWithCode(1), reason);
    };
    input.assume_isolated = "makov-payne";
    reject("energy-only Makov-Payne");
    input.assume_isolated = "none";
    input.dft_plus_u = 2;
    reject("dft_plus_u=1");
    input.dft_plus_u = 0;
    input.nbands = 4;
    reject("exceeds band capacity");
    input.nbands = 8;
    input.smearing_method = "fixed";
    for (double invalid : {8.25, 7.0, 8.000000001, 7.999999999})
    {
        request.requested_nelect = invalid;
        reject("smearing occupation");
    }
    input.nspin = 2;
    request.requested_nelect = 7.0;
    reject("smearing occupation");
    system.two_fermi = true;
    input.nupdown = 1.0;
    request.requested_nelect = 8.0; // 4.5 up, 3.5 down
    reject("smearing occupation");
    system.two_fermi = false;
    input.nspin = 1;
    input.nupdown = 0.0;
    request.requested_nelect = 8.25;
    input.smearing_method = "gaussian";
    system.use_uspp = true;
    reject("norm-conserving");
    system.use_uspp = false;
    system.two_fermi = true;
    reject("two_fermi");
    system.two_fermi = false;
    functional = 0;
    reject("exchange-correlation");
    functional = kGga;

    input.basis_type = "lcao";
    for (const char *backend : {"pexsi", "cusolver", "cusolvermp"})
    {
        SCOPED_TRACE(backend);
        input.ks_solver = backend;
        reject("CPU eigensolver");
    }
    input.ks_solver = "lapack";
    input.dm_to_rho = true;
    reject("dm_to_rho");
    input.dm_to_rho = false;

    SocketCP::run_electronic_step(solver, cell, request, input, system, kGga, kFirstStep);
    EXPECT_EQ(1, solver.control_count);
    EXPECT_EQ(1, solver.runner_count);
    EXPECT_DOUBLE_EQ(8.25, solver.nelect);

    EXPECT_TRUE(request.request_applied);
    EXPECT_FALSE(request.result_ready);
    EXPECT_THROW(
        SocketCP::run_electronic_step(solver, cell, request, input, system, kGga, next_step), std::runtime_error);
    EXPECT_EQ(1, solver.runner_count);
}

TEST(SocketDriverTest, FixedOccupationsAcceptFullBandsInEachRequestedChannel)
{
    UnitCell cell;
    init_cell(cell);
    Input_para input;
    System_para system;
    init_cp_input(input);
    input.smearing_method = "fixed";
    input.nbands = 4;

    for (bool separate_fermi : {false, true})
    {
        input.nspin = separate_fermi ? 2 : 1;
        input.nupdown = separate_fermi ? 1.0 : 0.0;
        system.two_fermi = separate_fermi;
        ControlledESolver solver(ElectronicFailure::None);
        elecstate::ElectronicStep request;
        request.requested_nelect = separate_fermi ? 7.0 : 8.0;
        SocketCP::ScopedElectronicStep binding(&solver, &request);
        EXPECT_NO_THROW(SocketCP::run_electronic_step(solver, cell, request, input, system, kGga, kFirstStep));
        EXPECT_EQ(1, solver.runner_count);
        EXPECT_DOUBLE_EQ(request.requested_nelect, solver.nelect);
    }
}

TEST(SocketDriverTest, PublicDriverBindsRequestAndReturnsWindowFeedback)
{
    const DriverResult session = run_cp_session(
        [](const int fd)
        {
            const double counts[] = {8.25, 7.75};
            const double positions[] = {0.0, 0.125};
            const std::string extras[] = {"\"nelect\":8.25", "\"nelect\":7.75"};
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
                EXPECT_THAT(response.extra, testing::HasSubstr(extras[frame]));
                EXPECT_THAT(response.extra, testing::HasSubstr("\"scf_converged\":true"));
                EXPECT_DOUBLE_EQ(
                    0.25 * ModuleBase::Ry_to_eV, extra_number(response.extra, "electrostatic_reference_eV"));
                EXPECT_DOUBLE_EQ(0.375 * ModuleBase::Ry_to_eV, extra_number(response.extra, "workfunction_eV"));
            }
            EXPECT_EQ("READY", query_status(fd));
            send_header(fd, "EXIT");
            EXPECT_EQ("", read_header(fd));
        },
        ElectronicFailure::None,
        ",potential_average_axis:y,potential_average_min_A:0.125,potential_average_max_A:0.375");
    EXPECT_EQ(0, session.exit_code);
    EXPECT_THAT(session.diagnostic, testing::HasSubstr("CP calls: 2 controls, 2 runners, 2 collections"));
}

TEST(SocketDriverTest, PublicDriverRejectsConstantPotentialInitForOrdinarySolver)
{
    const DriverResult session =
        run_cp_session([](const int fd) { EXPECT_EQ("", read_header(fd)); }, ElectronicFailure::MissingSlot, "");
    EXPECT_NE(0, session.exit_code);
    EXPECT_THAT(
        session.diagnostic, testing::HasSubstr("constant-potential socket requires an electronic request slot"));
}

TEST(SocketDriverTest, ConvergedSolverMustApplyRequestAndCompleteFeedback)
{
    const ElectronicFailure failures[] = {ElectronicFailure::IgnoreRequest, ElectronicFailure::MissingResult};
    for (const ElectronicFailure failure : failures)
    {
        const DriverResult session = run_cp_session(
            [](const int fd)
            {
                send_charge(fd, 8.25);
                send_positions(fd, 0.0);
                EXPECT_EQ("", read_header(fd));
            },
            failure, "");
        EXPECT_NE(0, session.exit_code);
        const bool ignored = failure == ElectronicFailure::IgnoreRequest;
        const char *diagnostic = ignored ? "did not apply the constant-potential electron request"
                                         : "did not complete this frame's electronic observables";
        EXPECT_THAT(session.diagnostic, testing::HasSubstr(diagnostic));
#ifdef __MPI
        const char *fatal_stage =
            ignored ? "ABACUS_SOCKET_MPI_FATAL stage=runner" : "ABACUS_SOCKET_MPI_FATAL stage=electronic_observables";
        EXPECT_THAT(session.diagnostic, testing::HasSubstr(fatal_stage));
#endif
    }
}

} // namespace SocketTest
