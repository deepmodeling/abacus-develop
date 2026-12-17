#include "for_test.h"
#include "socket_test_solver.h"
#include "source_base/constants.h"
#include "source_estate/module_pot/elpot.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_relax/socket_constant_potential.h"
#include "source_relax/socket_utils.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <limits>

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

TEST(SocketDriverTest, CrossingUsesRequestedDisplacementConvention)
{
    UnitCell cell;
    initialize_one_atom_cell(cell);
    const std::vector<double> positions = {0.05, 0.95, 0.5};
    const ModuleBase::Vector3<double> initial(0.95, 0.05, 0.5);
    cell.atoms[0].taud[0] = initial;
    SocketUtils::set_positions_from_ipi_bohr(cell, positions, false);
    EXPECT_NEAR(cell.atoms[0].dis[0].x, -0.9, 1e-14);
    EXPECT_NEAR(cell.atoms[0].dis[0].y, 0.9, 1e-14);
    cell.atoms[0].taud[0] = initial;
    SocketUtils::set_positions_from_ipi_bohr(cell, positions, true);
    EXPECT_NEAR(cell.atoms[0].dis[0].x, 0.1, 1e-14);
    EXPECT_NEAR(cell.atoms[0].dis[0].y, -0.1, 1e-14);
}

TEST(SocketDriverTest, RejectsInvalidInputBeforeRunningElectronicStep)
{
    UnitCell cell;
    initialize_one_atom_cell(cell);
    Parameter parameters;
    // Configuration comes from the explicit references, not the opaque handle.
    Input_para input;
    System_para system;
    set_electronic_input(input);
    ControlledESolver solver(ElectronicFailure::None);
    elecstate::ElectronicStep request;
    request.parameters = &parameters;
    request.requested_nelect = 8.25;
    SocketCP::ScopedElectronicStep binding(&solver, &request);

    int functional = 2;
    // WARNING_QUIT reports to stdout. Only the test child exits.
    const std::function<void(const char *)> reject = [&](const char *reason)
    {
        EXPECT_EXIT(
            {
                ::dup2(STDERR_FILENO, STDOUT_FILENO);
                SocketCP::run_electronic_step(solver, cell, request, input, system, functional, 0);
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
    functional = 2;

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

    SocketCP::run_electronic_step(solver, cell, request, input, system, 2, 0);
    EXPECT_EQ(1, solver.control_count);
    EXPECT_EQ(1, solver.runner_count);
    EXPECT_DOUBLE_EQ(8.25, solver.nelect);

    EXPECT_TRUE(request.request_applied);
    EXPECT_FALSE(request.result_ready);
    EXPECT_THROW(SocketCP::run_electronic_step(solver, cell, request, input, system, 2, 1), std::runtime_error);
    EXPECT_EQ(1, solver.runner_count);
}

TEST(SocketDriverTest, FixedOccupationsAcceptFullBandsInEachRequestedChannel)
{
    UnitCell cell;
    initialize_one_atom_cell(cell);
    Parameter parameters;
    Input_para input;
    System_para system;
    set_electronic_input(input);
    input.smearing_method = "fixed";
    input.nbands = 4;

    for (bool separate_fermi : {false, true})
    {
        input.nspin = separate_fermi ? 2 : 1;
        input.nupdown = separate_fermi ? 1.0 : 0.0;
        system.two_fermi = separate_fermi;
        ControlledESolver solver(ElectronicFailure::None);
        elecstate::ElectronicStep request;
        request.parameters = &parameters;
        request.requested_nelect = separate_fermi ? 7.0 : 8.0;
        SocketCP::ScopedElectronicStep binding(&solver, &request);
        EXPECT_NO_THROW(SocketCP::run_electronic_step(solver, cell, request, input, system, 2, 0));
        EXPECT_EQ(1, solver.runner_count);
        EXPECT_DOUBLE_EQ(request.requested_nelect, solver.nelect);
    }
}

TEST(SocketDriverTest, PublicDriverBindsRequestAndReturnsWindowFeedback)
{
    const DriverResult result = run_constant_potential_session(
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
                ASSERT_EQ(3u, response.forces_hartree_per_bohr.size());
                EXPECT_DOUBLE_EQ(2.0 + positions[frame], response.forces_hartree_per_bohr[0]);
                EXPECT_THAT(response.extra, testing::HasSubstr(extras[frame]));
                EXPECT_THAT(response.extra, testing::HasSubstr("\"scf_converged\":true"));
                EXPECT_DOUBLE_EQ(
                    0.25 * ModuleBase::Ry_to_eV, read_extra_number(response.extra, "electrostatic_reference_eV"));
                EXPECT_DOUBLE_EQ(0.375 * ModuleBase::Ry_to_eV, read_extra_number(response.extra, "workfunction_eV"));
            }
            EXPECT_EQ("READY", query_status(fd));
            send_header(fd, "EXIT");
            EXPECT_EQ("", read_header_or_close(fd));
        },
        ElectronicFailure::None,
        ",potential_average_axis:y,potential_average_min_A:0.125,potential_average_max_A:0.375");
    EXPECT_EQ(0, result.exit_code);
    EXPECT_THAT(result.diagnostic, testing::HasSubstr("CP calls: 2 controls, 2 runners, 2 collections"));
}

TEST(SocketDriverTest, PublicDriverRejectsConstantPotentialInitForOrdinarySolver)
{
    const DriverResult result = run_constant_potential_session(
        [](const int fd) { EXPECT_EQ("", read_header_or_close(fd)); }, ElectronicFailure::MissingSlot, "");
    EXPECT_NE(0, result.exit_code);
    EXPECT_THAT(result.diagnostic, testing::HasSubstr("constant-potential socket requires an electronic request slot"));
}

TEST(SocketDriverTest, ConstantPotentialPositionRequiresFreshCharge)
{
    const DriverResult result = run_constant_potential_session(
        [](const int fd)
        {
            send_header(fd, "POSDATA");
            EXPECT_EQ("", read_header_or_close(fd));
        },
        ElectronicFailure::None, "");
    EXPECT_NE(0, result.exit_code);
    EXPECT_THAT(result.diagnostic, testing::HasSubstr("constant-potential POSDATA requires one fresh CHGDATA"));
}

TEST(SocketDriverTest, FailedElectronicFrameCannotReturnPreviousFeedback)
{
    const DriverResult result = run_constant_potential_session(
        [](const int fd)
        {
            send_charge(fd, 8.25);
            send_positions(fd, 0.0);
            const ForceResponse first = request_forces(fd);
            EXPECT_EQ("FORCEREADY", first.header);
            EXPECT_THAT(first.extra, testing::HasSubstr("\"nelect\":8.25"));
            send_charge(fd, 7.75);
            send_positions(fd, 0.125);
            EXPECT_EQ("", read_header_or_close(fd));
        },
        ElectronicFailure::SecondFrame, "");
    EXPECT_NE(0, result.exit_code);
    EXPECT_THAT(result.diagnostic, testing::HasSubstr("SCF did not converge"));
}

TEST(SocketDriverTest, ConvergedSolverMustApplyRequestAndCompleteFeedback)
{
    const ElectronicFailure failures[] = {ElectronicFailure::IgnoreRequest, ElectronicFailure::MissingResult};
    for (const ElectronicFailure failure : failures)
    {
        const DriverResult result = run_constant_potential_session(
            [](const int fd)
            {
                send_charge(fd, 8.25);
                send_positions(fd, 0.0);
                EXPECT_EQ("", read_header_or_close(fd));
            },
            failure, "");
        EXPECT_NE(0, result.exit_code);
        const bool ignored = failure == ElectronicFailure::IgnoreRequest;
        const char *diagnostic = ignored ? "did not apply the constant-potential electron request"
                                         : "did not complete this frame's electronic observables";
        EXPECT_THAT(result.diagnostic, testing::HasSubstr(diagnostic));
#ifdef __MPI
        const char *fatal_stage =
            ignored ? "ABACUS_SOCKET_MPI_FATAL stage=runner" : "ABACUS_SOCKET_MPI_FATAL stage=electronic_observables";
        EXPECT_THAT(result.diagnostic, testing::HasSubstr(fatal_stage));
#endif
    }
}

TEST(SocketElectronicFrameTest, SerializationUsesPublishedSnapshotWithoutCollectingAgain)
{
    elecstate::ElectronicStep step;
    step.request_applied = true;
    step.result_ready = true;
    step.occupied_nelect = 8.125;
    step.fermi_ry = -0.125;
    const SocketCP::Configuration config = SocketCP::parse_init("NELECT:8,neutral_electrons:8");
    SocketUtils::ComputedFrame frame;
    frame.valid = true;
    frame.forces_present = true;
    frame.electronic = SocketCP::collect_observables(config, step);
    frame.electronic_present = true;
    step.occupied_nelect = 9.0;
    step.result_ready = false;
    const std::string first = SocketUtils::properties_extra(frame);
    const std::string second = SocketUtils::properties_extra(frame);
    EXPECT_EQ(first, second);
    EXPECT_THAT(first, testing::HasSubstr("\"nelect\":8.125"));
    EXPECT_THAT(first, testing::HasSubstr("\"present\":[\"energy\",\"forces\"]"));
    EXPECT_THAT(first, testing::Not(testing::HasSubstr("workfunction_eV")));
}

TEST(SocketDriverTest, NonconvergedFrameIsPublishedWithMetadata)
{
    ForceResponse response;
    const DriverResult result =
        run_driver_frame(false, true, false, [&](const int fd) { response = request_forces(fd); });

    EXPECT_EQ("FORCEREADY", response.header);
    EXPECT_EQ(0, result.exit_code);
    EXPECT_THAT(response.extra, testing::HasSubstr("\"scf_converged\":false"));
}

struct OrdinaryOutput
{
    bool cal_force;
    bool cal_stress;
    const char *name;
    const char *present;
};

class SocketOrdinaryOutputTest : public testing::TestWithParam<OrdinaryOutput>
{
};

TEST_P(SocketOrdinaryOutputTest, PublicDriverReturnsRequestedProperties)
{
    const OrdinaryOutput &requested = GetParam();
    ForceResponse response;
    const DriverResult result = run_driver_frame(
        true, requested.cal_force, requested.cal_stress, [&](const int fd) { response = request_forces(fd); });

    EXPECT_EQ("FORCEREADY", response.header);
    EXPECT_EQ(0, result.exit_code);
    EXPECT_DOUBLE_EQ(2.0, response.energy_hartree);
    EXPECT_THAT(response.extra, testing::Not(testing::HasSubstr("\"nelect\"")));
    EXPECT_THAT(response.extra, testing::HasSubstr(requested.present));
    if (!requested.cal_force)
    {
        EXPECT_THAT(response.extra, testing::Not(testing::HasSubstr("\"forces\"")));
    }
    if (!requested.cal_stress)
    {
        EXPECT_THAT(response.extra, testing::Not(testing::HasSubstr("\"stress\"")));
    }
    const double force_x = requested.cal_force ? 2.0 : 0.0;
    EXPECT_THAT(response.forces_hartree_per_bohr, testing::ElementsAre(force_x, 0.0, 0.0));
    const double diagonal_virial = requested.cal_stress ? 1.0 : 0.0;
    EXPECT_THAT(
        response.virial_wire_hartree,
        testing::ElementsAre(diagonal_virial, 0.0, 0.0, 0.0, diagonal_virial, 0.0, 0.0, 0.0, diagonal_virial));
}

INSTANTIATE_TEST_SUITE_P(
    ForceAndStress,
    SocketOrdinaryOutputTest,
    testing::Values(
        OrdinaryOutput{false, false, "EnergyOnly", "\"present\":[\"energy\"]"},
        OrdinaryOutput{false, true, "EnergyAndStress", "\"present\":[\"energy\",\"stress\"]"},
        OrdinaryOutput{true, false, "EnergyAndForce", "\"present\":[\"energy\",\"forces\"]"},
        OrdinaryOutput{true, true, "EnergyForceAndStress", "\"present\":[\"energy\",\"forces\",\"stress\"]"}),
    [](const testing::TestParamInfo<OrdinaryOutput> &info) { return std::string(info.param.name); });

TEST(SocketDriverTest, ConsecutiveFramesKeepGeometryResultsAndConvergenceTogether)
{
    ForceResponse first;
    ForceResponse second;
    const DriverResult result = run_driver_frame(
        true, true, true,
        [&](const int fd)
        {
            first = request_forces(fd);
            send_positions(fd, 0.25);
            second = request_forces(fd);
        });
    EXPECT_EQ(0, result.exit_code);
    EXPECT_DOUBLE_EQ(2.0, first.energy_hartree);
    EXPECT_DOUBLE_EQ(2.125, second.energy_hartree);
    EXPECT_DOUBLE_EQ(2.0, first.forces_hartree_per_bohr.at(0));
    EXPECT_DOUBLE_EQ(2.25, second.forces_hartree_per_bohr.at(0));
    EXPECT_DOUBLE_EQ(1.0, first.virial_wire_hartree.at(0));
    EXPECT_DOUBLE_EQ(1.375, second.virial_wire_hartree.at(0));
    EXPECT_THAT(first.extra, testing::HasSubstr("\"scf_converged\":true"));
    EXPECT_THAT(second.extra, testing::HasSubstr("\"scf_converged\":false"));
}

TEST(SocketDriverTest, ConsumedFrameCannotBeReturnedTwice)
{
    const DriverResult result = run_driver_frame(
        true, true, false,
        [&](const int fd)
        {
            request_forces(fd);
            send_header(fd, "GETFORCE");
            EXPECT_EQ("", read_header_or_close(fd));
        });
    EXPECT_NE(0, result.exit_code);
    EXPECT_THAT(result.diagnostic, testing::HasSubstr("GETFORCE requires HAVEDATA"));
}

TEST(SocketDriverTest, OrdinaryExitMayDiscardUnconsumedFrame)
{
    const DriverResult result = run_driver_frame(
        true, true, false,
        [&](const int fd)
        {
            EXPECT_EQ("HAVEDATA", query_status(fd));
            send_header(fd, "EXIT");
            EXPECT_EQ("", read_header_or_close(fd));
        });
    EXPECT_EQ(0, result.exit_code);
}

TEST(SocketDriverTest, ConstantPotentialExitRequiresCompletedRequest)
{
    enum class ExitState
    {
        UnreadResult,
        PendingCharge,
        Ready
    };
    const ExitState states[] = {ExitState::UnreadResult, ExitState::PendingCharge, ExitState::Ready};
    for (const ExitState state : states)
    {
        const DriverResult result = run_constant_potential_session(
            [&](const int fd)
            {
                if (state != ExitState::Ready)
                {
                    send_charge(fd, 8.25);
                }
                const char *expected_status = "READY";
                if (state == ExitState::UnreadResult)
                {
                    send_positions(fd, 0.0);
                    expected_status = "HAVEDATA";
                }
                EXPECT_EQ(expected_status, query_status(fd));
                send_header(fd, "EXIT");
                EXPECT_EQ("", read_header_or_close(fd));
            },
            ElectronicFailure::None, "");
        if (state == ExitState::Ready)
        {
            EXPECT_EQ(0, result.exit_code);
        }
        else
        {
            EXPECT_NE(0, result.exit_code);
            EXPECT_THAT(result.diagnostic, testing::HasSubstr("EXIT with an unfinished request/result"));
        }
    }
}

TEST(SocketDriverTest, BlankHeaderCannotDiscardPendingChargeOrResult)
{
    for (const bool evaluated : {false, true})
    {
        const DriverResult result = run_constant_potential_session(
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
                EXPECT_EQ("", read_header_or_close(fd));
            },
            ElectronicFailure::None, "");
        EXPECT_NE(0, result.exit_code);
        EXPECT_THAT(result.diagnostic, testing::HasSubstr("blank i-PI header"));
    }
}

TEST(SocketDriverTest, InvalidNextFrameCannotReturnPreviousResults)
{
    const DriverResult result = run_driver_frame(
        true, true, false,
        [&](const int fd)
        {
            request_forces(fd);
            send_positions(fd, std::numeric_limits<double>::quiet_NaN());
            EXPECT_EQ("", read_header_or_close(fd));
        });
    EXPECT_NE(0, result.exit_code);
    EXPECT_THAT(result.diagnostic, testing::HasSubstr("finite"));
}
