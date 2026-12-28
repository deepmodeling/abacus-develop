#include "test_socket_driver.h"
#include "for_test.h"
#include "source_base/constants.h"
#include "source_esolver/esolver.h"
#include "source_esolver/esolver_fp.h"
#include "source_estate/electronic_control.h"
#include "source_estate/elecstate.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_pot/elpot.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_hamilt/module_vdw/vdw.h"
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

namespace elecstate
{
void prepare_electronic_step(const UnitCell &, ElecState &electrons, const Input_para &)
{
    electrons.electronic_step.request_applied = true;
}

void complete_electronic_step(const UnitCell &, ElecState &electrons, const Input_para &, bool converged)
{
    ElectronicStep &step = electrons.electronic_step;
    step.occupied_nelect = step.requested_nelect;
    step.fermi_ry = electrons.eferm.ef;
    if (step.axis == 2 && step.minimum_A == 0.125 && step.maximum_A == 0.375)
    {
        step.reference_ry = 0.25;
    }
    step.result_ready = converged;
}
} // namespace elecstate

// The socket fixture only needs the ESolver_FP type tag and its electronic-state
// storage. Keep the test solver independent from the production ESolver_FP code.
namespace ModuleESolver
{
ESolver_FP::ESolver_FP() {}
ESolver_FP::~ESolver_FP() {}
void ESolver_FP::before_all_runners(BaseCell &, const Input_para &) {}
void ESolver_FP::after_all_runners(BaseCell &) {}
void ESolver_FP::before_scf(UnitCell &, const int) {}
void ESolver_FP::after_scf(UnitCell &, const int, const bool) {}
void ESolver_FP::iter_finish(UnitCell &, const int, int &, bool &) {}
} // namespace ModuleESolver

// Keep this socket-only fixture independent of the full first-principles
// libraries. The production definitions are linked by the executable target.
Charge::Charge() {}
Charge::~Charge() {}
Structure_Factor::Structure_Factor() {}
Structure_Factor::~Structure_Factor() {}
pseudopot_cell_vl::pseudopot_cell_vl() : numeric(nullptr) {}
pseudopot_cell_vl::~pseudopot_cell_vl() {}
module_charge::Charge_Extra::Charge_Extra() {}
surchem::surchem() {}
surchem::~surchem() {}
ModulePW::PW_Basis::PW_Basis() {}
ModulePW::PW_Basis::~PW_Basis() {}
void ModulePW::PW_Basis::initgrids(double, ModuleBase::Matrix3, double) {}
void ModulePW::PW_Basis::initgrids(double, ModuleBase::Matrix3, int, int, int) {}
void ModulePW::PW_Basis::distribute_r() {}
ModuleBase::FFT_Bundle::~FFT_Bundle() {}
void ModuleCell::ReciprocalGrid::renew(const int&) {}
void K_Vectors::renew(const int&) {}
void K_Vectors::reduce_by_symmetry(
    const UnitCell&, const ModuleSymmetry::Symmetry&, bool, std::string&, bool&, const int, std::ofstream&) {}
const double* elecstate::ElecState::getRho(int) const { return nullptr; }
elecstate::Potential::~Potential() {}
void elecstate::Potential::cal_v_eff(const Charge*, const UnitCell*, ModuleBase::matrix&) {}
void elecstate::Potential::cal_fixed_v(double*) {}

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

class ControlledESolver : public ModuleESolver::ESolver_FP
{
  public:
    explicit ControlledESolver(const ElectronicFailure failure) : failure_(failure)
    {
        this->pelec = new elecstate::ElecState;
    }

    ~ControlledESolver() override
    {
        delete this->pelec;
        this->pelec = nullptr;
    }

    void before_all_runners(BaseCell &, const Input_para &) override {}

    void runner(BaseCell &cell, const int step) override
    {
        const UnitCell &ucell = dynamic_cast<const UnitCell &>(cell);
        position_ = ucell.atoms[0].tau[0].x;
        ++runner_count;
        this->conv_esolver = failure_ != ElectronicFailure::SecondFrame || step == 0;
        if (failure_ == ElectronicFailure::IgnoreRequest)
        {
            this->pelec->electronic_step.request_applied = false;
            return;
        }
        ++control_count;
        nelect = this->pelec->electronic_step.requested_nelect;
        this->pelec->eferm.ef = position_ - 0.25;
    }

    void after_all_runners(BaseCell &) override {}

    double cal_energy() override { return 4.0 + position_ + nelect; }

    void cal_force(BaseCell &cell, ModuleBase::matrix &force) override
    {
        const int nat = dynamic_cast<UnitCell &>(cell).nat;
        force.create(nat, 3);
        force(0, 0) = 4.0 + 2.0 * position_;
    }

    void cal_stress(BaseCell &, ModuleBase::matrix &stress) override { stress.create(3, 3); }

    elecstate::ElecState &electrons() { return *this->pelec; }

    double nelect = 0.0;
    int control_count = 0;
    int runner_count = 0;

  private:
    ElectronicFailure failure_;
    double position_ = 0.0;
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

bool run_driver(ModuleESolver::ESolver &solver, const Input_para &input)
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
            if (failure == ElectronicFailure::MissingEvaluator)
            {
                FrameESolver solver(kConverged);
                run_driver(solver, input);
                return;
            }
            ControlledESolver solver(failure);
            run_driver(solver, input);
            std::cout << "CP calls: " << solver.runner_count << " runners\n";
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
    elecstate::ElectronicStep &request = solver.electrons().electronic_step;
    request.requested_nelect = 8.25;

    constexpr int next_step = 1;
    int functional = kGga;
    // WARNING_QUIT reports to stdout. Only the test child exits.
    const std::function<void(const char *)> reject = [&](const char *reason)
    {
        EXPECT_EXIT(
            {
                ::dup2(STDERR_FILENO, STDOUT_FILENO);
                double energy = 0.0;
                ModuleBase::matrix force;
                SocketCP::run_electronic_step(
                    solver, solver.electrons(), cell, input, system, functional, kFirstStep, energy, force);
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
    request.requested_nelect = 8.0;
    reject("smearing requires spare band capacity");
    system.two_fermi = true;
    input.nspin = 2;
    request.requested_nelect = 7.5;
    for (double nupdown : {0.5, -0.5})
    {
        input.nupdown = nupdown;
        reject("smearing requires spare band capacity");
    }
    system.two_fermi = false;
    input.nspin = 1;
    input.nupdown = 0.0;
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
    functional = 5;
    reject("PW hybrid meta-GGA");
    functional = 3;
    input.dft_functional = "SCAN0";
    reject("PW hybrid meta-GGA");
    input.dft_functional = "default";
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

    double energy = 0.0;
    ModuleBase::matrix force;
    SocketCP::run_electronic_step(
        solver, solver.electrons(), cell, input, system, kGga, kFirstStep, energy, force);
    EXPECT_EQ(1, solver.control_count);
    EXPECT_EQ(1, solver.runner_count);
    EXPECT_DOUBLE_EQ(8.25, solver.nelect);

    EXPECT_TRUE(request.request_applied);
    EXPECT_TRUE(request.result_ready);
    EXPECT_THROW(
        SocketCP::run_electronic_step(
            solver, solver.electrons(), cell, input, system, kGga, next_step, energy, force),
        std::runtime_error);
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
        elecstate::ElectronicStep &request = solver.electrons().electronic_step;
        request.requested_nelect = separate_fermi ? 7.0 : 8.0;
        double energy = 0.0;
        ModuleBase::matrix force;
        EXPECT_NO_THROW(SocketCP::run_electronic_step(
            solver, solver.electrons(), cell, input, system, kGga, kFirstStep, energy, force));
        EXPECT_EQ(1, solver.runner_count);
        EXPECT_DOUBLE_EQ(request.requested_nelect, solver.nelect);
        EXPECT_EQ(separate_fermi, request.two_fermi);
    }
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

TEST(SocketDriverTest, PublicDriverRejectsConstantPotentialInitForOrdinarySolver)
{
    const DriverResult session =
        run_cp_session([](const int fd) { EXPECT_EQ("", read_header(fd)); }, ElectronicFailure::MissingEvaluator, "");
    EXPECT_NE(0, session.exit_code);
    EXPECT_THAT(session.diagnostic, testing::HasSubstr("constant-potential socket requires an electronic state"));
}

TEST(SocketDriverTest, ConvergedSolverMustApplyRequest)
{
    const DriverResult session = run_cp_session(
        [](const int fd)
        {
            send_charge(fd, 8.25);
            send_positions(fd, 0.0);
            EXPECT_EQ("", read_header(fd));
        },
        ElectronicFailure::IgnoreRequest, "");
    EXPECT_NE(0, session.exit_code);
    EXPECT_THAT(session.diagnostic, testing::HasSubstr("did not complete this frame's electronic observables"));
#ifdef __MPI
    EXPECT_THAT(session.diagnostic, testing::HasSubstr("ABACUS_SOCKET_MPI_FATAL stage=electronic_observables"));
#endif
}

} // namespace SocketTest
