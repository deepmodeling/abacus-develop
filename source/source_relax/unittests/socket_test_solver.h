#ifndef ABACUS_SOCKET_TEST_SOLVER_H
#define ABACUS_SOCKET_TEST_SOLVER_H

#include "socket_test_peer.h"
#include "source_cell/unitcell.h"
#include "source_esolver/esolver.h"
#include "source_estate/electronic_control.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_io/module_parameter/parameter.h"
#include "source_relax/socket_driver.h"
#include "gtest/gtest.h"
#include <fstream>

namespace
{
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
        force.create(dynamic_cast<UnitCell &>(cell).nat, 3);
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

enum class ElectronicFailure
{
    None,
    SecondFrame,
    IgnoreRequest,
    MissingResult,
    MissingSlot
};

class ControlledESolver : public FrameESolver, public elecstate::ElectronicSlot
{
  public:
    explicit ControlledESolver(const ElectronicFailure failure) : FrameESolver(true), failure_(failure) {}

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
        ++collection_count;
    }

    double nelect = 0.0;
    int control_count = 0;
    int runner_count = 0;
    int collection_count = 0;

  private:
    ElectronicFailure failure_;
};

void initialize_one_atom_cell(UnitCell &ucell)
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

void set_electronic_input(Input_para &input)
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

bool run_test_driver(FrameESolver &solver, const Input_para &input)
{
    UnitCell cell;
    initialize_one_atom_cell(cell);
    Parameter parameters;
    System_para system;
    std::ofstream running("/dev/null");
    Socket_Driver driver;
    return driver.socket_driver(&solver, cell, parameters, input, system, running);
}

DriverResult run_driver_frame(
    const bool converged,
    const bool cal_force,
    const bool cal_stress,
    const std::function<void(int)> &peer_action)
{
    return run_driver_session(
        [&]()
        {
            Input_para input;
            input.cal_force = cal_force;
            input.cal_stress = cal_stress;
            FrameESolver solver(converged);
            if (!run_test_driver(solver, input))
            {
                throw std::runtime_error("ordinary socket driver reported no completed frame");
            }
        },
        [&](const int fd)
        {
            send_init(fd, "");
            send_positions(fd, 0.0);
            peer_action(fd);
        });
}

DriverResult run_constant_potential_session(
    const std::function<void(int)> &peer_action, const ElectronicFailure failure, const std::string &init_options)
{
    return run_driver_session(
        [&]()
        {
            Input_para input;
            set_electronic_input(input);
            if (failure == ElectronicFailure::MissingSlot)
            {
                FrameESolver solver(true);
                run_test_driver(solver, input);
                return;
            }
            ControlledESolver solver(failure);
            run_test_driver(solver, input);
            if (solver.electronic_step != nullptr)
            {
                throw std::runtime_error("completed electronic request remained bound to the solver");
            }
            std::cout << "CP calls: " << solver.control_count << " controls, " << solver.runner_count << " runners, "
                      << solver.collection_count << " collections\n";
        },
        [&](const int fd)
        {
            EXPECT_EQ("NEEDINIT", query_status(fd));
            const std::string metadata = "NELECT:8,neutral_electrons:8" + init_options;
            send_init(fd, metadata);
            peer_action(fd);
        });
}
} // namespace

#endif
