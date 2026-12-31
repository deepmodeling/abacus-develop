#include "socket_handlers.h"

#include "source_base/global_function.h"
#include "source_cell/unitcell.h"
#include "source_esolver/esolver.h"
#include "source_estate/electronic_control.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_io/module_parameter/system_parameter.h"
#include "source_relax/socket_frame.h"
#ifdef __JSON
#include "source_io/module_json/output_info.h"
#endif

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <exception>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace SocketHandlers
{
using SocketUtils::all_ranks_converged;
using SocketUtils::bcast_double_vector;
using SocketUtils::bcast_int32;
using SocketUtils::ComputedFrame;
using SocketUtils::DriverState;
using SocketUtils::fail_during_collective_stage;
using SocketUtils::flatten_forces_hartree_per_bohr;
using SocketUtils::is_root;
using SocketUtils::kInverseAbsoluteTolerance;
using SocketUtils::kInverseRelativeTolerance;
using SocketUtils::kMaxCellCondition;
using SocketUtils::kRyToHartree;
using SocketUtils::kStressAbsoluteTolerance;
using SocketUtils::kStressRelativeTolerance;
using SocketUtils::matrix9_from_stress;
using SocketUtils::max_abs_delta;
using SocketUtils::max_wrapped_direct_delta_from_unitcell;
using SocketUtils::properties_extra;
using SocketUtils::quit_if_root_failed;
using SocketUtils::set_positions_from_ipi_bohr;
using SocketUtils::throw_if_any_rank_failed;
using SocketUtils::unchanged_cell_tolerance;
using SocketUtils::vector_from_matrix9;

namespace
{
struct PosdataPayload
{
    SocketFrame::Matrix9 cell = {{0.0}};
    SocketFrame::Matrix9 inv_cell = {{0.0}};
    std::int32_t nat_socket = 0;
    std::vector<double> positions;
};

// Root rank reads and validates the POSDATA frame; the results are then
// broadcast to all ranks. Calls WARNING_QUIT on protocol/validation failure.
// The READY-state check must stay inside this function so that every rank
// passes through the single quit_if_root_failed collective sequence below;
// a root-only early quit outside would deadlock if any collective were
// added ahead of it.
PosdataPayload read_posdata(IpiSocket &socket, const SocketSession &session)
{
    PosdataPayload payload;
    int io_failed = 0;
    std::string io_message;
    if (is_root())
    {
        if (session.phase != DriverState::Ready)
        {
            io_failed = 1;
            io_message = "POSDATA requires READY state";
        }
        else if (session.cp.enabled && !session.charge_pending)
        {
            io_failed = 1;
            io_message = "constant-potential POSDATA requires one fresh CHGDATA";
        }
        else
        {
            try
            {
                const std::size_t cell_size = payload.cell.size();
                const std::vector<double> cell_values = socket.read_doubles(cell_size);
                const std::vector<double> inverse_values = socket.read_doubles(cell_size);
                std::copy(cell_values.begin(), cell_values.end(), payload.cell.begin());
                SocketFrame::Matrix9 received_inverse;
                std::copy(inverse_values.begin(), inverse_values.end(), received_inverse.begin());
                payload.nat_socket = socket.read_int32();
                const SocketFrame::CellValidation validation = SocketFrame::validate_ipi_cell(
                    payload.cell, received_inverse, kMaxCellCondition, kInverseAbsoluteTolerance,
                    kInverseRelativeTolerance);
                // The protocol accepts either orientation of the received inverse.
                payload.inv_cell = validation.computed_inverse_wire_bohr_inv;
                if (!validation.ok)
                {
                    io_failed = 1;
                    io_message = "invalid POSDATA cell: " + validation.message;
                }
                std::size_t coordinate_count = 0;
                if (io_failed == 0 && !SocketFrame::checked_position_count(
                                          payload.nat_socket, session.ucell->nat, coordinate_count, io_message))
                {
                    io_failed = 1;
                }
                if (io_failed == 0)
                {
                    payload.positions = socket.read_doubles(coordinate_count);
                    if (!SocketFrame::validate_positions(payload.positions, coordinate_count, io_message))
                    {
                        io_failed = 1;
                    }
                }
            }
            catch (const std::exception &exc)
            {
                io_failed = 1;
                io_message = exc.what();
            }
        }
    }
    quit_if_root_failed(io_failed, io_message);
    return payload;
}

void bcast_posdata(PosdataPayload &payload)
{
    bcast_int32(payload.nat_socket);
    std::vector<double> cell_values(payload.cell.begin(), payload.cell.end());
    std::vector<double> inverse_values(payload.inv_cell.begin(), payload.inv_cell.end());
    bcast_double_vector(cell_values);
    bcast_double_vector(inverse_values);
    if (!is_root())
    {
        payload.cell = {{0.0}};
        payload.inv_cell = {{0.0}};
        std::copy(cell_values.begin(), cell_values.end(), payload.cell.begin());
        std::copy(inverse_values.begin(), inverse_values.end(), payload.inv_cell.begin());
        if (payload.nat_socket >= 0)
        {
            payload.positions.assign(static_cast<std::size_t>(3 * payload.nat_socket), 0.0);
        }
    }
    bcast_double_vector(payload.positions);
}

void check_posdata_geometry(SocketSession &session, const PosdataPayload &payload)
{
    const std::vector<double> wire_cell(payload.cell.begin(), payload.cell.end());
    const std::vector<double> &expected_cell =
        session.cp.enabled && !session.cp_wire_cell.empty() ? session.cp_wire_cell : session.reference_cell;
    double cell_tolerance = unchanged_cell_tolerance(payload.cell);
    if (session.cp.enabled && session.cp_wire_cell.empty())
    {
        // Only the initial cell comparison spans different Bohr-to-angstrom conversions.
        constexpr double kInitialCellRelativeTolerance = 1.0e-6;
        double scale = 1.0;
        for (const double value : session.reference_cell)
        {
            const double magnitude = std::abs(value);
            scale = std::max(scale, magnitude);
        }
        cell_tolerance = kInitialCellRelativeTolerance * scale;
    }
    if (max_abs_delta(wire_cell, expected_cell) > cell_tolerance)
    {
        ModuleBase::WARNING_QUIT("ABACUS socket", "variable-cell socket updates are not supported yet.");
    }
    if (session.cp.enabled && session.cp_wire_cell.empty())
    {
        session.cp_wire_cell = wire_cell;
    }
}

void run_esolver_for_positions(
    SocketSession &session,
    const PosdataPayload &payload,
    elecstate::ElectronicStep &step,
    double &electronic_energy_ry,
    ModuleBase::matrix &electronic_force)
{
    try
    {
        const SocketFrame::Matrix9 *cp_inverse = session.cp.enabled ? &payload.inv_cell : nullptr;
        if (session.istep == 0 && is_root() &&
            max_wrapped_direct_delta_from_unitcell(*session.ucell, payload.positions, cp_inverse) > 1.0e-5)
        {
            ModuleBase::WARNING(
                "ABACUS socket", "first POSDATA positions are not PBC-equivalent to STRU atom order; "
                                 "i-PI POSDATA carries no species, so the client atoms should use the same atom order "
                                 "as STRU.");
        }
        set_positions_from_ipi_bohr(*session.ucell, payload.positions, cp_inverse, session.cp_position_scale);
    }
    catch (const std::exception &exc)
    {
        fail_during_collective_stage("set_positions", exc.what());
    }
    catch (...)
    {
        fail_during_collective_stage("set_positions", "unknown socket position update failure");
    }
    try
    {
        if (session.cp.enabled)
        {
            step.requested_nelect = session.pending_nelect;
            step.axis = session.cp.axis;
            step.min_angstrom = session.cp.min_angstrom;
            step.max_angstrom = session.cp.max_angstrom;
            session.charge_pending = false;
            const int functional_type = XC_Functional::get_func_type();
            SocketCP::run_electronic_step(
                *session.fp_solver, step, *session.ucell, *session.inp, *session.system, functional_type, session.istep,
                electronic_energy_ry, electronic_force);
        }
        else
        {
            session.esolver->runner(*session.ucell, session.istep);
        }
    }
    catch (const std::exception &exc)
    {
        fail_during_collective_stage("runner", exc.what());
    }
    catch (...)
    {
        fail_during_collective_stage("runner", "unknown socket runner failure");
    }
}

void compute_energy_hartree(ModuleESolver::ESolver *esolver, ComputedFrame &computed, std::ofstream &ofs_running)
{
    double energy_ry = 0.0;
    try
    {
        energy_ry = esolver->cal_energy();
    }
    catch (const std::exception &exc)
    {
        fail_during_collective_stage("cal_energy", exc.what());
    }
    catch (...)
    {
        fail_during_collective_stage("cal_energy", "unknown socket energy failure");
    }
    const int local_failed = std::isfinite(energy_ry) ? 0 : 1;
    const std::string message = local_failed == 0 ? "" : "socket energy is not finite";
    throw_if_any_rank_failed(local_failed, message);
    if (!std::isfinite(energy_ry))
    {
        ModuleBase::WARNING_QUIT("ABACUS socket", "socket energy is not finite.");
    }
    computed.energy_hartree = energy_ry * kRyToHartree;
    if (is_root())
    {
        ofs_running << " ABACUS socket return energy " << energy_ry << " Ry, " << energy_ry * ModuleBase::Ry_to_eV
                    << " eV, " << computed.energy_hartree << " Ha" << std::endl;
    }
}

void store_forces(UnitCell &ucell, const ModuleBase::matrix &force, ComputedFrame &computed)
{
    int local_failed = 0;
    std::string local_message;
    try
    {
        computed.forces_hartree_per_bohr = flatten_forces_hartree_per_bohr(force, ucell.nat);
    }
    catch (const std::exception &exc)
    {
        local_failed = 1;
        local_message = exc.what();
    }
    catch (...)
    {
        local_failed = 1;
        local_message = "unknown socket force validation failure";
    }
    throw_if_any_rank_failed(local_failed, local_message);
    computed.forces_present = true;
}

void compute_forces(UnitCell &ucell, ModuleESolver::ESolver *esolver, ComputedFrame &computed)
{
    ModuleBase::matrix force;
    try
    {
        esolver->cal_force(ucell, force);
    }
    catch (const std::exception &exc)
    {
        fail_during_collective_stage("cal_force", exc.what());
    }
    catch (...)
    {
        fail_during_collective_stage("cal_force", "unknown socket force failure");
    }
    store_forces(ucell, force, computed);
}

void compute_stress(UnitCell &ucell, ModuleESolver::ESolver *esolver, ComputedFrame &computed)
{
    ModuleBase::matrix stress;
    try
    {
        esolver->cal_stress(ucell, stress);
    }
    catch (const std::exception &exc)
    {
        fail_during_collective_stage("cal_stress", exc.what());
    }
    catch (...)
    {
        fail_during_collective_stage("cal_stress", "unknown socket stress failure");
    }
    int local_failed = 0;
    std::string local_message;
    try
    {
        const SocketFrame::Matrix9 stress_matrix = matrix9_from_stress(stress);
        const SocketFrame::VirialConversion virial = SocketFrame::make_ipi_virial(
            stress_matrix, ucell.omega, kStressAbsoluteTolerance, kStressRelativeTolerance);
        if (!virial.ok)
        {
            throw std::runtime_error(virial.message);
        }
        computed.virial_wire_hartree = virial.wire_virial_hartree;
    }
    catch (const std::exception &exc)
    {
        local_failed = 1;
        local_message = exc.what();
    }
    catch (...)
    {
        local_failed = 1;
        local_message = "unknown socket stress validation failure";
    }
    throw_if_any_rank_failed(local_failed, local_message);
    computed.stress_present = true;
}
} // namespace

void handle_posdata(IpiSocket &socket, SocketSession &session, std::ofstream &ofs_running)
{
    PosdataPayload payload = read_posdata(socket, session);
    bcast_posdata(payload);
    check_posdata_geometry(session, payload);
    elecstate::ElectronicStep step;
    double electronic_energy_ry = 0.0;
    ModuleBase::matrix electronic_force;
#ifdef __JSON
    // Each POSDATA frame is one electronic-structure output step.
    Json::init_output_array_obj();
#endif
    run_esolver_for_positions(session, payload, step, electronic_energy_ry, electronic_force);

    ComputedFrame computed;
    if (session.cp.enabled)
    {
        // run_electronic_step rejects unconverged frames before computing forces.
        computed.scf_converged = session.esolver->conv_esolver;
        computed.energy_hartree = electronic_energy_ry * kRyToHartree;
        if (is_root())
        {
            ofs_running << " ABACUS socket return energy " << electronic_energy_ry << " Ry, "
                        << electronic_energy_ry * ModuleBase::Ry_to_eV << " eV, " << computed.energy_hartree << " Ha"
                        << std::endl;
        }
    }
    else
    {
        computed.scf_converged = all_ranks_converged(session.esolver->conv_esolver);
        if (!computed.scf_converged && is_root())
        {
            ModuleBase::WARNING(
                "ABACUS socket", "SCF did not converge; returning the available frame and marking it in i-PI extras.");
        }
        compute_energy_hartree(session.esolver, computed, ofs_running);
    }
    if (session.inp->cal_force)
    {
        if (session.cp.enabled)
        {
            store_forces(*session.ucell, electronic_force, computed);
        }
        else
        {
            compute_forces(*session.ucell, session.esolver, computed);
        }
    }
    if (session.inp->cal_stress)
    {
        compute_stress(*session.ucell, session.esolver, computed);
    }
    if (session.cp.enabled)
    {
        try
        {
            computed.electronic = SocketCP::collect_observables(session.cp, step);
        }
        catch (const std::exception &exc)
        {
            fail_during_collective_stage("electronic_observables", exc.what());
        }
        catch (...)
        {
            fail_during_collective_stage("electronic_observables", "unknown electronic observables failure");
        }
        computed.electronic_present = true;
    }
    computed.valid = true;
    session.published = std::move(computed);
    ++session.istep;
    session.phase = DriverState::HasData;
}

void handle_getforce(IpiSocket &socket, SocketSession &session, std::ofstream &ofs_running)
{
    int io_failed = 0;
    std::string io_message;
    if (is_root())
    {
        try
        {
            if (session.phase != DriverState::HasData || !session.published.valid)
            {
                throw std::runtime_error("GETFORCE requires HAVEDATA state and a valid frame");
            }
            socket.write_header("FORCEREADY");
            socket.write_double(session.published.energy_hartree);
            socket.write_int32(session.nat_return);
            if (session.published.forces_present)
            {
                socket.write_doubles(session.published.forces_hartree_per_bohr);
            }
            else
            {
                const std::size_t components = 3 * session.nat_return;
                const std::vector<double> zero_forces(components, 0.0);
                socket.write_doubles(zero_forces);
            }
            const std::vector<double> virial = vector_from_matrix9(session.published.virial_wire_hartree);
            socket.write_doubles(virial);
            const std::string extra = properties_extra(session.published);
            if (extra.size() > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
            {
                throw std::overflow_error("i-PI extras payload is larger than int32");
            }
            const std::int32_t extra_size = static_cast<std::int32_t>(extra.size());
            socket.write_int32(extra_size);
            socket.write_string(extra);
            if (session.cp.enabled)
            {
                ofs_running << " @IPI DRIVER: Sending extras JSON = " << extra << std::endl;
            }
        }
        catch (const std::exception &exc)
        {
            io_failed = 1;
            io_message = exc.what();
        }
    }
    quit_if_root_failed(io_failed, io_message);
    session.published = ComputedFrame();
    session.phase = DriverState::Ready;
}

void handle_exit(const SocketSession &session, std::ofstream &ofs_running)
{
    if (session.cp.enabled)
    {
        const bool unfinished = session.phase == DriverState::HasData || session.charge_pending;
        throw_if_any_rank_failed(unfinished, "EXIT with an unfinished request/result");
    }
    if (is_root())
    {
        ofs_running << " ABACUS socket driver received i-PI EXIT" << std::endl;
    }
}
} // namespace SocketHandlers
