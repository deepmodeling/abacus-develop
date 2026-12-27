#include "socket_driver.h"

#include "source_base/global_function.h"
#include "source_base/parallel_common.h"
#include "source_base/timer.h"
#include "source_cell/unitcell.h"
#include "source_esolver/esolver.h"
#include "source_esolver/esolver_fp.h"
#include "source_estate/module_pot/elpot.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_relax/socket_handlers.h"

#include <cstdint>
#include <exception>
#include <fstream>
#include <stdexcept>
#include <string>

namespace
{
using SocketHandlers::SocketSession;
using SocketUtils::address;
using SocketUtils::bcast_header;
using SocketUtils::bcast_int32;
using SocketUtils::bcast_string;
using SocketUtils::DriverState;
using SocketUtils::ipi_cell_bohr_from_unitcell;
using SocketUtils::is_root;
using SocketUtils::kMaxInitBytes;
using SocketUtils::quit_if_root_failed;
using SocketUtils::throw_if_any_rank_failed;

void connect_on_root(IpiSocket &socket, std::ofstream &ofs_running)
{
    int io_failed = 0;
    std::string io_message;
    if (is_root())
    {
        try
        {
            const std::string endpoint = address();
            ofs_running << " ABACUS socket driver connecting to i-PI endpoint " << endpoint << std::endl;
            socket.connect(endpoint);
        }
        catch (const std::exception &exc)
        {
            io_failed = 1;
            io_message = exc.what();
        }
    }
    quit_if_root_failed(io_failed, io_message);
}

void log_peer_closed(std::ofstream &ofs_running)
{
    if (is_root())
    {
        ofs_running << " ABACUS socket driver exiting after peer closed connection" << std::endl;
    }
}

// A clean peer disconnect is allowed only when no request or result is pending.
std::string read_header_bcast(IpiSocket &socket, const SocketSession &session)
{
    std::string header;
    int io_failed = 0;
    std::string io_message;
    if (is_root())
    {
        try
        {
            header = socket.read_header();
            if (session.cp.enabled && header.empty())
            {
                throw std::runtime_error("blank i-PI header in constant-potential session");
            }
        }
        catch (const IpiSocketClosed &)
        {
            if (session.phase == DriverState::HasData || session.charge_pending)
            {
                io_failed = 1;
                io_message = "i-PI peer closed while a computed frame was pending";
            }
        }
        catch (const std::exception &exc)
        {
            io_failed = 1;
            io_message = exc.what();
        }
    }
    quit_if_root_failed(io_failed, io_message);
    return bcast_header(header);
}

void handle_status(IpiSocket &socket, const DriverState phase)
{
    int io_failed = 0;
    std::string io_message;
    if (is_root())
    {
        try
        {
            if (phase == DriverState::HasData)
            {
                socket.write_header("HAVEDATA");
            }
            else if (phase == DriverState::Ready)
            {
                socket.write_header("READY");
            }
            else
            {
                socket.write_header("NEEDINIT");
            }
        }
        catch (const std::exception &exc)
        {
            io_failed = 1;
            io_message = exc.what();
        }
    }
    quit_if_root_failed(io_failed, io_message);
}

void handle_init(IpiSocket &socket, SocketSession &session, std::ofstream &ofs_running)
{
    std::int32_t rid = 0;
    std::int32_t nbytes = 0;
    std::string params;
    int io_failed = 0;
    std::string io_message;
    if (is_root())
    {
        if (session.phase != DriverState::NeedInit)
        {
            io_failed = 1;
            io_message = "INIT requires NEEDINIT state";
        }
        else
        {
            try
            {
                rid = socket.read_int32();
                nbytes = socket.read_int32();
                if (nbytes < 0)
                {
                    io_failed = 1;
                    io_message = "negative INIT payload length from i-PI socket";
                }
                else if (nbytes > kMaxInitBytes)
                {
                    io_failed = 1;
                    io_message = "INIT payload exceeds the 1 MiB socket limit";
                }
                else if (nbytes > 0)
                {
                    params = socket.read_string(static_cast<std::size_t>(nbytes));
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
    bcast_int32(rid);
    bcast_int32(nbytes);
    if (nbytes > 0 && is_root())
    {
        ofs_running << " ABACUS socket INIT params bytes " << nbytes << std::endl;
    }
    bcast_string(params);
    int local_failed = 0;
    std::string local_message;
    try
    {
        session.cp = SocketCP::parse_init(params);
        if (session.cp.enabled && session.electrons == nullptr)
        {
            throw std::runtime_error("constant-potential socket requires an electronic state");
        }
        const Input_para &inp = *session.inp;
        const bool symmetry_ok = inp.symmetry == "0" || inp.symmetry == "-1";
        if (session.cp.enabled && (!session.system || !inp.cal_force || inp.cal_stress || !symmetry_ok))
        {
            throw std::runtime_error(
                "constant-potential socket requires runtime parameters, "
                "cal_force=1, cal_stress=0 and symmetry=0/-1");
        }
        if (session.cp.axis >= 0)
        {
            const SocketCP::Configuration &window = session.cp;
            elecstate::checked_window_height(*session.ucell, window.axis, window.minimum_A, window.maximum_A);
        }
    }
    catch (const std::exception &exc)
    {
        local_failed = 1;
        local_message = exc.what();
    }
    throw_if_any_rank_failed(local_failed, local_message);
    session.phase = DriverState::Ready;
    if (is_root())
    {
        ofs_running << " ABACUS socket INIT replica " << rid << std::endl;
    }
}

void handle_chgdata(IpiSocket &socket, SocketSession &session, std::ofstream &ofs_running)
{
    std::int32_t flags = 0;
    int io_failed = 0;
    std::string io_message;
    if (is_root())
    {
        try
        {
            if (session.phase != DriverState::Ready || session.charge_pending)
            {
                throw std::runtime_error("CHGDATA requires READY with no pending charge or force result");
            }
            const double nelect = socket.read_double();
            flags = socket.read_int32();
            session.pending_nelect = SocketCP::checked_nelect(session.cp, nelect, flags);
        }
        catch (const std::exception &exc)
        {
            io_failed = 1;
            io_message = exc.what();
        }
    }
    quit_if_root_failed(io_failed, io_message);
    Parallel_Common::bcast_double(session.pending_nelect);
    session.charge_pending = true;
    if (is_root())
    {
        const std::streamsize previous_precision = ofs_running.precision(17);
        ofs_running << " @IPI DRIVER: CHGDATA nelect=" << session.pending_nelect << " flag=" << flags << std::endl;
        ofs_running.precision(previous_precision);
    }
}

bool run_socket_driver(
    ModuleESolver::ESolver *p_esolver,
    UnitCell &ucell,
    const Input_para &inp,
    const System_para *system,
    elecstate::ElecState *electrons,
    std::ofstream &ofs_running)
{
    ModuleBase::TITLE("Socket_Driver", "run_socket_driver");
    ModuleBase::timer::start("Socket_Driver", "run_socket_driver");

    if (p_esolver == nullptr)
    {
        ModuleBase::WARNING_QUIT("ABACUS socket", "socket driver requires a valid ESolver.");
    }
    IpiSocket socket;
    SocketSession session;

    try
    {
        connect_on_root(socket, ofs_running);

        session.esolver = p_esolver;
        session.ucell = &ucell;
        session.inp = &inp;
        session.system = system;
        session.electrons = electrons;
        session.nat_return = ucell.nat;
        session.reference_cell = ipi_cell_bohr_from_unitcell(ucell);

        while (true)
        {
            const std::string header = read_header_bcast(socket, session);
            if (header.empty())
            {
                log_peer_closed(ofs_running);
                break;
            }
            else if (header == "STATUS")
            {
                handle_status(socket, session.phase);
            }
            else if (header == "INIT")
            {
                handle_init(socket, session, ofs_running);
            }
            else if (header == "POSDATA")
            {
                SocketHandlers::handle_posdata(socket, session, ofs_running);
            }
            else if (header == "CHGDATA")
            {
                handle_chgdata(socket, session, ofs_running);
            }
            else if (header == "GETFORCE")
            {
                SocketHandlers::handle_getforce(socket, session, ofs_running);
            }
            else if (header == "EXIT")
            {
                SocketHandlers::handle_exit(session, ofs_running);
                break;
            }
            else
            {
                const int failed = is_root() ? 1 : 0;
                const std::string message = is_root() ? "unknown i-PI header: " + header : "";
                quit_if_root_failed(failed, message);
            }
        }
    }
    catch (const std::exception &exc)
    {
        ModuleBase::WARNING_QUIT("ABACUS socket", exc.what());
    }

    if (is_root())
    {
        socket.close();
    }

    ModuleBase::timer::end("Socket_Driver", "run_socket_driver");
    return session.istep > 0;
}
} // namespace

void Socket_Driver::socket_driver(
    ModuleESolver::ESolver *solver,
    UnitCell &cell,
    const Input_para &input,
    std::ofstream &log)
{
    run_socket_driver(solver, cell, input, nullptr, nullptr, log);
}

bool Socket_Driver::socket_driver(
    ModuleESolver::ESolver *solver,
    UnitCell &cell,
    const Input_para &input,
    const System_para &system,
    std::ofstream &log)
{
    ModuleESolver::ESolver_FP *fp_solver = dynamic_cast<ModuleESolver::ESolver_FP *>(solver);
    elecstate::ElecState *electrons = fp_solver == nullptr ? nullptr : fp_solver->get_elecstate();
    return run_socket_driver(solver, cell, input, &system, electrons, log);
}
