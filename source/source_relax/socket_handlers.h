#ifndef ABACUS_SOURCE_RELAX_SOCKET_HANDLERS_H
#define ABACUS_SOURCE_RELAX_SOCKET_HANDLERS_H

#include "source_relax/socket_ipi.h"
#include "source_relax/socket_utils.h"

#include <fstream>
#include <vector>

class UnitCell;
struct System_para;

namespace ModuleESolver
{
class ESolver;
class ESolver_FP;
}
struct Input_para;

namespace SocketHandlers
{
struct SocketSession
{
    ModuleESolver::ESolver *esolver = nullptr;
    UnitCell *ucell = nullptr;
    const Input_para *inp = nullptr;
    const System_para *system = nullptr;
    ModuleESolver::ESolver_FP *fp_solver = nullptr;
    SocketUtils::DriverState phase = SocketUtils::DriverState::NeedInit;
    int istep = 0;
    int nat_return = 0;
    SocketUtils::ComputedFrame published;
    std::vector<double> reference_cell;
    SocketCP::ElectronControlConfig cp;
    double pending_nelect = 0.0;
    bool charge_pending = false;
    std::vector<double> cp_wire_cell;
    std::vector<double> cp_position_scale;
};

void handle_posdata(IpiSocket &socket, SocketSession &session, std::ofstream &ofs_running);

void handle_getforce(IpiSocket &socket, SocketSession &session, std::ofstream &ofs_running);

void handle_exit(const SocketSession &session, std::ofstream &ofs_running);
} // namespace SocketHandlers

#endif
