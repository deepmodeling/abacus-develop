#ifndef ABACUS_SOURCE_RELAX_SOCKET_HANDLERS_H
#define ABACUS_SOURCE_RELAX_SOCKET_HANDLERS_H

#include "source_relax/socket_ipi.h"
#include "source_relax/socket_utils.h"
#include "source_estate/electronic_control.h"

#include <fstream>
#include <vector>

class UnitCell;
struct System_para;

namespace ModuleESolver
{
class ESolver;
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
    elecstate::ElectronicStepEvaluator *electronic_evaluator = nullptr;
    SocketUtils::DriverState phase = SocketUtils::DriverState::NeedInit;
    int istep = 0;
    int nat_return = 0;
    SocketUtils::ComputedFrame published;
    std::vector<double> reference_cell;
    bool checked_initial_positions = false;
    SocketCP::Configuration cp;
    double pending_nelect = 0.0;
    bool charge_pending = false;
    std::vector<double> cp_wire_cell;
};

void handle_posdata(IpiSocket &socket, SocketSession &session, std::ofstream &ofs_running);

void handle_getforce(IpiSocket &socket, SocketSession &session, std::ofstream &ofs_running);

void handle_exit(const SocketSession &session, std::ofstream &ofs_running);
} // namespace SocketHandlers

#endif
