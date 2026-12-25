#ifndef ABACUS_TEST_SOCKET_DRIVER_H
#define ABACUS_TEST_SOCKET_DRIVER_H

#include <cerrno>
#include <cstdint>
#include <functional>
#include <string>
#include <system_error>
#include <vector>

class UnitCell;

// Shared protocol between the test peer and the child running Socket_Driver.
namespace SocketTest
{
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
    std::vector<double> forces_ha_bohr;
    std::vector<double> virial_ha;
    std::string extra;
};

enum class ElectronicFailure
{
    None,
    SecondFrame,
    IgnoreRequest,
    MissingResult,
    MissingEvaluator
};

constexpr bool kConverged = true;
constexpr bool kForces = true;
constexpr bool kNoStress = false;

inline std::system_error socket_error(const char *operation)
{
    const int code = errno;
    const std::error_category &category = std::generic_category();
    return std::system_error(code, category, operation);
}

void init_cell(UnitCell &cell);
DriverResult run_session(const std::function<void()> &driver_action, const std::function<void(int)> &peer_action);
DriverResult run_frame(
    bool converged,
    bool cal_force,
    bool cal_stress,
    const std::function<void(int)> &peer_action);
DriverResult run_cp_session(
    const std::function<void(int)> &peer_action, ElectronicFailure failure, const std::string &init_options);

void send_header(int fd, const std::string &header);
void send_init(int fd, const std::string &metadata);
void send_positions(int fd, double x);
void send_charge(int fd, double nelect);
std::string query_status(int fd);
std::string read_header(int fd);
ForceResponse request_forces(int fd);
double extra_number(const std::string &extra, const std::string &field);
} // namespace SocketTest

#endif
