#include "source_cell/unitcell.h"
#include "source_estate/electronic_control.h"
#include "source_relax/socket_cp.h"
#include "source_relax/socket_utils.h"
#include "test_socket_driver.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <cstddef>
#include <stdexcept>
#include <sys/socket.h>

namespace SocketTest
{
namespace
{
constexpr std::size_t kIpiHeaderLen = 12;
constexpr int kSocketFlags = 0;
constexpr bool kNotConverged = false;
constexpr bool kNoForces = false;
constexpr bool kStress = true;

void send_all(const int fd, const void *bytes, const std::size_t nbytes)
{
    const char *cursor = static_cast<const char *>(bytes);
    std::size_t done = 0;
    while (done < nbytes)
    {
        const std::size_t remaining = nbytes - done;
        const ssize_t sent = ::send(fd, cursor, remaining, kSocketFlags);
        if (sent < 0)
        {
            if (errno == EINTR)
            {
                continue;
            }
            throw socket_error("send failed");
        }
        if (sent == 0)
        {
            throw std::runtime_error("send returned zero");
        }
        cursor += sent;
        done += static_cast<std::size_t>(sent);
    }
}

template <typename T>
void send_value(const int fd, const T &value)
{
    send_all(fd, &value, sizeof(value));
}

bool receive_bytes(int fd, void *bytes, std::size_t size)
{
    char *buffer = static_cast<char *>(bytes);
    std::size_t done = 0;
    while (done < size)
    {
        const std::size_t remaining = size - done;
        const ssize_t received = ::recv(fd, buffer, remaining, kSocketFlags);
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
            throw socket_error("receive failed");
        }
        buffer += received;
        done += static_cast<std::size_t>(received);
    }
    return true;
}

void read_all(const int fd, void *bytes, const std::size_t nbytes)
{
    if (!receive_bytes(fd, bytes, nbytes))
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

} // namespace

void send_header(const int fd, const std::string &header)
{
    std::string padded = header;
    padded.resize(kIpiHeaderLen, ' ');
    send_all(fd, padded.data(), kIpiHeaderLen);
}

std::string read_header(int fd)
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
    send_all(fd, metadata.data(), bytes);
}

std::string query_status(int fd)
{
    send_header(fd, "STATUS");
    return read_header(fd);
}

ForceResponse request_forces(int fd)
{
    send_header(fd, "GETFORCE");
    ForceResponse response;
    response.header = read_header(fd);
    if (response.header.empty())
    {
        return response;
    }
    response.energy_hartree = read_value<double>(fd);
    response.nat = read_value<std::int32_t>(fd);
    const std::size_t components = 3 * response.nat;
    response.forces_ha_bohr = read_doubles(fd, components);
    response.virial_ha = read_doubles(fd, 9);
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

double extra_number(const std::string &extra, const std::string &field)
{
    const std::string field_label = "\"" + field + "\":";
    const std::string::size_type offset = extra.find(field_label);
    if (offset == std::string::npos)
    {
        const std::string message = "missing GETFORCE field: " + field;
        throw std::runtime_error(message);
    }
    const std::string::size_type value_begin = offset + field_label.size();
    const std::string value_text = extra.substr(value_begin);
    return std::stod(value_text);
}

TEST(SocketDriverTest, CrossingUsesRequestedDisplacementConvention)
{
    UnitCell cell;
    init_cell(cell);
    const std::vector<double> positions = {0.05, 0.95, 0.5};
    const ModuleBase::Vector3<double> initial(0.95, 0.05, 0.5);
    cell.atoms[0].taud[0] = initial;
    constexpr bool direct = false;
    constexpr bool minimum_image = true;
    SocketUtils::set_positions_from_ipi_bohr(cell, positions, direct);
    EXPECT_NEAR(cell.atoms[0].dis[0].x, -0.9, 1e-14);
    EXPECT_NEAR(cell.atoms[0].dis[0].y, 0.9, 1e-14);
    cell.atoms[0].taud[0] = initial;
    SocketUtils::set_positions_from_ipi_bohr(cell, positions, minimum_image);
    EXPECT_NEAR(cell.atoms[0].dis[0].x, 0.1, 1e-14);
    EXPECT_NEAR(cell.atoms[0].dis[0].y, -0.1, 1e-14);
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
    const DriverResult session =
        run_frame(kNotConverged, kForces, kNoStress, [&response](const int fd) { response = request_forces(fd); });

    EXPECT_EQ("FORCEREADY", response.header);
    EXPECT_EQ(0, session.exit_code);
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
    const DriverResult session = run_frame(
        kConverged, requested.cal_force, requested.cal_stress,
        [&response](const int fd) { response = request_forces(fd); });

    EXPECT_EQ("FORCEREADY", response.header);
    EXPECT_EQ(0, session.exit_code);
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
    EXPECT_THAT(response.forces_ha_bohr, testing::ElementsAre(force_x, 0.0, 0.0));
    const double diagonal_virial = requested.cal_stress ? 1.0 : 0.0;
    EXPECT_THAT(
        response.virial_ha,
        testing::ElementsAre(diagonal_virial, 0.0, 0.0, 0.0, diagonal_virial, 0.0, 0.0, 0.0, diagonal_virial));
}

INSTANTIATE_TEST_SUITE_P(
    ForceAndStress,
    SocketOrdinaryOutputTest,
    testing::Values(
        OrdinaryOutput{kNoForces, kNoStress, "EnergyOnly", "\"present\":[\"energy\"]"},
        OrdinaryOutput{kNoForces, kStress, "EnergyAndStress", "\"present\":[\"energy\",\"stress\"]"},
        OrdinaryOutput{kForces, kNoStress, "EnergyAndForce", "\"present\":[\"energy\",\"forces\"]"},
        OrdinaryOutput{kForces, kStress, "EnergyForceAndStress", "\"present\":[\"energy\",\"forces\",\"stress\"]"}),
    [](const testing::TestParamInfo<OrdinaryOutput> &info) { return std::string(info.param.name); });

TEST(SocketDriverTest, ConsecutiveFramesKeepGeometryResultsAndConvergenceTogether)
{
    ForceResponse first;
    ForceResponse second;
    const DriverResult session = run_frame(
        kConverged, kForces, kStress,
        [&first, &second](const int fd)
        {
            first = request_forces(fd);
            send_positions(fd, 0.25);
            second = request_forces(fd);
        });
    EXPECT_EQ(0, session.exit_code);
    EXPECT_DOUBLE_EQ(2.0, first.energy_hartree);
    EXPECT_DOUBLE_EQ(2.125, second.energy_hartree);
    EXPECT_DOUBLE_EQ(2.0, first.forces_ha_bohr.at(0));
    EXPECT_DOUBLE_EQ(2.25, second.forces_ha_bohr.at(0));
    EXPECT_DOUBLE_EQ(1.0, first.virial_ha.at(0));
    EXPECT_DOUBLE_EQ(1.375, second.virial_ha.at(0));
    EXPECT_THAT(first.extra, testing::HasSubstr("\"scf_converged\":true"));
    EXPECT_THAT(second.extra, testing::HasSubstr("\"scf_converged\":false"));
}

} // namespace SocketTest
