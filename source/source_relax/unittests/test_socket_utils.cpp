#include "source_cell/unitcell.h"
#include "source_estate/electronic_control.h"
#include "source_relax/socket_cp.h"
#include "source_relax/socket_utils.h"
#include "test_socket_driver.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <cmath>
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

static void send_scaled_positions(const int fd, const double x, const double length)
{
    const double inverse = 1.0 / length;
    const double cell[9] = {length, 0.0, 0.0, 0.0, length, 0.0, 0.0, 0.0, length};
    const double inv_cell[9] = {inverse, 0.0, 0.0, 0.0, inverse, 0.0, 0.0, 0.0, inverse};
    const std::int32_t nat = 1;
    const double position[3] = {x * length, 0.0, 0.0};
    send_header(fd, "POSDATA");
    send_all(fd, cell, sizeof(cell));
    send_all(fd, inv_cell, sizeof(inv_cell));
    send_value(fd, nat);
    send_all(fd, position, sizeof(position));
}

void send_positions(const int fd, const double x) { send_scaled_positions(fd, x, 1.0); }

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
    const SocketFrame::Matrix9 inverse = {{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0}};
    std::vector<double> scales;
    SocketUtils::set_positions_from_ipi_bohr(cell, positions, nullptr, scales);
    EXPECT_TRUE(scales.empty());
    EXPECT_NEAR(cell.atoms[0].dis[0].x, -0.9, 1e-14);
    EXPECT_NEAR(cell.atoms[0].dis[0].y, 0.9, 1e-14);
    cell.atoms[0].taud[0] = initial;
    SocketUtils::set_positions_from_ipi_bohr(cell, positions, &inverse, scales);
    EXPECT_NEAR(cell.atoms[0].dis[0].x, 0.1, 1e-14);
    EXPECT_NEAR(cell.atoms[0].dis[0].y, -0.1, 1e-14);
}

TEST(SocketDriverTest, UnwrappedPositionsUseTheSameImageAsTheDisplacement)
{
    UnitCell cell;
    init_cell(cell);
    cell.latvec.e11 = 2.0;
    Atom &atom = cell.atoms[0];
    atom.taud[0].set(0.95, 0.05, 0.5);
    const std::vector<double> positions = {4.10, -2.05, 3.5};
    const SocketFrame::Matrix9 inverse = {{0.5, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0}};
    std::vector<double> scales;
    SocketUtils::set_positions_from_ipi_bohr(cell, positions, &inverse, scales);

    EXPECT_NEAR(atom.dis[0].x, 0.1, 1e-14);
    EXPECT_NEAR(atom.dis[0].y, -0.1, 1e-14);
    EXPECT_NEAR(atom.dis[0].z, 0.0, 1e-14);
    EXPECT_NEAR(atom.taud[0].x, 0.05, 1e-14);
    EXPECT_NEAR(atom.taud[0].y, 0.95, 1e-14);
    EXPECT_NEAR(atom.taud[0].z, 0.5, 1e-14);
    EXPECT_NEAR(atom.tau[0].x, 0.1, 1e-14);
    EXPECT_EQ(atom.boundary_shift[0][0], -1);
    EXPECT_EQ(atom.boundary_shift[0][1], 1);
    EXPECT_EQ(atom.boundary_shift[0][2], 0);
}

TEST(SocketDriverTest, TriclinicWireImagesUseTheSameFractionalCoordinates)
{
    UnitCell cell;
    init_cell(cell);
    cell.lat0 = 2.0;
    cell.latvec.e21 = 0.5;
    Atom &atom = cell.atoms[0];
    atom.taud[0].set(0.95, 0.05, 0.5);
    constexpr double scale = 0.9999996;
    constexpr double length = 2.0 * scale;
    constexpr double inv = 1.0 / length;
    const SocketFrame::Matrix9 inverse = {{inv, -0.5 * inv, 0.0, 0.0, inv, 0.0, 0.0, 0.0, inv}};
    // A far image of the initial atom must also pass the initial atom-order check.
    const std::vector<double> initial = {(50.95 + 0.5 * 0.05) * length, 0.05 * length, 0.5 * length};
    EXPECT_NEAR(SocketUtils::max_wrapped_direct_delta_from_unitcell(cell, initial, &inverse), 0.0, 1e-13);
    const std::vector<double> crossing = {(2.05 - 0.5 * 2.05) * length, -2.05 * length, 3.5 * length};
    std::vector<double> scales;
    SocketUtils::set_positions_from_ipi_bohr(cell, crossing, &inverse, scales);
    EXPECT_NEAR(atom.dis[0].x, 0.1, 1e-14);
    EXPECT_NEAR(atom.dis[0].y, -0.1, 1e-14);
    EXPECT_NEAR(atom.taud[0].x, 0.05, 1e-14);
    EXPECT_NEAR(atom.taud[0].y, 0.95, 1e-14);
    EXPECT_NEAR(atom.tau[0].x, 0.525, 1e-14);
    EXPECT_EQ(atom.boundary_shift[0][0], -1);
    EXPECT_EQ(atom.boundary_shift[0][1], 1);
}

TEST(SocketDriverTest, EquivalentImagesGiveExactlyZeroDisplacement)
{
    UnitCell cell;
    init_cell(cell);
    constexpr double length = 10.26;
    cell.lat0 = length;
    Atom &atom = cell.atoms[0];
    constexpr double inv = 1.0 / length;
    const SocketFrame::Matrix9 inverse = {{inv, 0.0, 0.0, 0.0, inv, 0.0, 0.0, 0.0, inv}};
    std::vector<double> scales;
    std::vector<double> xyz = {2.4, 0.0, 0.0};
    SocketUtils::set_positions_from_ipi_bohr(cell, xyz, &inverse, scales);
    const double initial = atom.taud[0].x;
    for (const int image : {2, -100, 0})
    {
        xyz[0] = 2.4 + image * length;
        SocketUtils::set_positions_from_ipi_bohr(cell, xyz, &inverse, scales);
        EXPECT_EQ(0.0, atom.dis[0].x);
        EXPECT_EQ(initial, atom.taud[0].x);
        EXPECT_EQ(0, atom.boundary_shift[0][0]);
    }

    // Move to a far image, then resend that position in the primary cell.
    xyz[0] = 2.41 + 100 * length;
    SocketUtils::set_positions_from_ipi_bohr(cell, xyz, &inverse, scales);
    const double motion = 0.01 / length;
    EXPECT_NEAR(motion, atom.dis[0].x, 1e-13);
    const double moved = atom.taud[0].x;
    xyz[0] = 2.41;
    SocketUtils::set_positions_from_ipi_bohr(cell, xyz, &inverse, scales);
    EXPECT_EQ(0.0, atom.dis[0].x);
    EXPECT_EQ(moved, atom.taud[0].x);
    xyz[0] += 1e-10 * length;
    SocketUtils::set_positions_from_ipi_bohr(cell, xyz, &inverse, scales);
    EXPECT_NEAR(1e-10, atom.dis[0].x, 1e-13);
}

TEST(SocketDriverTest, SkewCellImageCancelsWithoutSuppressingMotionOnOtherAxes)
{
    UnitCell cell;
    init_cell(cell);
    cell.latvec.e21 = 0.5;
    Atom &atom = cell.atoms[0];
    atom.taud[0].set(0.23, 0.25, 0.5);
    const SocketFrame::Matrix9 inverse = {{1.0, -0.5, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0}};
    std::vector<double> scales;
    const double y = 200.25;
    const std::vector<double> xyz = {0.23 + 0.5 * y, y, 0.5 + 1e-10};
    SocketUtils::set_positions_from_ipi_bohr(cell, xyz, &inverse, scales);
    EXPECT_EQ(0.0, atom.dis[0].x);
    EXPECT_EQ(0.0, atom.dis[0].y);
    EXPECT_NEAR(1e-10, atom.dis[0].z, 1e-15);
}

TEST(SocketDriverTest, UnitConversionPreservesEquivalentImages)
{
    const DriverResult session = run_cp_session(
        [](const int fd)
        {
            // The two clients use slightly different Bohr-to-angstrom conversions.
            constexpr double length = 0.5291770 * 1.8897261;
            for (double x : {50.000001, 0.95, 2.05, -2.95, 0.05})
            {
                send_charge(fd, 8.0);
                send_scaled_positions(fd, x, length);
                const ForceResponse result = request_forces(fd);
                ASSERT_EQ(3u, result.forces_ha_bohr.size());
                const double wrapped = x - std::floor(x);
                EXPECT_NEAR(2.0 + wrapped, result.forces_ha_bohr[0], 1e-12);
            }
            send_header(fd, "EXIT");
            EXPECT_EQ("", read_header(fd));
        },
        ElectronicFailure::None, "");
    EXPECT_EQ(0, session.exit_code);
    EXPECT_THAT(session.diagnostic, testing::Not(testing::HasSubstr("not PBC-equivalent")));
}

TEST(SocketElectronicFrameTest, SerializationUsesPublishedSnapshotWithoutCollectingAgain)
{
    elecstate::ElectronicStep step;
    step.request_applied = true;
    step.result_ready = true;
    step.occupied_nelect = 8.125;
    step.fermi_ry = -0.125;
    const SocketCP::ElectronControlConfig config = SocketCP::parse_init("NELECT:8,neutral_electrons:8");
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
