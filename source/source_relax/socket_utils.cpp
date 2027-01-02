#include "socket_utils.h"

#include "source_base/global_function.h"
#include "source_base/mathzone.h"
#include "source_base/parallel_common.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_cell/unitcell.h"
#include "source_cell/update_cell.h"

#ifdef __MPI
#include <mpi.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <sstream>
#include <stdexcept>

namespace SocketUtils
{
bool all_ranks_converged(const bool local_converged)
{
    int converged = local_converged ? 1 : 0;
    Parallel_Reduce::reduce_min(converged);
    return converged != 0;
}

void throw_if_any_rank_failed(int local_failed, std::string local_message)
{
    int any_failed = local_failed;
    Parallel_Reduce::reduce_max(any_failed);
    if (any_failed != 0)
    {
        if (local_message.empty())
        {
            local_message = "socket frame validation failed on another MPI rank";
        }
        throw std::runtime_error(local_message);
    }
}

/// @brief Terminate the socket run after a failure inside a collective stage.
///
/// Under MPI the failure may deadlock other ranks waiting in a collective,
/// so print a diagnostic and abort the whole job. In serial builds there is
/// no collective: the exception propagates to Socket_Driver::socket_driver,
/// which reports a clean WARNING_QUIT into the log. Do not replace the
/// serial throw with abort(); serial builds are user-facing.
[[noreturn]] void fail_during_collective_stage(const char *stage, const std::string &message)
{
#ifdef __MPI
    int rank = -1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::fprintf(stderr, "ABACUS_SOCKET_MPI_FATAL stage=%s rank=%d message=%s\n", stage, rank, message.c_str());
    std::fflush(stderr);
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
    std::abort();
#else
    (void)stage;
    throw std::runtime_error(message);
#endif
}

std::string properties_extra(const ComputedFrame &frame)
{
    std::ostringstream extra;
    extra << "{\"schema\":\"abacus.socket.properties.v1\",\"present\":[\"energy\"";
    if (frame.forces_present)
    {
        extra << ",\"forces\"";
    }
    if (frame.stress_present)
    {
        extra << ",\"stress\"";
    }
    extra << "],\"scf_converged\":" << (frame.scf_converged ? "true" : "false");
    if (frame.electronic_present)
    {
        const std::string electronic = SocketCP::serialize_observables(frame.electronic);
        const std::string::size_type payload_length = electronic.size() - 2;
        extra << "," << electronic.substr(1, payload_length);
    }
    extra << "}";
    return extra.str();
}

bool is_root()
{
    int rank = kIpiRankRoot;
#ifdef __MPI
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif
    return rank == kIpiRankRoot;
}

void bcast_double_vector(std::vector<double> &values)
{
    if (!values.empty())
    {
        Parallel_Common::bcast_double(values.data(), static_cast<int>(values.size()));
    }
}

void bcast_int(int &value) { Parallel_Common::bcast_int(value); }

void bcast_int32(std::int32_t &value)
{
    int tmp = static_cast<int>(value);
    Parallel_Common::bcast_int(tmp);
    value = static_cast<std::int32_t>(tmp);
}

void bcast_chars(char *value, const int size) { Parallel_Common::bcast_char(value, size); }

void bcast_string(std::string &value)
{
    int size = static_cast<int>(value.size());
    bcast_int(size);
    if (!is_root())
    {
        value.resize(static_cast<std::size_t>(size));
    }
    if (size > 0)
    {
        bcast_chars(&value[0], size);
    }
}

void quit_if_root_failed(int root_failed, std::string root_message)
{
    bcast_int(root_failed);
    bcast_string(root_message);
    if (root_failed != 0)
    {
        const std::string message = root_message.empty() ? "i-PI socket I/O failed" : root_message;
        ModuleBase::WARNING_QUIT("ABACUS socket", message);
    }
}

std::string bcast_header(std::string header)
{
    bcast_string(header);
    return header;
}

std::string address()
{
    const char *env = std::getenv("ABACUS_SOCKET_ADDRESS");
    if (env == nullptr || std::string(env).empty())
    {
        return "localhost:31415";
    }
    return std::string(env);
}

std::vector<double> ipi_cell_bohr_from_unitcell(const UnitCell &ucell)
{
    const double lat0 = ucell.lat0;
    // ASE/i-PI sends POSDATA cell as cell.T in C order. ABACUS stores
    // lattice vectors as rows in latvec, so use the transposed order here.
    return {
        ucell.latvec.e11 * lat0,
        ucell.latvec.e21 * lat0,
        ucell.latvec.e31 * lat0,
        ucell.latvec.e12 * lat0,
        ucell.latvec.e22 * lat0,
        ucell.latvec.e32 * lat0,
        ucell.latvec.e13 * lat0,
        ucell.latvec.e23 * lat0,
        ucell.latvec.e33 * lat0,
    };
}

namespace
{
ModuleBase::Vector3<double> direct_position(
    const UnitCell &ucell, const double *position_bohr, const SocketFrame::Matrix9 *cp_inverse)
{
    ModuleBase::Vector3<double> position;
    if (cp_inverse)
    {
        // Remove the wire cell's length conversion before choosing a periodic image.
        // The columns of the i-PI cell are lattice vectors in Bohr.
        const SocketFrame::Matrix9 &inverse = *cp_inverse;
        for (int axis = 0; axis < 3; ++axis)
        {
            const int row = 3 * axis;
            position[axis] = inverse[row] * position_bohr[0] + inverse[row + 1] * position_bohr[1] +
                             inverse[row + 2] * position_bohr[2];
        }
    }
    else
    {
        const double tau_x = position_bohr[0] / ucell.lat0;
        const double tau_y = position_bohr[1] / ucell.lat0;
        const double tau_z = position_bohr[2] / ucell.lat0;
        ModuleBase::Mathzone::Cartesian_to_Direct(
            tau_x, tau_y, tau_z, ucell.latvec.e11, ucell.latvec.e12, ucell.latvec.e13, ucell.latvec.e21,
            ucell.latvec.e22, ucell.latvec.e23, ucell.latvec.e31, ucell.latvec.e32, ucell.latvec.e33, position.x,
            position.y, position.z);
    }
    return position;
}

// Use the absolute terms of the dot product to account for cancellation in skew cells.
double direct_position_scale(const SocketFrame::Matrix9 &inverse, const double *xyz, const int axis)
{
    double scale = 0.0;
    for (int j = 0; j < 3; ++j)
    {
        const double term = inverse[3 * axis + j] * xyz[j];
        scale += std::abs(term);
    }
    return std::max(1.0, scale);
}
} // namespace

double max_wrapped_direct_delta_from_unitcell(
    const UnitCell &ucell, const std::vector<double> &positions_bohr, const SocketFrame::Matrix9 *cp_inverse)
{
    if (positions_bohr.size() != static_cast<std::size_t>(3 * ucell.nat))
    {
        return 1.0e99;
    }

    double out = 0.0;
    int iat = 0;
    for (int it = 0; it < ucell.ntype; ++it)
    {
        const Atom *atom = &ucell.atoms[it];
        for (int ia = 0; ia < atom->na; ++ia)
        {
            const double *xyz = &positions_bohr[3 * iat];
            const ModuleBase::Vector3<double> position = direct_position(ucell, xyz, cp_inverse);
            for (int axis = 0; axis < 3; ++axis)
            {
                const double delta = position[axis] - atom->taud[ia][axis];
                const double distance = std::abs(delta - std::round(delta));
                out = std::max(out, distance);
            }
            ++iat;
        }
    }
    return out;
}

double max_abs_delta(const std::vector<double> &a, const std::vector<double> &b)
{
    if (a.size() != b.size())
    {
        return 1.0e99;
    }
    double out = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
        const double delta = a[i] - b[i];
        const double magnitude = std::abs(delta);
        out = std::max(out, magnitude);
    }
    return out;
}

double unchanged_cell_tolerance(const SocketFrame::Matrix9 &cell)
{
    double maximum = 0.0;
    for (std::size_t index = 0; index < cell.size(); ++index)
    {
        const double magnitude = std::fabs(cell[index]);
        maximum = std::max(maximum, magnitude);
    }
    return 32.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, maximum);
}

void set_positions_from_ipi_bohr(
    UnitCell &ucell,
    const std::vector<double> &positions_bohr,
    const SocketFrame::Matrix9 *cp_inverse,
    std::vector<double> &cp_position_scale)
{
    if (positions_bohr.size() != static_cast<std::size_t>(3 * ucell.nat))
    {
        ModuleBase::WARNING_QUIT("ABACUS socket", "POSDATA atom count does not match STRU.");
    }
    if (cp_inverse)
    {
        cp_position_scale.resize(positions_bohr.size(), 1.0);
    }

    int iat = 0;
    for (int it = 0; it < ucell.ntype; ++it)
    {
        Atom *atom = &ucell.atoms[it];
        for (int ia = 0; ia < atom->na; ++ia)
        {
            const double *xyz = &positions_bohr[3 * iat];
            ModuleBase::Vector3<double> position = direct_position(ucell, xyz, cp_inverse);
            if (cp_inverse)
            {
                // Keep the local crossing for periodic_boundary_adjustment to record.
                for (int axis = 0; axis < 3; ++axis)
                {
                    const double previous = atom->taud[ia][axis];
                    const double delta = position[axis] - previous;
                    position[axis] -= std::round(delta);
                    // A roundoff-only displacement can become a divisor in second-order charge extrapolation.
                    // Keep the scale of the accepted coordinate since either image may be far from the origin.
                    double &previous_scale = cp_position_scale[3 * iat + axis];
                    const double scale = direct_position_scale(*cp_inverse, xyz, axis);
                    const double image_scale = std::max(previous_scale, scale);
                    const double tolerance = 8.0 * std::numeric_limits<double>::epsilon() * image_scale;
                    const double displacement = position[axis] - previous;
                    if (std::abs(displacement) <= tolerance)
                    {
                        position[axis] = previous;
                    }
                    else
                    {
                        previous_scale = scale;
                    }
                }
            }
            atom->dis[ia] = position - atom->taud[ia];
            atom->taud[ia] = position;
            ++iat;
        }
    }
    unitcell::periodic_boundary_adjustment(ucell.atoms, ucell.latvec, ucell.ntype);
    ucell.ionic_position_updated = true;
    ucell.cell_parameter_updated = false;
}

std::vector<double> flatten_forces_hartree_per_bohr(const ModuleBase::matrix &force, const int nat)
{
    if (nat < 0 || force.nr != nat || force.nc != 3)
    {
        throw std::runtime_error("force matrix must have nat rows and three columns");
    }
    std::vector<double> out(static_cast<std::size_t>(force.nr * force.nc));
    for (int iat = 0; iat < force.nr; ++iat)
    {
        for (int idir = 0; idir < force.nc; ++idir)
        {
            const double value = force(iat, idir);
            if (!std::isfinite(value))
            {
                throw std::runtime_error("force entries must be finite");
            }
            out[static_cast<std::size_t>(3 * iat + idir)] = value * kRyToHartree;
        }
    }
    return out;
}

SocketFrame::Matrix9 matrix9_from_stress(const ModuleBase::matrix &stress)
{
    if (stress.nr != 3 || stress.nc != 3)
    {
        throw std::runtime_error("stress matrix must have three rows and three columns");
    }
    SocketFrame::Matrix9 values;
    for (int row = 0; row < 3; ++row)
    {
        for (int column = 0; column < 3; ++column)
        {
            values[3 * row + column] = stress(row, column);
        }
    }
    return values;
}

std::vector<double> vector_from_matrix9(const SocketFrame::Matrix9 &values)
{
    return std::vector<double>(values.begin(), values.end());
}
} // namespace SocketUtils
