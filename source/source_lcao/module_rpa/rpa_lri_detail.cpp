#include "rpa_lri_detail.h"
#include "source_base/tool_quit.h"
#include "librpa_2d_coulomb_head.h"
#include "source_cell/unitcell.h"

#include <RI/global/Tensor.h>
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#if defined(__GLIBC__)
#include <malloc.h>
#endif

namespace RpaLriDetail
{
void trim_malloc_cache()
{
#if defined(__GLIBC__)
    malloc_trim(0);
#endif
}
bool debug_dump_exx_ao_enabled()
{
    const char* env = std::getenv("ABACUS_DUMP_EXX_AO");
    if (env == nullptr)
    {
        return false;
    }
    const std::string value(env);
    return !(value.empty() || value == "0" || value == "f" || value == "F" || value == "false" || value == "FALSE");
}

std::size_t coulomb_atom_pair_index(const std::size_t I, const std::size_t J, const std::size_t natoms)
{
    if (I > J)
    {
        throw std::runtime_error("LibRPA v1 Coulomb output expects upper-triangular atom pairs.");
    }
    // Rows before I contribute I*natoms - I*(I-1)/2 entries;
    // J-I then selects the element within row I.
    return I * natoms - I * (I - 1) / 2 + (J - I);
}

void checked_write(std::ofstream& ofs, const void* data, const std::size_t bytes, const std::string& filename)
{
    const char* ptr = reinterpret_cast<const char*>(data);
    std::size_t bytes_left = bytes;
    const std::size_t max_chunk = static_cast<std::size_t>(std::numeric_limits<std::streamsize>::max());
    while (bytes_left > 0)
    {
        const std::size_t chunk = std::min(bytes_left, max_chunk);
        ofs.write(ptr, static_cast<std::streamsize>(chunk));
        if (!ofs.good())
        {
            throw std::runtime_error("Failed to write " + filename);
        }
        ptr += chunk;
        bytes_left -= chunk;
    }
}

template <typename Value>
void write_scalar(std::ofstream& ofs, const Value& value, const std::string& filename)
{
    checked_write(ofs, &value, sizeof(Value), filename);
}

unsigned long long checked_mul_u64(const unsigned long long lhs,
                                   const unsigned long long rhs,
                                   const std::string& context)
{
    if (lhs != 0 && rhs > std::numeric_limits<unsigned long long>::max() / lhs)
    {
        throw std::runtime_error(context + " exceeds uint64_t range.");
    }
    return lhs * rhs;
}

unsigned long long checked_add_u64(const unsigned long long lhs,
                                   const unsigned long long rhs,
                                   const std::string& context)
{
    if (rhs > std::numeric_limits<unsigned long long>::max() - lhs)
    {
        throw std::runtime_error(context + " exceeds uint64_t range.");
    }
    return lhs + rhs;
}

std::int64_t checked_i64_from_u64(const unsigned long long value, const std::string& context)
{
    if (value > static_cast<unsigned long long>(std::numeric_limits<std::int64_t>::max()))
    {
        throw std::runtime_error(context + " exceeds int64_t range.");
    }
    return static_cast<std::int64_t>(value);
}

std::int32_t checked_i32_from_size(const std::size_t value, const std::string& context)
{
    if (value > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
    {
        throw std::runtime_error(context + " exceeds int32_t range.");
    }
    return static_cast<std::int32_t>(value);
}

std::int32_t checked_i32_from_int(const int value, const std::string& context)
{
    if (value < 0)
    {
        throw std::runtime_error(context + " is negative.");
    }
    return checked_i32_from_size(static_cast<std::size_t>(value), context);
}
int sum_int_vector(const std::vector<int>& values)
{
    int sum = 0;
    for (const int value: values)
    {
        if (value > std::numeric_limits<int>::max() - sum)
        {
            throw std::runtime_error("Integer overflow while summing LibRPA v1 basis sizes.");
        }
        sum += value;
    }
    return sum;
}
double real_as_double(const std::complex<double>& value)
{
    return value.real();
}
double real_as_double(double value)
{
    return value;
}

bool has_valid_matrix_shape(const RI::Tensor<double>& tensor)
{
    return tensor.shape.size() == 2 && tensor.shape[0] > 0 && tensor.shape[1] > 0;
}

[[noreturn]] void abort_output(MPI_Comm comm, const std::string& message)
{
    std::cerr << "RPA producer output failed: " << message << std::endl;
#ifdef __MPI
    // A writer error can be rank-local. WARNING_QUIT finalizes only the
    // calling rank and can leave its peers waiting in MPI-IO, so terminate
    // the communicator here after the collective checks have reported the
    // failure where possible.
    if (comm != MPI_COMM_NULL)
    {
        MPI_Abort(comm, 1);
    }
    std::abort();
#else
    ModuleBase::WARNING_QUIT("RPA_LRI", message);
#endif
}
void write_head_2d(const UnitCell& ucell,
                   const std::vector<std::vector<std::vector<double>>>& multipoles,
                   const std::string& rpa_outdir)
{
    std::vector<std::vector<double>> s_multipoles_by_type(static_cast<std::size_t>(ucell.ntype));
    std::vector<int> atoms_per_type(static_cast<std::size_t>(ucell.ntype), 0);
    for (int it = 0; it != ucell.ntype; ++it)
    {
        const std::size_t type = static_cast<std::size_t>(it);
        if (type < multipoles.size() && !multipoles[type].empty())
        {
            s_multipoles_by_type[type] = multipoles[type][0];
        }
        atoms_per_type[type] = ucell.atoms[it].na;
    }
    const ModuleBase::Vector3<double> a1_bohr = ucell.a1 * ucell.lat0;
    const ModuleBase::Vector3<double> a2_bohr = ucell.a2 * ucell.lat0;
    const Head2dNorm normalization
        = head_2d_norm((a1_bohr ^ a2_bohr).norm(), s_multipoles_by_type, atoms_per_type);

    const std::string filename = rpa_outdir + "librpa_2d_coulomb_head.txt";
    std::ofstream ofs(filename.c_str(), std::ios::out | std::ios::trunc);
    if (!ofs.good())
    {
        throw std::runtime_error("Failed to open " + filename);
    }
    ofs << format_head_2d(normalization);
    ofs.close();
    if (!ofs.good())
    {
        throw std::runtime_error("Failed to write " + filename);
    }
    const std::ios::fmtflags saved_flags = std::cout.flags();
    const std::streamsize saved_precision = std::cout.precision();
    std::cout << "Wrote strict 2D Coulomb head normalization to " << filename << ": head coefficient="
              << std::setprecision(17) << normalization.raw_head_coefficient
              << ", sheet_to_raw_scale=" << normalization.sheet_to_raw_scale << std::endl;
    std::cout.flags(saved_flags);
    std::cout.precision(saved_precision);
}

template void write_scalar<std::int32_t>(std::ofstream&, const std::int32_t&, const std::string&);
template void write_scalar<std::int64_t>(std::ofstream&, const std::int64_t&, const std::string&);
template void write_scalar<double>(std::ofstream&, const double&, const std::string&);
} // namespace RpaLriDetail
