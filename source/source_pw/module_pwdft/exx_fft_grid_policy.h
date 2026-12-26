#ifndef EXX_FFT_GRID_POLICY_H
#define EXX_FFT_GRID_POLICY_H

//! @file exx_fft_grid_policy.h
//! @brief Pure policies for PW EXX batched FFT chunk sizing and symmetry-compatible
//!        FFT grid validation, minimal 2/3/5-smooth enlargement, and diagnostics.

#include "source_base/matrix3.h"
#include "source_base/vector3.h"

#include <cstddef>
#include <string>
#include <vector>

namespace hamilt
{
constexpr std::size_t EXX_GRID_TRIALS = 4096u;
constexpr std::size_t EXX_GPU_BATCH_B = 32u * 1024u * 1024u;
constexpr std::size_t EXX_CPU_BATCH_B = 64u * 1024u * 1024u;

//! Choose a cache- and memory-aware band chunk width when exx_batch_size == 0.
int exx_auto_batch(
    int nbands,
    int grid_size,
    std::size_t complex_bytes,
    bool is_gpu);

struct ExxFftGrid
{
    int nx = 0;
    int ny = 0;
    int nz = 0;

    ExxFftGrid() = default;
    ExxFftGrid(int nx_in, int ny_in, int nz_in) : nx(nx_in), ny(ny_in), nz(nz_in) {}

    bool operator==(const ExxFftGrid& other) const
    {
        return this->nx == other.nx && this->ny == other.ny && this->nz == other.nz;
    }

    bool operator!=(const ExxFftGrid& other) const
    {
        return this->nx != other.nx || this->ny != other.ny || this->nz != other.nz;
    }
};

struct ExxSymmGridOp
{
    int symop = 0;
    ModuleBase::Matrix3 rotation;
    ModuleBase::Vector3<double> translation;
};

//! One full-BZ source q-point mapped from an irreducible representative when symmetry reduction is active.
struct ExxQPoint
{
    int rep_global = 0;
    int rep_local = 0;
    int rep_pool = 0;
    int symop = 0;
    bool time_reversal = false;
    bool identity = true;
    bool conjugate_only = false;
    double weight = 0.0;
    double weight_scale = 1.0;
    ModuleBase::Matrix3 gmatrix;
    ModuleBase::Vector3<double> gtrans;
    ModuleBase::Vector3<double> rep_kvec_d;
    ModuleBase::Vector3<double> qvec_d;
    ModuleBase::Vector3<double> qvec_c;
};

enum class ExxGridRule
{
    invalid_dims,
    rot_ratio,
    translation
};

struct ExxGridFail
{
    ExxGridRule rule = ExxGridRule::invalid_dims;
    int op_index = -1;
    int symop = -1;
    int dst_axis = -1;
    int src_axis = -1;
    double coeff = 0.0;
    double scaled_val = 0.0;
};

struct ExxGridCompat
{
    bool compatible = false;
    std::vector<ExxGridFail> failures;
};

enum class ExxGridStop
{
    none,
    invalid_init,
    memory_limit,
    trial_limit,
    exhausted
};

struct ExxGridQuery
{
    ExxFftGrid init_grid;
    std::vector<ExxSymmGridOp> ops;
    std::size_t max_npts = 0;
    std::size_t max_trials = EXX_GRID_TRIALS;
};

struct ExxGridChoice
{
    bool found = false;
    bool adjusted = false;
    bool need_full_k = false;
    ExxFftGrid grid;
    ExxFftGrid last_grid;
    std::size_t grid_npts = 0;
    std::size_t max_npts = 0;
    std::size_t n_tested = 0;
    ExxGridStop stop_reason = ExxGridStop::none;
    ExxGridCompat init_compat;
    ExxGridCompat last_compat;
};

bool exx_grid_npts(const ExxFftGrid& grid, std::size_t& npts);

bool is_fft_smooth(int dim);

ExxGridCompat check_exx_grid(
    const ExxFftGrid& grid,
    const std::vector<ExxSymmGridOp>& ops);

ExxGridChoice choose_exx_grid(const ExxGridQuery& query);

std::size_t exx_grid_cap(
    const ExxFftGrid& init_grid,
    std::size_t complex_bytes);

std::string exx_compat_msg(
    const ExxFftGrid& grid,
    const std::vector<ExxSymmGridOp>& ops,
    const ExxGridCompat& compat);

std::string exx_grid_msg(
    const ExxGridQuery& query,
    const ExxGridChoice& choice);

} // namespace hamilt

#endif // EXX_FFT_GRID_POLICY_H
