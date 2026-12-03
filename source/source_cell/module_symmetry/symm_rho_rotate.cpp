#include "symmetry.h"
using namespace ModuleSymmetry;

#include "source_base/constants.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"

#include <cmath>
#include <complex>
#include <vector>

// out-of-place single-op rotation of the G-space coefficients, split into
// its own translation unit so symm_rho.cpp keeps its upstream size: see the
// doc comment on the declaration in symmetry.h for the conventions.
void Symmetry::rhog_rotate_one(
    const std::complex<double> *rhog_in,
    std::complex<double> *rhog_out,
    const int &npw,
    int *ixyz2ipw,
    const int &nx,
    const int &ny,
    const int &nz,
    const int &fftnx,
    const int &fftny,
    const int &fftnz,
    const ModuleBase::Matrix3 &kg,
    const ModuleBase::Vector3<double> &gtrans)
{
    ModuleBase::timer::start("Symmetry", "rhog_rotate_one");
    const int fft_size = fftnx * fftny * fftnz;
    // guard: the grid map must index into the caller's G-list buffers. A
    // rank-local distributed slice (the MPI PW distribution) violates this
    // contract and would read or write out of bounds below; abort with a
    // diagnostic instead (the caller must pass globally replicated data,
    // gathering first as module_charge/chg_symm_detail.cpp does for
    // rhog_symmetry)
    for (int ixyz = 0; ixyz < fft_size; ++ixyz)
    {
        const int ipw_guard = ixyz2ipw[ixyz];
        if (ipw_guard >= npw || ipw_guard < -1)
        {
            ModuleBase::WARNING_QUIT(
                "Symmetry::rhog_rotate_one", "ixyz2ipw indexes beyond the rhog_in/rhog_out arrays: the G-list "
                                             "data must be globally replicated (gather first; see the "
                                             "reduce_to_fullrhog pattern in module_charge/chg_symm_detail.cpp)");
        }
    }
    // Scatter onto the shared FFT cell, rotate Miller indices with the
    // reciprocal FRACTIONAL representation, then gather the kept G list.
    // A Cartesian rotation is not a Miller-index rotation on a skew cell.
    // out-of-place single-op rotation of the G-space coefficients: the
    // physical convention c'(m) = c(G) exp(-2 pi i m . t) with m the
    // rotated integer G (the rhog_symmetry invariant is a fixed point);
    // Evaluate the phase at the signed, unwrapped image m: fractional
    // translations need not have unit phase for a reciprocal vector.
    const std::complex<double> zero(0.0, 0.0);
    std::vector<std::complex<double>> full_in(fft_size, zero);
    std::vector<std::complex<double>> full_out(fft_size, zero);
    // scatter the G-list coefficients onto the FFT grid
    for (int ixyz = 0; ixyz < fft_size; ++ixyz)
    {
        const int ipw = ixyz2ipw[ixyz];
        if (ipw >= 0)
        {
            full_in[ixyz] = rhog_in[ipw];
        }
    }
    // rotate on the grid: for every grid point, the integer G triple in
    // the (-n/2, n/2] wrapping, the rotated triple (row-vector kg
    // multiplication), the PBC-wrapped image index and the phase
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (int i = 0; i < fftnx; ++i)
    {
        const int g0x = (i > nx / 2) ? (i - nx) : i;
        for (int j = 0; j < fftny; ++j)
        {
            const int g0y = (j > ny / 2) ? (j - ny) : j;
            for (int k = 0; k < fftnz; ++k)
            {
                const int g0z = (k > nz / 2) ? (k - nz) : k;
                const int ixyz = (i * fftny + j) * fftnz + k;
                if (std::abs(full_in[ixyz]) == 0.0)
                {
                    continue; // skip empty slots (the grid is sparse)
                }
                const double image_x = kg.e11 * g0x + kg.e21 * g0y + kg.e31 * g0z;
                const double image_y = kg.e12 * g0x + kg.e22 * g0y + kg.e32 * g0z;
                const double image_z = kg.e13 * g0x + kg.e23 * g0y + kg.e33 * g0z;
                const int rgx = static_cast<int>(std::lround(image_x));
                const int rgy = static_cast<int>(std::lround(image_y));
                const int rgz = static_cast<int>(std::lround(image_z));
                const int ii = (rgx % nx + nx) % nx;
                const int jj = (rgy % ny + ny) % ny;
                const int kk = (rgz % nz + nz) % nz;
                const int ixyz_rot = (ii * fftny + jj) * fftnz + kk;
                const double arg = -ModuleBase::TWO_PI * (rgx * gtrans.x + rgy * gtrans.y + rgz * gtrans.z);
                const double phase_real = std::cos(arg);
                const double phase_imag = std::sin(arg);
                const std::complex<double> phase(phase_real, phase_imag);
                full_out[ixyz_rot] = full_in[ixyz] * phase;
            }
        }
    }
    // gather back to the G-list
    for (int ixyz = 0; ixyz < fft_size; ++ixyz)
    {
        const int ipw = ixyz2ipw[ixyz];
        if (ipw >= 0)
        {
            rhog_out[ipw] = full_out[ixyz];
        }
    }
    ModuleBase::timer::end("Symmetry", "rhog_rotate_one");
}
