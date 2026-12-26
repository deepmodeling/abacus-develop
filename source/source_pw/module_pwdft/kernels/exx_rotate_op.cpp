#include "source_pw/module_pwdft/kernels/exx_rotate_op.h"

#include "source_base/constants.h"
#include "source_base/module_device/types.h"
#include "source_base/tool_quit.h"

#include <cmath>
#include <complex>
#include <cstddef>

namespace hamilt
{
namespace
{
int wrap_grid_idx(const int idx, const int dim)
{
    const int rem = idx % dim;
    return rem < 0 ? rem + dim : rem;
}

template <typename T>
void conj_real_cpu(const T* in, T* out, const std::size_t nxyz)
{
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (std::size_t ir = 0; ir < nxyz; ++ir)
    {
        out[ir] = std::conj(in[ir]);
    }
}

template <typename T>
void rot_real_cpu(
    const int nx,
    const int ny,
    const int nz,
    const ExxRotateParams& params,
    const T* in,
    T* out)
{
    using Real = typename T::value_type;
    const std::size_t nyz = static_cast<std::size_t>(ny) * static_cast<std::size_t>(nz);
    const std::size_t nxyz = static_cast<std::size_t>(nx) * nyz;
    const double inv_nx = 1.0 / static_cast<double>(nx);
    const double inv_ny = 1.0 / static_cast<double>(ny);
    const double inv_nz = 1.0 / static_cast<double>(nz);
    const double full_sign = params.time_reversal ? 1.0 : -1.0;
    const ModuleBase::Matrix3& r = params.gmatrix;
    const ModuleBase::Vector3<double>& t = params.gtrans;
    const ModuleBase::Vector3<double>& k_rep = params.rep_kvec_d;
    const ModuleBase::Vector3<double>& k_full = params.full_kvec_d;

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (std::size_t ir = 0; ir < nxyz; ++ir)
    {
        const int iz = static_cast<int>(ir % static_cast<std::size_t>(nz));
        const std::size_t ixy = ir / static_cast<std::size_t>(nz);
        const int iy = static_cast<int>(ixy % static_cast<std::size_t>(ny));
        const int ix = static_cast<int>(ixy / static_cast<std::size_t>(ny));

        const double rx = static_cast<double>(ix) * inv_nx;
        const double ry = static_cast<double>(iy) * inv_ny;
        const double rz = static_cast<double>(iz) * inv_nz;

        const double rep_x = rx * r.e11 + ry * r.e21 + rz * r.e31 + t.x;
        const double rep_y = rx * r.e12 + ry * r.e22 + rz * r.e32 + t.y;
        const double rep_z = rx * r.e13 + ry * r.e23 + rz * r.e33 + t.z;

        const int raw_ix = static_cast<int>(std::llround(rep_x * nx));
        const int raw_iy = static_cast<int>(std::llround(rep_y * ny));
        const int raw_iz = static_cast<int>(std::llround(rep_z * nz));
        const int rep_ix = wrap_grid_idx(raw_ix, nx);
        const int rep_iy = wrap_grid_idx(raw_iy, ny);
        const int rep_iz = wrap_grid_idx(raw_iz, nz);
        const std::size_t rep_ir = static_cast<std::size_t>(rep_iz)
                                   + static_cast<std::size_t>(rep_iy) * static_cast<std::size_t>(nz)
                                   + static_cast<std::size_t>(rep_ix) * nyz;

        const double k_dot_rep = k_rep.x * rep_x + k_rep.y * rep_y + k_rep.z * rep_z;
        const double k_dot_full = k_full.x * rx + k_full.y * ry + k_full.z * rz;
        const double phase_arg = ModuleBase::TWO_PI * (k_dot_rep + full_sign * k_dot_full);
        const Real cos_p = static_cast<Real>(std::cos(phase_arg));
        const Real sin_p = static_cast<Real>(std::sin(phase_arg));
        const T phase(cos_p, sin_p);
        T psi_rot = phase * in[rep_ir];
        if (params.time_reversal)
        {
            psi_rot = std::conj(psi_rot);
        }
        out[ir] = psi_rot;
    }
}
} // namespace

template <>
void exx_conj_real<std::complex<float>, base_device::DEVICE_CPU>(
    const std::complex<float>* in,
    std::complex<float>* out,
    const std::size_t nxyz)
{
    conj_real_cpu(in, out, nxyz);
}

template <>
void exx_conj_real<std::complex<double>, base_device::DEVICE_CPU>(
    const std::complex<double>* in,
    std::complex<double>* out,
    const std::size_t nxyz)
{
    conj_real_cpu(in, out, nxyz);
}

template <>
void exx_rot_real<std::complex<float>, base_device::DEVICE_CPU>(
    const int nx,
    const int ny,
    const int nz,
    const ExxRotateParams& params,
    const std::complex<float>* in,
    std::complex<float>* out)
{
    rot_real_cpu(nx, ny, nz, params, in, out);
}

template <>
void exx_rot_real<std::complex<double>, base_device::DEVICE_CPU>(
    const int nx,
    const int ny,
    const int nz,
    const ExxRotateParams& params,
    const std::complex<double>* in,
    std::complex<double>* out)
{
    rot_real_cpu(nx, ny, nz, params, in, out);
}

#if defined(__ROCM) && !defined(__CUDA)
template <>
void exx_conj_real<std::complex<float>, base_device::DEVICE_GPU>(
    const std::complex<float>*,
    std::complex<float>*,
    std::size_t)
{
    ModuleBase::WARNING_QUIT("exx_rotate_op", "Reduced-k PW EXX real-space symmetry is not yet supported on ROCm.");
}

template <>
void exx_conj_real<std::complex<double>, base_device::DEVICE_GPU>(
    const std::complex<double>*,
    std::complex<double>*,
    std::size_t)
{
    ModuleBase::WARNING_QUIT("exx_rotate_op", "Reduced-k PW EXX real-space symmetry is not yet supported on ROCm.");
}

template <>
void exx_rot_real<std::complex<float>, base_device::DEVICE_GPU>(
    int,
    int,
    int,
    const ExxRotateParams&,
    const std::complex<float>*,
    std::complex<float>*)
{
    ModuleBase::WARNING_QUIT("exx_rotate_op", "Reduced-k PW EXX real-space symmetry is not yet supported on ROCm.");
}

template <>
void exx_rot_real<std::complex<double>, base_device::DEVICE_GPU>(
    int,
    int,
    int,
    const ExxRotateParams&,
    const std::complex<double>*,
    std::complex<double>*)
{
    ModuleBase::WARNING_QUIT("exx_rotate_op", "Reduced-k PW EXX real-space symmetry is not yet supported on ROCm.");
}
#endif

} // namespace hamilt
