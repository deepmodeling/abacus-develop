#include "source_pw/module_pwdft/kernels/exx_rotate_op.h"

#include "source_base/constants.h"
#include "source_base/module_device/memory_op.h"

#include <cmath>
#include <complex>
#include <vector>
#include <gtest/gtest.h>

namespace
{
// Build a periodic part u_k(r) = exp(i 2*pi * G . r) on an (nx, ny, nz) grid.
std::vector<std::complex<double>> make_plane_wave(
    const int nx,
    const int ny,
    const int nz,
    const ModuleBase::Vector3<double>& g_vec)
{
    const std::size_t nxyz = static_cast<std::size_t>(nx) * ny * nz;
    std::vector<std::complex<double>> u(nxyz);
    for (int ix = 0; ix < nx; ++ix)
    {
        for (int iy = 0; iy < ny; ++iy)
        {
            for (int iz = 0; iz < nz; ++iz)
            {
                const std::size_t ir = (static_cast<std::size_t>(ix) * ny + iy) * nz + iz;
                const double arg = ModuleBase::TWO_PI
                                   * (g_vec.x * ix / nx + g_vec.y * iy / ny + g_vec.z * iz / nz);
                u[ir] = std::polar(1.0, arg);
            }
        }
    }
    return u;
}

// Verify psi_{k_full}(r) == psi_{k_rep}(r*R + t) (or its conjugate when time_reversal is true).
void verify_bloch_transform(
    const int nx,
    const int ny,
    const int nz,
    const hamilt::ExxRotateParams& params,
    const ModuleBase::Vector3<double>& g_rep,
    const std::vector<std::complex<double>>& u_full,
    const double tol)
{
    const ModuleBase::Matrix3& rot = params.gmatrix;
    const ModuleBase::Vector3<double>& t = params.gtrans;
    for (int ix = 0; ix < nx; ++ix)
    {
        for (int iy = 0; iy < ny; ++iy)
        {
            for (int iz = 0; iz < nz; ++iz)
            {
                const std::size_t ir = (static_cast<std::size_t>(ix) * ny + iy) * nz + iz;
                const double rx = static_cast<double>(ix) / nx;
                const double ry = static_cast<double>(iy) / ny;
                const double rz = static_cast<double>(iz) / nz;
                const double rep_x = rx * rot.e11 + ry * rot.e21 + rz * rot.e31 + t.x;
                const double rep_y = rx * rot.e12 + ry * rot.e22 + rz * rot.e32 + t.y;
                const double rep_z = rx * rot.e13 + ry * rot.e23 + rz * rot.e33 + t.z;

                const double arg_rep = ModuleBase::TWO_PI
                                       * ((params.rep_kvec_d.x + g_rep.x) * rep_x
                                          + (params.rep_kvec_d.y + g_rep.y) * rep_y
                                          + (params.rep_kvec_d.z + g_rep.z) * rep_z);
                std::complex<double> psi_expected = std::polar(1.0, arg_rep);
                if (params.time_reversal)
                {
                    psi_expected = std::conj(psi_expected);
                }
                const double arg_full = ModuleBase::TWO_PI
                                        * (params.full_kvec_d.x * rx + params.full_kvec_d.y * ry
                                           + params.full_kvec_d.z * rz);
                const std::complex<double> psi_actual = std::polar(1.0, arg_full) * u_full[ir];
                EXPECT_NEAR(psi_actual.real(), psi_expected.real(), tol);
                EXPECT_NEAR(psi_actual.imag(), psi_expected.imag(), tol);
            }
        }
    }
}
} // namespace

TEST(ExxRotateOpTest, NonsymmorphicHexagonalRotationAndTimeReversalCpu)
{
    const int nx = 12;
    const int ny = 12;
    const int nz = 18;
    const std::size_t nxyz = static_cast<std::size_t>(nx) * ny * nz;
    // Wurtzite hexagonal basal rotation R and fractional translation (1/3, 2/3, 1/2).
    const ModuleBase::Matrix3 rot(0.0, -1.0, 0.0, 1.0, -1.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Vector3<double> trans(1.0 / 3.0, 2.0 / 3.0, 0.5);
    const ModuleBase::Vector3<double> k_rep(0.25, 0.0, 0.25);
    const ModuleBase::Vector3<double> g_rep(1.0, -2.0, 1.0);
    const std::vector<std::complex<double>> u_rep = make_plane_wave(nx, ny, nz, g_rep);

    // Non-TR: k_full = k_rep * R^T.
    hamilt::ExxRotateParams params;
    params.gmatrix = rot;
    params.gtrans = trans;
    params.rep_kvec_d = k_rep;
    params.full_kvec_d = k_rep * rot.Transpose();
    params.time_reversal = false;

    const double bloch_tol = 1.0e-12;
    const double conj_tol = 1.0e-15;

    std::vector<std::complex<double>> u_full(nxyz);
    hamilt::exx_rot_real<std::complex<double>, base_device::DEVICE_CPU>(
        nx, ny, nz, params, u_rep.data(), u_full.data());
    verify_bloch_transform(nx, ny, nz, params, g_rep, u_full, bloch_tol);

    // Time-reversal: k_full = -k_rep * R^T.
    params.full_kvec_d = -(k_rep * rot.Transpose());
    params.time_reversal = true;
    hamilt::exx_rot_real<std::complex<double>, base_device::DEVICE_CPU>(
        nx, ny, nz, params, u_rep.data(), u_full.data());
    verify_bloch_transform(nx, ny, nz, params, g_rep, u_full, bloch_tol);

    // Pure conjugation in-place.
    std::vector<std::complex<double>> conj_buf = u_rep;
    hamilt::exx_conj_real<std::complex<double>, base_device::DEVICE_CPU>(
        conj_buf.data(), conj_buf.data(), nxyz);
    for (std::size_t ir = 0; ir < nxyz; ++ir)
    {
        EXPECT_NEAR(conj_buf[ir].real(), u_rep[ir].real(), conj_tol);
        EXPECT_NEAR(conj_buf[ir].imag(), -u_rep[ir].imag(), conj_tol);
    }
}

#ifdef __CUDA
TEST(ExxRotateOpTest, CudaMatchesCpuForHexagonalRotationAndTimeReversal)
{
    const int nx = 12;
    const int ny = 12;
    const int nz = 18;
    const std::size_t nxyz = static_cast<std::size_t>(nx) * ny * nz;
    const ModuleBase::Matrix3 rot(0.0, -1.0, 0.0, 1.0, -1.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Vector3<double> trans(1.0 / 3.0, 2.0 / 3.0, 0.5);
    const ModuleBase::Vector3<double> k_rep(0.25, 0.0, 0.25);
    const ModuleBase::Vector3<double> g_rep(1.0, -2.0, 1.0);
    const std::vector<std::complex<double>> u_rep = make_plane_wave(nx, ny, nz, g_rep);

    std::complex<double>* d_in = nullptr;
    std::complex<double>* d_out = nullptr;
    base_device::memory::resize_memory_op<std::complex<double>, base_device::DEVICE_GPU>()(d_in, nxyz);
    base_device::memory::resize_memory_op<std::complex<double>, base_device::DEVICE_GPU>()(d_out, nxyz);
    base_device::memory::synchronize_memory_op<std::complex<double>, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        d_in, u_rep.data(), nxyz);

    const double bloch_tol = 1.0e-12;
    for (int tr = 0; tr < 2; ++tr)
    {
        hamilt::ExxRotateParams params;
        params.gmatrix = rot;
        params.gtrans = trans;
        params.rep_kvec_d = k_rep;
        params.time_reversal = (tr == 1);
        params.full_kvec_d = params.time_reversal ? -(k_rep * rot.Transpose()) : (k_rep * rot.Transpose());

        hamilt::exx_rot_real<std::complex<double>, base_device::DEVICE_GPU>(
            nx, ny, nz, params, d_in, d_out);
        std::vector<std::complex<double>> h_out(nxyz);
        base_device::memory::synchronize_memory_op<std::complex<double>, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
            h_out.data(), d_out, nxyz);
        verify_bloch_transform(nx, ny, nz, params, g_rep, h_out, bloch_tol);
    }

    base_device::memory::delete_memory_op<std::complex<double>, base_device::DEVICE_GPU>()(d_in);
    base_device::memory::delete_memory_op<std::complex<double>, base_device::DEVICE_GPU>()(d_out);
}
#endif
