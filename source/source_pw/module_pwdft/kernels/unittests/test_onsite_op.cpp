#include "gtest/gtest.h"

#if defined(__CUDA)

#include "source_base/module_device/memory_op.h"
#include "source_pw/module_pwdft/kernels/onsite_op.h"

#include <cmath>
#include <complex>
#include <vector>

namespace
{

using Complex = std::complex<double>;

void spin_constraint_projectors_ref(int bands,
                                    int npol,
                                    int nkb,
                                    int sign,
                                    const std::vector<double>& lambda,
                                    const std::vector<Complex>& becp,
                                    std::vector<Complex>& ps)
{
    ps.assign(static_cast<size_t>(bands) * npol * nkb, Complex(0.0, 0.0));
    for (int band = 0; band < bands; ++band)
    {
        for (int ip = 0; ip < nkb; ++ip)
        {
            const size_t row = static_cast<size_t>(band) * npol * nkb + ip;
            const double lx = lambda[3 * ip];
            const double ly = lambda[3 * ip + 1];
            const double lz = lambda[3 * ip + 2];
            if (npol == 2)
            {
                const Complex diag(lz, 0.0);
                const Complex plus(lx, ly);
                const Complex minus(lx, -ly);
                const Complex up = becp[row];
                const Complex down = becp[row + nkb];
                ps[row] = diag * up + minus * down;
                ps[row + nkb] = plus * up - diag * down;
            }
            else
            {
                ps[row] = (lz * sign) * becp[row];
            }
        }
    }
}

void accumulate_moments_ref(int bands,
                            int npol,
                            int atoms,
                            int nkb,
                            int sign,
                            const std::vector<int>& offsets,
                            const std::vector<double>& weights,
                            const std::vector<Complex>& becp,
                            std::vector<double>& mi_xyz)
{
    for (int atom = 0; atom < atoms; ++atom)
    {
        for (int band = 0; band < bands; ++band)
        {
            const double weight = weights[band];
            if (weight == 0.0)
            {
                continue;
            }
            double up_norm = 0.0;
            double down_norm = 0.0;
            double cross_real = 0.0;
            double cross_imag = 0.0;
            for (int proj = offsets[atom]; proj < offsets[atom + 1]; ++proj)
            {
                const size_t row = static_cast<size_t>(band) * npol * nkb + proj;
                const Complex up = becp[row];
                up_norm += std::norm(up);
                if (npol == 2)
                {
                    const Complex down = becp[row + nkb];
                    down_norm += std::norm(down);
                    cross_real += up.real() * down.real() + up.imag() * down.imag();
                    cross_imag += up.real() * down.imag() - up.imag() * down.real();
                }
            }
            if (npol == 2)
            {
                mi_xyz[3 * atom] += weight * 2.0 * cross_real;
                mi_xyz[3 * atom + 1] += weight * 2.0 * cross_imag;
                mi_xyz[3 * atom + 2] += weight * (up_norm - down_norm);
            }
            else
            {
                mi_xyz[3 * atom + 2] += weight * sign * up_norm;
            }
        }
    }
}

std::vector<Complex> make_becp(int bands, int npol, int nkb, double phase_shift)
{
    const size_t total = static_cast<size_t>(bands) * npol * nkb;
    std::vector<Complex> data(total, Complex(0.0, 0.0));
    for (size_t i = 0; i < total; ++i)
    {
        const double re = 0.25 * std::cos(0.37 * (i + 1) + phase_shift);
        const double im = 0.21 * std::sin(0.53 * (i + 1) - phase_shift);
        data[i] = Complex(re, im);
    }
    return data;
}

std::vector<double> make_lambda(int nkb)
{
    std::vector<double> lambda(static_cast<size_t>(nkb) * 3, 0.0);
    for (int ip = 0; ip < nkb; ++ip)
    {
        lambda[3 * ip] = 0.4 * std::sin(ip + 0.3);
        lambda[3 * ip + 1] = -0.35 * std::cos(ip + 0.7);
        lambda[3 * ip + 2] = 0.55 * std::cos(0.5 * ip + 0.2);
    }
    return lambda;
}

} // namespace

TEST(OnsiteOpDeltaSpinGpuTest, SpinConstraintProjectorsScalarAndSpinor)
{
    const int bands = 4;
    const int nkb = 7;
    const std::vector<double> lambda = make_lambda(nkb);

    double* d_lambda = nullptr;
    base_device::memory::resize_memory_op<double, base_device::DEVICE_GPU>()(d_lambda, lambda.size());
    base_device::memory::synchronize_memory_op<double, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        d_lambda, lambda.data(), lambda.size());

    for (int npol : {1, 2})
    {
        const std::vector<int> signs = (npol == 1) ? std::vector<int>{1, -1} : std::vector<int>{1};
        for (int sign : signs)
        {
            const std::vector<Complex> becp = make_becp(bands, npol, nkb, 0.2 * sign);
            std::vector<Complex> ps_ref;
            spin_constraint_projectors_ref(bands, npol, nkb, sign, lambda, becp, ps_ref);

            // Pre-fill ps with non-zero sentinels to confirm complete overwrite.
            std::vector<Complex> ps_gpu(becp.size(), Complex(99.0, -42.0));
            Complex* d_becp = nullptr;
            Complex* d_ps = nullptr;
            base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_becp, becp.size());
            base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_ps, ps_gpu.size());
            base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
                d_becp, becp.data(), becp.size());
            base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
                d_ps, ps_gpu.data(), ps_gpu.size());

            hamilt::spin_constraint_projectors_gpu(bands, npol, nkb, sign, d_lambda, d_becp, d_ps);

            base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
                ps_gpu.data(), d_ps, ps_gpu.size());
            for (size_t i = 0; i < ps_ref.size(); ++i)
            {
                EXPECT_NEAR(ps_gpu[i].real(), ps_ref[i].real(), 1e-14) << "npol=" << npol << " idx=" << i;
                EXPECT_NEAR(ps_gpu[i].imag(), ps_ref[i].imag(), 1e-14) << "npol=" << npol << " idx=" << i;
            }

            base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_becp);
            base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_ps);
        }
    }

    base_device::memory::delete_memory_op<double, base_device::DEVICE_GPU>()(d_lambda);
}

TEST(OnsiteOpDeltaSpinGpuTest, AccumulateProjectorMomentsScalarAndSpinor)
{
    const int bands = 5;
    // Include an empty atom (nh == 0 for atom 1) to exercise arbitrary offsets.
    const std::vector<int> offsets = {0, 3, 3, 7};
    const int atoms = static_cast<int>(offsets.size()) - 1;
    const int nkb = offsets.back();
    const std::vector<double> weights_k0 = {1.0, 0.0, 0.75, 0.25, 0.5};
    const std::vector<double> weights_k1 = {0.5, 0.8, 0.0, 1.0, 0.1};

    int* d_offsets = nullptr;
    double* d_weights = nullptr;
    double* d_mi = nullptr;
    base_device::memory::resize_memory_op<int, base_device::DEVICE_GPU>()(d_offsets, offsets.size());
    base_device::memory::resize_memory_op<double, base_device::DEVICE_GPU>()(d_weights, bands);
    base_device::memory::resize_memory_op<double, base_device::DEVICE_GPU>()(d_mi, 3 * atoms);
    base_device::memory::synchronize_memory_op<int, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
        d_offsets, offsets.data(), offsets.size());

    for (int npol : {1, 2})
    {
        std::vector<double> mi_ref(3 * atoms, 0.0);
        base_device::memory::set_memory_op<double, base_device::DEVICE_GPU>()(d_mi, 0, 3 * atoms);

        const std::vector<Complex> becp_k0 = make_becp(bands, npol, nkb, 0.15);
        const std::vector<Complex> becp_k1 = make_becp(bands, npol, nkb, 0.85);
        const int sign_k0 = 1;
        const int sign_k1 = (npol == 1) ? -1 : 1;

        accumulate_moments_ref(bands, npol, atoms, nkb, sign_k0, offsets, weights_k0, becp_k0, mi_ref);
        accumulate_moments_ref(bands, npol, atoms, nkb, sign_k1, offsets, weights_k1, becp_k1, mi_ref);

        Complex* d_becp = nullptr;
        base_device::memory::resize_memory_op<Complex, base_device::DEVICE_GPU>()(d_becp, becp_k0.size());

        base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            d_becp, becp_k0.data(), becp_k0.size());
        base_device::memory::synchronize_memory_op<double, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            d_weights, weights_k0.data(), bands);
        hamilt::accumulate_projector_moments_gpu(bands, npol, atoms, nkb, sign_k0, d_offsets, d_weights, d_becp, d_mi);

        base_device::memory::synchronize_memory_op<Complex, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            d_becp, becp_k1.data(), becp_k1.size());
        base_device::memory::synchronize_memory_op<double, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
            d_weights, weights_k1.data(), bands);
        hamilt::accumulate_projector_moments_gpu(bands, npol, atoms, nkb, sign_k1, d_offsets, d_weights, d_becp, d_mi);

        std::vector<double> mi_gpu(3 * atoms, 0.0);
        base_device::memory::synchronize_memory_op<double, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(
            mi_gpu.data(), d_mi, mi_gpu.size());

        for (size_t i = 0; i < mi_ref.size(); ++i)
        {
            EXPECT_NEAR(mi_gpu[i], mi_ref[i], 1e-13) << "npol=" << npol << " idx=" << i;
        }

        base_device::memory::delete_memory_op<Complex, base_device::DEVICE_GPU>()(d_becp);
    }

    base_device::memory::delete_memory_op<int, base_device::DEVICE_GPU>()(d_offsets);
    base_device::memory::delete_memory_op<double, base_device::DEVICE_GPU>()(d_weights);
    base_device::memory::delete_memory_op<double, base_device::DEVICE_GPU>()(d_mi);
}

#endif // __CUDA
