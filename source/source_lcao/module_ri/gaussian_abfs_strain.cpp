#include "gaussian_abfs.h"
#include "source_base/constants.h"
#include "source_base/module_math/module_ylm/ylm.h"

#include <cmath>
#include <complex>

Gaussian_Abfs::Strain Gaussian_Abfs::massidda_strain(int qdiv, double exponent) const
{
    Strain derivative{};
    for (int i = 0; i < n_cells[0]; ++i)
    {
        if (check_gamma[0][i])
        {
            continue;
        }
        const ModuleBase::Vector3<double> k = tpiba * qGvecs[0][i];
        const double k2 = k.norm2();
        const double f = std::exp(-exponent * k2) * std::pow(k2, -0.5 * qdiv);
        const double radial = f * (2 * exponent + qdiv / k2);
        for (size_t a = 0; a < 3; ++a)
        {
            for (size_t b = 0; b < 3; ++b)
            {
                derivative[a][b] += radial * k[a] * k[b];
            }
        }
    }
    return derivative;
}

std::vector<Gaussian_Abfs::ComplexGradient> Gaussian_Abfs::strain_sum(
    size_t ik, size_t b, double power, double exponent, bool exclude_gamma,
    int lmax, const ModuleBase::Vector3<double>& tau) const
{
    const int nlm = (lmax + 1) * (lmax + 1);
    const int ngrad = 3 * nlm;
    std::vector<ComplexGradient> sum(nlm);
    std::vector<double> solid(nlm);
    std::vector<double> gradient(ngrad);
    for (int i = 0; i < n_cells[ik]; ++i)
    {
        if (exclude_gamma && check_gamma[ik][i])
        {
            continue;
        }
        const ModuleBase::Vector3<double>& q = qGvecs[ik][i];
        const ModuleBase::Vector3<double> k = tpiba * q;
        const double k2 = k.norm2();
        ModuleBase::Ylm::grad_rl_sph_harm(lmax, k.x, k.y, k.z, solid.data(), gradient.data());
        // k -> (I - strain^T) k, so the phase is invariant and
        // d/d strain(a,b) acts as -k_a d/d k_b on the remaining kernel.
        const std::complex<double> phase = ModuleBase::TWO_PI * ModuleBase::IMAG_UNIT * (q * tau);
        const std::complex<double> factor = std::exp(phase - exponent * k2) * std::pow(k2, 0.5 * power);
        const double radial = k2 == 0 ? 0.0 : (2 * exponent - power / k2) * k[b];
        for (int lm = 0; lm < nlm; ++lm)
        {
            const std::complex<double> slope = factor * (radial * solid[lm] - gradient[3 * lm + b]);
            for (size_t a = 0; a < 3; ++a)
            {
                sum[lm][a] += k[a] * slope;
            }
            sum[lm][b] -= factor * solid[lm]; // derivative of 1 / volume
        }
    }
    return sum;
}
