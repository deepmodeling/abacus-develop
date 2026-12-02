#include "../bse_util.h"

#include <gtest/gtest.h>
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

#ifdef __DDLA
#include "source_base/module_external/ddla_context.h"

#include <ddla/ddla_config.h>
#endif

/************************************************
 *  unit test of BSE_Util::cal_dm_trans_onebase_pblas
 ***********************************************/

/**
 * - The one-pair transition density matrix on the AO layout matches its
 *   formula, real and complex, on uneven blocks, with ScaLAPACK (no handle)
 *   and with LibDDLA CPU and GPU handles, both from the psi overload and from
 *   coefficients that are already resident in the handle's memory.
 */

namespace
{
template <typename T>
T coefficient(int ik, int ibasis, int iband);
template <>
double coefficient<double>(int ik, int ibasis, int iband)
{
    return std::sin(0.3 * ik + 0.7 * ibasis + 1.1 * iband + 0.05 * ibasis * iband);
}
template <>
std::complex<double> coefficient<std::complex<double>>(int ik, int ibasis, int iband)
{
    return std::complex<double>(coefficient<double>(ik, ibasis, iband), std::cos(0.4 * ibasis - 0.9 * iband + ik));
}

// Real: D(mu, nu) = factor c_{imo1}(mu) c_{imo2}(nu).
double expected_entry(const double factor, const double c1_mu, const double c1_nu, const double c2_mu, const double c2_nu)
{
    (void)c1_nu;
    (void)c2_mu;
    return factor * c1_mu * c2_nu;
}
// Complex: D = (factor c_{imo2} c_{imo1}^H)^T, D(mu, nu) = factor c_{imo2}(nu) conj(c_{imo1}(mu)).
std::complex<double> expected_entry(const std::complex<double> factor,
                                    const std::complex<double> c1_mu,
                                    const std::complex<double> c1_nu,
                                    const std::complex<double> c2_mu,
                                    const std::complex<double> c2_nu)
{
    (void)c1_nu;
    (void)c2_mu;
    return factor * c2_nu * std::conj(c1_mu);
}

enum class Backend
{
    scalapack,
    ddla_cpu,
    ddla_gpu
};

std::vector<Backend> backends()
{
    std::vector<Backend> all{Backend::scalapack};
#ifdef __DDLA
    all.push_back(Backend::ddla_cpu);
#if DDLA_HAS_GPU
    all.push_back(Backend::ddla_gpu);
#endif
#endif
    return all;
}

template <typename T>
void check_onebase(const int naos, const int nbands, const int nb, const Backend backend)
{
    const int nk = 2;
    BlockCyclicDistribution pc;
    pc.init(naos, nbands, nb, MPI_COMM_WORLD, false);
    Parallel_Orbitals pmat;
    pmat.para_2d().set(naos, naos, nb, pc.ictxt());
    // cal_dm_trans_onebase_pblas requires every rank to own a block of the AO matrix; the
    // sizes below satisfy this up to six ranks.
    const BlockCyclicDistribution& pm = pmat.para_2d();
    ASSERT_GT(pm.size(), 0);

    std::vector<int> ngk(nk, pc.nrloc());
    psi::Psi<T> c(nk, pc.ncloc(), pc.nrloc(), ngk, true);
    for (int ik = 0; ik < nk; ++ik)
    {
        c.fix_k(ik);
        T* const local = c.get_pointer();
        for (int lc = 0; lc < pc.ncloc(); ++lc)
        {
            for (int lr = 0; lr < pc.nrloc(); ++lr)
            {
                local[lc * pc.nrloc() + lr] = coefficient<T>(ik, pc.irglb(lr), pc.icglb(lc));
            }
        }
    }

    const ModuleBase::DdlaContext* ddla = nullptr;
#ifdef __DDLA
    ModuleBase::DdlaContext context;
    if (backend != Backend::scalapack)
    {
        context.bind(pc, backend == Backend::ddla_gpu);
        ddla = &context;
    }
#endif
    const T factor = T(0.5);
    const int pairs[3][2] = {{0, nbands - 1}, {nbands - 1, 1}, {2, 3}};
    for (int ik = 0; ik < nk; ++ik)
    {
        for (const auto& pair : pairs)
        {
            const int imo1 = pair[0];
            const int imo2 = pair[1];
            const container::Tensor from_psi
                = BSE_Util::cal_dm_trans_onebase_pblas(ddla, c, pc, ik, naos, imo1, imo2, pmat, factor);
            c.fix_k(ik);
            const ModuleBase::ddla_linalg::ResidentMatrix<T> c_k(ddla, c.get_pointer(), pc.desc());
            const container::Tensor from_resident
                = BSE_Util::cal_dm_trans_onebase_pblas(c_k, naos, imo1, imo2, pmat, factor);
            double difference = 0.0;
            for (int lc = 0; lc < pm.ncloc(); ++lc)
            {
                const int nu = pm.icglb(lc);
                for (int lr = 0; lr < pm.nrloc(); ++lr)
                {
                    const int mu = pm.irglb(lr);
                    const T expected = expected_entry(factor,
                                                      coefficient<T>(ik, mu, imo1),
                                                      coefficient<T>(ik, nu, imo1),
                                                      coefficient<T>(ik, mu, imo2),
                                                      coefficient<T>(ik, nu, imo2));
                    const std::size_t index = static_cast<std::size_t>(lc) * pm.nrloc() + lr;
                    difference = std::max(difference, std::abs(from_psi.data<T>()[index] - expected));
                    difference = std::max(difference, std::abs(from_resident.data<T>()[index] - expected));
                }
            }
            MPI_Allreduce(MPI_IN_PLACE, &difference, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
            EXPECT_LT(difference, 1e-14) << "k " << ik << " pair " << imo1 << " -> " << imo2;
        }
    }
}
} // namespace

TEST(BSEUtilTest, OnebaseTransitionDensityReal)
{
    for (const Backend backend : backends())
    {
        check_onebase<double>(13, 7, 2, backend);
        check_onebase<double>(9, 5, 1, backend);
    }
}

TEST(BSEUtilTest, OnebaseTransitionDensityComplex)
{
    for (const Backend backend : backends())
    {
        check_onebase<std::complex<double>>(13, 7, 2, backend);
        check_onebase<std::complex<double>>(9, 5, 1, backend);
    }
}
