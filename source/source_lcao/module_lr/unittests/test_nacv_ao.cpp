/** @file test_nacv_ao.cpp
 * @brief Check real Gamma interstate densities in an orthonormal four-orbital basis.
 */
#include "../nacv_ao.h"
#include "../utils/lr_util.h"
#include <cmath>
#include <gtest/gtest.h>

TEST(NacvAo, SpinWeightsAndParticleHoleOrientation)
{
    Parallel_Blkcyclic ao;
    LR_Util::setup_2d_division(ao, 1, 4, 4);
    std::vector<Parallel_Blkcyclic> px(2);
    for (Parallel_Blkcyclic &layout : px)
    {
#ifdef __MPI
        LR_Util::setup_2d_division(layout, 1, 2, 2, ao.ictxt());
#else
        layout.set_serial(2, 2);
#endif
    }
    psi::Psi<double> orbitals(2, ao.ncloc(), ao.nrloc(), ao.nrloc(), true);
    orbitals.zero_out();
    for (int col = 0; col < ao.ncloc(); ++col)
    {
        for (int row = 0; row < ao.nrloc(); ++row)
        {
            if (ao.irglb(row) == ao.icglb(col))
            {
                orbitals(0, col, row) = 1.0;
                orbitals(1, col, row) = 1.0;
            }
        }
    }
    const std::vector<int> counts{2, 2};
    const LR::NacvOrbitals basis{ao, ao, px, orbitals, counts, counts, 1, 4};
    const Parallel_Blkcyclic &transitions = px[0];
    std::vector<double> bra(2 * transitions.size(), 0.0);
    std::vector<double> ket(transitions.size(), 0.0);
    // Alpha excites 0 to 2, beta excites 1 to 3. The ket shares one hole and one particle with alpha.
    const double weight = std::sqrt(0.5);
    for (int col = 0; col < transitions.ncloc(); ++col)
    {
        for (int row = 0; row < transitions.nrloc(); ++row)
        {
            const int index = col * transitions.nrloc() + row;
            const int occ = transitions.icglb(col);
            const int virt = transitions.irglb(row);
            if (occ == virt)
            {
                bra[occ * transitions.size() + index] = 1.0;
            }
            else
            {
                ket[index] = weight;
            }
        }
    }
    const ct::Tensor singlet = LR::nac_density_ao(basis, true, false, nullptr, bra.data(), 0);
    const ct::Tensor uks = LR::nac_density_ao(basis, true, true, nullptr, bra.data(), 0);
    const ct::Tensor pair = LR::nac_density_ao(basis, false, false, bra.data(), ket.data(), 0);
    const ct::Tensor skew = LR::antisymmetric_ao_density(pair, ao);

    // Column-major indices for |2><0|, |3><1| and the particle and hole blocks.
    double closed[16]{};
    double open[16]{};
    double excited[16]{};
    double connection[16]{};
    closed[2] = std::sqrt(2.0);
    open[2] = 1.0;
    open[7] = 1.0;
    excited[11] = weight;
    excited[4] = -weight;
    connection[11] = weight;
    connection[14] = -weight;
    connection[4] = -weight;
    connection[1] = weight;
    for (int col = 0; col < ao.ncloc(); ++col)
    {
        for (int row = 0; row < ao.nrloc(); ++row)
        {
            const int local = col * ao.nrloc() + row;
            const int global = ao.icglb(col) * 4 + ao.irglb(row);
            EXPECT_DOUBLE_EQ(singlet.data<double>()[local], closed[global]);
            EXPECT_DOUBLE_EQ(uks.data<double>()[local], open[global]);
            EXPECT_DOUBLE_EQ(pair.data<double>()[local], excited[global]);
            EXPECT_DOUBLE_EQ(skew.data<double>()[local], connection[global]);
        }
    }
}
