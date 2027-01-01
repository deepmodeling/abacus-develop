#include "source_base/parallel_cell.h"
#include "source_base/parallel_device.h"
#include "source_hsolver/diag_comm_info.h"
#include "source_hsolver/diago_iter_assist.h"

#include <algorithm>
#include <array>
#include <cfenv>
#include <complex>
#include <gtest/gtest.h>

namespace
{
using Complex = std::complex<double>;
const std::array<Complex, 3> u = {{Complex(1, 1), Complex(2, -1), Complex(0, 1)}};

// H = I + u u*, S = I: the two lowest eigenvalues coincide, so no particular
// phase or orientation of their eigenvectors is the reference.
class DegenerateHamiltonian final : public hsolver::HSOperator<Complex>
{
  public:
    void update_k(const int) override {}

    void hpsi(const Complex* x, Complex* hx, const int ld, const int nvec) const override
    {
        for (int col = 0; col < nvec; ++col)
        {
            Complex overlap = 0;
            for (int i = 0; i < ld; ++i)
            {
                overlap += std::conj(u[i]) * x[col * ld + i];
            }
            for (int i = 0; i < ld; ++i)
            {
                hx[col * ld + i] = x[col * ld + i] + u[i] * overlap;
            }
        }
    }

    void spsi(const Complex* x, Complex* sx, const int ld, const int nvec) const override
    {
        const int element_count = ld * nvec;
        std::copy_n(x, element_count, sx);
    }
};

TEST(DiagoIterAssist, PoolUsesOneBasisForDegenerateBands)
{
    const ModuleBase::CommunicationDomain pool = ModuleBase::world_comm_domain();
#ifdef __MPI
    const hsolver::diag_comm_info comm(pool.communicator(), pool.rank(), pool.size());
#else
    const hsolver::diag_comm_info comm(pool.rank(), pool.size());
#endif
    // Identical local blocks make each rank's rotated slice directly comparable.
    const std::array<Complex, 9> trial = {{1, 0, 0, 0, 1, 0, 0, 0, 1}};
    psi::Psi<Complex> evc(1, 2, 3, 3, true);
    std::array<double, 2> energies = {{}};
    // Slightly different floating-point arithmetic can select another valid basis.
    const int rounding = std::fegetround();
    if (pool.rank() % 2 != 0)
    {
        std::fesetround(FE_UPWARD);
    }
    hsolver::DiagoIterAssist<Complex>::diag_subspace_init(
        DegenerateHamiltonian{}, trial.data(), 3, 3, evc, energies.data(), "lcao_in_pw", "scf", comm);
    std::fesetround(rounding);

    std::array<Complex, 6> reference;
    std::copy_n(evc.get_pointer(), reference.size(), reference.begin());
#ifdef __MPI
    Parallel_Common::bcast_data(reference.data(), reference.size(), pool.communicator(), 0);
#endif
    for (int band = 0; band < 2; ++band)
    {
        const Complex* const orbital = evc.get_pointer(band);
        Complex u_overlap = 0.0;
        double norm = 0.0;
        for (int row = 0; row < 3; ++row)
        {
            const int i = band * 3 + row;
            EXPECT_NEAR(std::abs(orbital[row] - reference[i]), 0.0, 1e-12);
            norm += std::norm(orbital[row]);
            u_overlap += std::conj(u[row]) * orbital[row];
        }
        // H acts on each local block: the projection onto u must vanish on every rank.
        EXPECT_NEAR(std::abs(u_overlap), 0.0, 1e-12);
        EXPECT_NEAR(pool.size() * norm, 1.0, 1e-12);
        EXPECT_NEAR(energies[band], 1.0, 1e-12);
    }

    const Complex* const first_band = evc.get_pointer(0);
    const Complex* const second_band = evc.get_pointer(1);
    Complex band_overlap = 0.0;
    for (int row = 0; row < 3; ++row)
    {
        band_overlap += std::conj(first_band[row]) * second_band[row];
    }
#ifdef __MPI
    Parallel_Common::reduce_data(&band_overlap, 1, pool.communicator());
#endif
    EXPECT_NEAR(std::abs(band_overlap), 0.0, 1e-12);
}
} // namespace
