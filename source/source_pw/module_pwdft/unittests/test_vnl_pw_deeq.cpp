#include "source_base/constants.h"
#include "source_base/matrix3.h"
#include "source_base/parallel_cell.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"
#include "source_pw/module_pwdft/vnl_pw_qrad.h"

#include <cmath>
#include <gtest/gtest.h>

namespace
{
// With a unit real Q(G) at the origin, the projection is the sum of
// Fourier coefficients. Include the stored (0,0,+/-1) pair, modes along
// both possible reduced axes, and their highest discrete frequencies.
double project_at_origin(const bool gamma_only, const bool xprime, const int nx, const int ny)
{
    ModulePW::PW_Basis basis;
#ifdef __MPI
    ModuleBase::CommunicationDomain pool;
    pool.initialize(POOL_WORLD);
    const int size = pool.size();
    const int rank = pool.rank();
    basis.initmpi(size, rank, POOL_WORLD);
#endif
    const ModuleBase::Matrix3 lattice;
    const int nz = 8;
    basis.setfullpw(true);
    basis.initgrids(6.0, lattice, nx, ny, nz);
    basis.initparameters(gamma_only, 10.0, 1, xprime);
    basis.setuptransform();
    basis.collect_local_pw();
    ModuleBase::matrix potential(1, basis.nrxx);
    for (int ix = 0; ix < nx; ++ix)
    {
        const double x = ModuleBase::TWO_PI * ix / nx;
        const double high_x = (nx / 2) * x;
        for (int iy = 0; iy < ny; ++iy)
        {
            const double y = ModuleBase::TWO_PI * iy / ny;
            const double high_y = (ny / 2) * y;
            for (int iz = 0; iz < basis.nplane; ++iz)
            {
                const double z = ModuleBase::TWO_PI * (iz + basis.startz_current) / nz;
                const int index = (ix * ny + iy) * basis.nplane + iz;
                potential(0, index) = 1.0 + 2.0 * std::cos(z) + 3.0 * std::cos(x) + 4.0 * std::cos(y)
                                      + 5.0 * std::cos(high_x) + 6.0 * std::cos(high_y);
            }
        }
    }
    const ModuleBase::ComplexMatrix spectrum = pw::uspp::weighted_fourier_potential(basis, potential);
    double projection = 0.0;
    for (int k = 0; k < basis.npw; ++k)
    {
        projection += spectrum(0, k).real();
    }
    Parallel_Reduce::reduce_pool(projection);
    return projection;
}

TEST(UsppPotential, GammaProjectionMatchesFullGrid)
{
    for (const int nx : {8, 9})
    {
        const int ny = nx + 1;
        const double full = project_at_origin(false, true, nx, ny);
        EXPECT_NEAR(full, 21.0, 1e-12);
        for (const bool xprime : {true, false})
        {
            const double half = project_at_origin(true, xprime, nx, ny);
            EXPECT_NEAR(half, full, 1e-12);
        }
    }
}
} // namespace
