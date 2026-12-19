#include "source_base/constants.h"
#include "source_base/parallel_cell.h"
#include "source_base/parallel_global.h"
#include "source_basis/module_pw/pw_basis_big.h"
#include "source_basis/module_pw/pw_basis_k_big.h"
#include "source_cell/unitcell.h"
#include "source_pw/module_dfpt/dfpt_hamilt_shift.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <vector>

namespace
{
using Complex = std::complex<double>;
using Vector = ModuleBase::Vector3<double>;
using Field = std::vector<Complex>;
using Domain = ModuleBase::CommunicationDomain;

constexpr double wave_cutoff = 4.125;
constexpr double charge_cutoff = 4 * wave_cutoff;
constexpr double tolerance = 2.0e-12;
const Vector gamma(0, 0, 0);
const Vector mode(-1, 1, -1);

int signed_index(int i, int n) { return i > n / 2 ? i - n : i; }

// Count every signed Miller index on the full FFT grid, including the
// complement of the cutoff sphere. With lat0 = 2 pi, G is integral.
void check_sphere(
    const Domain &pool,
    const ModulePW::PW_Basis &grid,
    const std::vector<Vector> &vectors,
    const Vector &k,
    double cutoff)
{
    std::vector<int> owners(grid.nxyz, 0);
    for (const Vector &g : vectors)
    {
        const int x = (static_cast<int>(g.x) + grid.nx) % grid.nx;
        const int y = (static_cast<int>(g.y) + grid.ny) % grid.ny;
        const int z = (static_cast<int>(g.z) + grid.nz) % grid.nz;
        const int index = (x * grid.ny + y) * grid.nz + z;
        if (index >= 0 && index < grid.nxyz)
        {
            ++owners[index];
        }
        EXPECT_EQ(g.x, signed_index(x, grid.nx));
        EXPECT_EQ(g.y, signed_index(y, grid.ny));
        EXPECT_EQ(g.z, signed_index(z, grid.nz));
    }
    pool.sum(owners.data(), grid.nxyz);
    for (int i = 0; i < grid.nxyz; ++i)
    {
        const int xy = i / grid.nz;
        const int ix = xy / grid.ny;
        const int iy = xy % grid.ny;
        const int iz = i % grid.nz;
        const int gx = signed_index(ix, grid.nx);
        const int gy = signed_index(iy, grid.ny);
        const int gz = signed_index(iz, grid.nz);
        const Vector g(gx, gy, gz);
        const Vector gk = g + k;
        const int expected = gk.norm2() <= cutoff ? 1 : 0;
        EXPECT_EQ(owners[i], expected) << "cell " << i;
    }
}

void check_field(const Field &actual, const Field &expected)
{
    for (size_t i = 0; i < expected.size(); ++i)
    {
        const Complex delta = actual[i] - expected[i];
        EXPECT_LE(std::abs(delta), tolerance) << "local index " << i;
    }
}

// The two Fourier coefficients are also the exact normalized forward
// transform. No electronic Bloch phase enters the periodic part.
Field coefficients(const std::vector<Vector> &vectors, Complex constant, Complex harmonic)
{
    Field result(vectors.size());
    for (size_t i = 0; i < vectors.size(); ++i)
    {
        if (vectors[i] == gamma)
        {
            result[i] = constant;
        }
        if (vectors[i] == mode)
        {
            result[i] = harmonic;
        }
    }
    return result;
}

Field local_phase(const ModulePW::PW_Basis &grid)
{
    Field phase(grid.nrxx);
    for (int i = 0; i < grid.nrxx; ++i)
    {
        const int xy = i / grid.nplane;
        const double x = static_cast<double>(xy / grid.ny) / grid.nx;
        const double y = static_cast<double>(xy % grid.ny) / grid.ny;
        const double z = static_cast<double>(grid.startz_current + i % grid.nplane) / grid.nz;
        const Vector r(x, y, z);
        const double angle = ModuleBase::TWO_PI * (mode * r);
        phase[i] = std::polar(1.0, angle);
    }
    return phase;
}

void check_transforms(
    const Domain &pool,
    ModulePW::PW_Basis &rho,
    ModulePW::PW_Basis_K &wfc,
    const ModuleDFPT::DFPT_HamiltShift &op,
    int ik,
    const std::vector<Vector> &density_g,
    const Field &phase,
    Complex constant)
{
    const Complex harmonic(0.25, 0.5);
    const Field charge = coefficients(density_g, constant, harmonic);
    const std::vector<Vector> &wave_g = op.basis().get_gcar_all();
    const Field wave = coefficients(wave_g, constant, harmonic);
    if (constant == Complex())
    {
        // Every rank participates, including ranks with all-zero local input.
        const int active = std::count(wave.begin(), wave.end(), harmonic);
        EXPECT_EQ(pool.sum(active), 1);
    }

    Field reference(rho.nrxx);
    for (int i = 0; i < rho.nrxx; ++i)
    {
        reference[i] = constant + harmonic * phase[i];
    }
    Field values(rho.nrxx);
    Field charge_out(rho.npw);
    Field wave_out(wave.size());
    rho.recip2real(charge.data(), values.data());
    check_field(values, reference);
    rho.real2recip(values.data(), charge_out.data());
    check_field(charge_out, charge);
    wfc.recip2real(wave.data(), values.data(), ik);
    check_field(values, reference);
    wfc.real2recip(values.data(), wave_out.data(), ik);
    check_field(wave_out, wave);
    rho.real2recip(reference.data(), charge_out.data());
    check_field(charge_out, charge);
    wfc.real2recip(reference.data(), wave_out.data(), ik);
    check_field(wave_out, wave);

    // V = 0.7 + 0.6 cos(theta) + 0.4 sin(theta). Only the two occupied
    // Fourier modes contribute to the expectation value of this convolution.
    const Complex coupling(0.3, -0.2);
    const Complex cross = std::conj(harmonic) * coupling * constant;
    const double expected = 0.7 * (std::norm(constant) + std::norm(harmonic)) + 2.0 * cross.real();
    double value = op.debug_v_wfc(wave);
    pool.sum(&value, 1);
    EXPECT_NEAR(value, expected, tolerance);
}

bool failed_in_pool(const Domain &pool)
{
    const int failed = testing::Test::HasFailure();
    return pool.max(failed) != 0;
}

void check_layout(int nz, int nk, int block_z)
{
    Domain pool;
    pool.initialize(POOL_WORLD);
    const int ranks = pool.size();
    const int rank = pool.rank();
    const char *requested = std::getenv("DFPT_TEST_RANKS");
    const int expected = requested == nullptr ? 1 : std::atoi(requested);
    EXPECT_EQ(ranks, expected);
    EXPECT_EQ(ranks, ModuleBase::world_comm_domain().size());
    SCOPED_TRACE(rank);
    if (failed_in_pool(pool))
    {
        return;
    }

    const ModuleBase::Matrix3 cell;
    ModulePW::PW_Basis_Big density("cpu", "double");
    ModulePW::PW_Basis_K_Big wfc("cpu", "double");
    density.setbxyz(1, 1, block_z);
    wfc.setbxyz(1, 1, block_z);
    ModulePW::PW_Basis &rho = density;
    rho.initmpi(ranks, rank, POOL_WORLD);
    rho.initgrids(ModuleBase::TWO_PI, cell, 10, 10, nz);
    rho.initparameters(false, charge_cutoff);
    rho.setuptransform();
    rho.collect_local_pw();
    const Vector kpoints[] = {gamma, Vector(0.25, -0.125, 0.375)};
    wfc.initmpi(ranks, rank, POOL_WORLD);
    wfc.initgrids(ModuleBase::TWO_PI, cell, rho.nx, rho.ny, rho.nz);
    wfc.initparameters(false, wave_cutoff, nk, kpoints);
    wfc.setuptransform();
    wfc.collect_local_pw();

    EXPECT_DOUBLE_EQ(rho.ggecut, charge_cutoff);
    EXPECT_DOUBLE_EQ(wfc.gk_ecut, wave_cutoff);
    EXPECT_EQ(rho.nz, nz);
    EXPECT_EQ(wfc.nx, rho.nx);
    EXPECT_EQ(wfc.ny, rho.ny);
    EXPECT_EQ(wfc.nz, rho.nz);
    EXPECT_EQ(wfc.startz_current, rho.startz_current);
    EXPECT_EQ(wfc.nplane, rho.nplane);
    EXPECT_EQ(wfc.nrxx, rho.nrxx);
    const int is_empty = rho.nplane == 0;
    const int empty_ranks = pool.sum(is_empty);
    const int blocks = nz / block_z;
    const int expected_empty = ranks > blocks ? ranks - blocks : 0;
    EXPECT_EQ(empty_ranks, expected_empty);
    const int points = rho.nplane * rho.nx * rho.ny;
    EXPECT_EQ(rho.nrxx, points);
    EXPECT_GT(rho.npw, 0);
    const int end = rho.startz_current + rho.nplane;
    EXPECT_GE(rho.startz_current, 0);
    EXPECT_LE(end, nz);
    if (failed_in_pool(pool))
    {
        return;
    }
    std::vector<int> planes(nz);
    for (int z = rho.startz_current; z < end; ++z)
    {
        ++planes[z];
    }
    pool.sum(planes.data(), nz);
    for (const int count : planes)
    {
        EXPECT_EQ(count, 1);
    }

    Vector *const density_end = rho.gcar + rho.npw;
    const std::vector<Vector> density_g(rho.gcar, density_end);
    check_sphere(pool, rho, density_g, gamma, charge_cutoff);
    const Field phase = local_phase(rho);
    std::vector<double> potential(rho.nrxx);
    for (int i = 0; i < rho.nrxx; ++i)
    {
        potential[i] = 0.7 + 0.6 * phase[i].real() + 0.4 * phase[i].imag();
    }
    UnitCell empty;
    empty.nat = 0;
    empty.ntype = 0;
    empty.tpiba2 = 1.0;
    ModuleDFPT::DFPT_HamiltShift op(empty, &rho, &wfc, potential, nullptr);
    int remote = 0;
    for (int ik = 0; ik < nk; ++ik)
    {
        SCOPED_TRACE(ik);
        op.set_context(gamma, ik);
        const ModuleDFPT::DFPT_KQ_Basis &basis = op.basis();
        EXPECT_EQ(op.dimension(), wfc.npwk[ik]);
        EXPECT_GT(op.dimension(), 0);
        if (failed_in_pool(pool))
        {
            return;
        }
        check_sphere(pool, wfc, basis.get_gcar_all(), kpoints[ik], wave_cutoff);
        for (int ig = 0; ig < op.dimension(); ++ig)
        {
            const Vector g = basis.get_gcar(ig);
            EXPECT_EQ(g, wfc.getgcar(ik, ig));
            const Vector gk = g + kpoints[ik];
            EXPECT_DOUBLE_EQ(basis.get_gk2(ig), gk.norm2());
            const int irho = basis.get_ig_rho(ig);
            if (irho >= 0 && irho < rho.npw)
            {
                EXPECT_EQ(g, rho.gcar[irho]);
            }
            else
            {
                EXPECT_EQ(irho, -1);
                const int ix = (static_cast<int>(g.x) + rho.nx) % rho.nx;
                const int iy = (static_cast<int>(g.y) + rho.ny) % rho.ny;
                const int owner = rho.fftixy2ip[ix * rho.fftny + iy];
                EXPECT_GE(owner, 0);
                EXPECT_NE(owner, rank);
                ++remote;
            }
        }
        if (failed_in_pool(pool))
        {
            return;
        }
        const Complex zero(0, 0);
        check_transforms(pool, rho, wfc, op, ik, density_g, phase, zero);
        const Complex offset(0.75, -0.5);
        check_transforms(pool, rho, wfc, op, ik, density_g, phase, offset);
    }
    const int different_owners = pool.sum(remote);
    EXPECT_EQ(different_owners > 0, ranks > 1);
}

TEST(DFPTHamiltShift, GammaOnEvenSlabs) { check_layout(12, 1, 1); }

TEST(DFPTHamiltShift, GammaWithNonzeroElectronicKOnUnevenSlabs) { check_layout(9, 2, 1); }

TEST(DFPTHamiltShift, ThreeBlocksLeaveOneRealSpaceSlabEmptyOnFourRanks) { check_layout(9, 2, 3); }
} // namespace

int main(int argc, char **argv)
{
    int ranks = 1;
    int rank = 0;
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, ranks, threads, rank);
    int group_size = 1;
    int group_rank = 0;
    int group = 0;
    int pool_size = 1;
    int pool_rank = 0;
    int pool = 0;
    Parallel_Global::init_pools(ranks, rank, 1, 1, group_size, group_rank, group, pool_size, pool_rank, pool);
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();
    return result;
}
