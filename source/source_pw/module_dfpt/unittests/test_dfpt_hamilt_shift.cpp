#include "source_base/constants.h"
#include "source_base/parallel_cell.h"
#include "source_base/parallel_global.h"
#include "source_basis/module_pw/pw_basis_big.h"
#include "source_basis/module_pw/pw_basis_k_big.h"
#include "source_cell/unitcell.h"
#include "source_pw/module_dfpt/dfpt_hamilt_shift.h"
#include "source_pw/module_dfpt/dfpt_stern.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <string>
#include <vector>

namespace
{

const double wave_cutoff = 4.125; // Ry, with a cubic cell of side 2 pi bohr
const double charge_cutoff = 4 * wave_cutoff;
const double tolerance = 2.0e-12;
const int single_rank = 1;
const int one_owner = 1;
const int one_k = 1;
const int two_k = 2;
const int one_plane = 1;
const int even_nz = 12;
const int uneven_nz = 9;
const double v_mean = 0.7; // Potential components in Ry
const double v_cos = 0.6;
const double v_sin = 0.4;
const ModuleBase::Vector3<double> gamma;
const ModuleBase::Vector3<double> g_mode(-1, 1, -1);

int signed_index(int i, int n) { return i > n / 2 ? i - n : i; }

// Count every signed Miller index on the full FFT grid, including the
// complement of the cutoff sphere. With lat0 = 2 pi, G is integral.
void check_sphere(
    const ModuleBase::CommunicationDomain &pool,
    const ModulePW::PW_Basis &grid,
    const std::vector<ModuleBase::Vector3<double>> &vectors,
    const ModuleBase::Vector3<double> &k,
    double cutoff)
{
    std::vector<int> owners(grid.nxyz);
    for (const ModuleBase::Vector3<double> &g : vectors)
    {
        const int x = (static_cast<int>(g.x) + grid.nx) % grid.nx;
        const int y = (static_cast<int>(g.y) + grid.ny) % grid.ny;
        const int z = (static_cast<int>(g.z) + grid.nz) % grid.nz;
        const int index = (x * grid.ny + y) * grid.nz + z;
        const bool valid = index >= 0 && index < grid.nxyz;
        if (valid)
        {
            ++owners[index];
        }
        const int gx = signed_index(x, grid.nx);
        const int gy = signed_index(y, grid.ny);
        const int gz = signed_index(z, grid.nz);
        EXPECT_EQ(g.x, gx);
        EXPECT_EQ(g.y, gy);
        EXPECT_EQ(g.z, gz);
    }
    int *counts = owners.data();
    pool.sum(counts, grid.nxyz);
    for (int i = 0; i < grid.nxyz; ++i)
    {
        const int xy = i / grid.nz;
        const int ix = xy / grid.ny;
        const int iy = xy % grid.ny;
        const int iz = i % grid.nz;
        const int gx = signed_index(ix, grid.nx);
        const int gy = signed_index(iy, grid.ny);
        const int gz = signed_index(iz, grid.nz);
        const ModuleBase::Vector3<double> g(gx, gy, gz);
        const ModuleBase::Vector3<double> gk = g + k;
        const int expected = gk.norm2() <= cutoff ? 1 : 0;
        EXPECT_EQ(owners[i], expected) << "cell " << i;
    }
}

void check_field(const std::vector<std::complex<double>> &actual, const std::vector<std::complex<double>> &expected)
{
    const size_t n = expected.size();
    for (size_t i = 0; i < n; ++i)
    {
        const std::complex<double> delta = actual[i] - expected[i];
        const double error = std::abs(delta);
        EXPECT_LE(error, tolerance) << "local index " << i;
    }
}

// The two Fourier coefficients are also the exact normalized forward
// transform. No electronic Bloch phase enters the periodic part.
std::vector<std::complex<double>> coefficients(
    const std::vector<ModuleBase::Vector3<double>> &vectors, std::complex<double> constant,
    std::complex<double> harmonic)
{
    const size_t n = vectors.size();
    std::vector<std::complex<double>> field_g(n);
    for (size_t i = 0; i < n; ++i)
    {
        if (vectors[i] == gamma)
        {
            field_g[i] = constant;
        }
        if (vectors[i] == g_mode)
        {
            field_g[i] = harmonic;
        }
    }
    return field_g;
}

std::vector<std::complex<double>> local_phase(const ModulePW::PW_Basis &grid)
{
    const double unit_modulus = 1.0;
    std::vector<std::complex<double>> phase(grid.nrxx);
    for (int i = 0; i < grid.nrxx; ++i)
    {
        const int xy = i / grid.nplane;
        const double x = static_cast<double>(xy / grid.ny) / grid.nx;
        const double y = static_cast<double>(xy % grid.ny) / grid.ny;
        const double z = static_cast<double>(grid.startz_current + i % grid.nplane) / grid.nz;
        const ModuleBase::Vector3<double> r(x, y, z);
        const double angle = ModuleBase::TWO_PI * (g_mode * r);
        phase[i] = std::polar(unit_modulus, angle);
    }
    return phase;
}

void check_pw_fft(
    const ModuleBase::CommunicationDomain &pool,
    ModulePW::PW_Basis &rho,
    ModulePW::PW_Basis_K &wfc,
    const ModuleDFPT::DFPT_HamiltShift &op,
    int ik,
    const std::vector<ModuleBase::Vector3<double>> &density_g,
    const std::vector<ModuleBase::Vector3<double>> &wave_g,
    const std::vector<std::complex<double>> &phase,
    std::complex<double> constant)
{
    const std::complex<double> harmonic(0.25, 0.5);
    const std::vector<std::complex<double>> charge = coefficients(density_g, constant, harmonic);
    const std::vector<std::complex<double>> wave = coefficients(wave_g, constant, harmonic);
    const std::vector<std::complex<double>>::const_iterator first = wave.begin();
    const std::vector<std::complex<double>>::const_iterator last = wave.end();
    const int local_modes = static_cast<int>(std::count(first, last, harmonic));
    const int mode_owners = pool.sum(local_modes);
    EXPECT_EQ(mode_owners, one_owner);

    std::vector<std::complex<double>> reference(rho.nrxx);
    for (int i = 0; i < rho.nrxx; ++i)
    {
        reference[i] = constant + harmonic * phase[i];
    }
    std::vector<std::complex<double>> field_r(rho.nrxx);
    std::vector<std::complex<double>> charge_out(rho.npw);
    const size_t npw = wave.size();
    std::vector<std::complex<double>> wave_out(npw);
    const std::complex<double> *rho_g = charge.data();
    const std::complex<double> *psi_g = wave.data();
    std::complex<double> *real_grid = field_r.data();
    std::complex<double> *exact_grid = reference.data();
    std::complex<double> *rho_back = charge_out.data();
    std::complex<double> *psi_back = wave_out.data();
    rho.recip2real(rho_g, real_grid);
    check_field(field_r, reference);
    rho.real2recip(real_grid, rho_back);
    check_field(charge_out, charge);
    wfc.recip2real(psi_g, real_grid, ik);
    check_field(field_r, reference);
    wfc.real2recip(real_grid, psi_back, ik);
    check_field(wave_out, wave);
    rho.real2recip(exact_grid, rho_back);
    check_field(charge_out, charge);
    wfc.real2recip(exact_grid, psi_back, ik);
    check_field(wave_out, wave);

    // Independent normalized Fourier coefficient (v_cos - i v_sin) / 2 in Ry.
    const std::complex<double> coupling(0.3, -0.2);
    const std::complex<double> cross = std::conj(harmonic) * coupling * constant;
    const double expected = v_mean * (std::norm(constant) + std::norm(harmonic)) + 2.0 * cross.real();
    double v_expect = op.debug_v_wfc(wave);
    const int scalar_count = 1;
    pool.sum(&v_expect, scalar_count);
    EXPECT_NEAR(v_expect, expected, tolerance);
}

bool failed_in_pool(const ModuleBase::CommunicationDomain &pool)
{
    const int failed = testing::Test::HasFailure();
    return pool.max(failed) != 0;
}

// In this Gamma sphere, the five |G|^2 shells contain 1, 6, 12, 8 and 6 modes.
// With zero potential and a -1 Ry shift the eigenvalues are 1, 2, 3, 4 and 5 Ry.
void check_cg_step(const UnitCell &cell, ModulePW::PW_Basis &rho, ModulePW::PW_Basis_K &wfc)
{
    using ModuleDFPT::DFPT_Stern;
    const std::vector<double> zero_v(rho.nrxx);
    ModuleDFPT::DFPT_HamiltShift op(cell, &rho, &wfc, zero_v, nullptr);
    const int ik = 0;
    const double shift_ry = -1.0;
    op.set_context(gamma, ik);
    op.set_shift(shift_ry);
    const int one_step = 1;
    const std::complex<double> drive(1.0, -0.5);
    const std::vector<std::complex<double>> rhs(op.dimension(), drive);
    const std::vector<std::vector<std::complex<double>>> no_occ;
    const DFPT_Stern solver(wfc);
    std::vector<std::complex<double>> dpsi;
    const DFPT_Stern::Result cg = solver.solve_report(op, no_occ, rhs, one_step, tolerance, dpsi);

    // The first step length is the inverse of the mean eigenvalue over all G.
    const double modes = 33.0;
    const double sum_e = 111.0;
    const double sum_e2 = 411.0;
    const double alpha = modes / sum_e;
    const double rel_r2 = alpha * alpha * sum_e2 / modes - 1.0;
    const double rel_residual = std::sqrt(rel_r2);
    const std::complex<double> step = alpha * drive;
    const std::vector<std::complex<double>> expected(rhs.size(), step);
    EXPECT_EQ(cg.status, DFPT_Stern::Status::IterationLimit);
    EXPECT_EQ(cg.iterations, one_step);
    EXPECT_TRUE(cg.residual_available);
    EXPECT_NEAR(cg.residual, rel_residual, tolerance);
    ASSERT_EQ(dpsi.size(), expected.size());
    check_field(dpsi, expected);
}

void check_pw_slabs(int nz, int nk, int block_z)
{
    ModuleBase::CommunicationDomain pool;
    pool.initialize(POOL_WORLD);
    const int ranks = pool.size();
    const int rank = pool.rank();
    SCOPED_TRACE(rank);
    const ModuleBase::CommunicationDomain world = ModuleBase::world_comm_domain();
    const int world_size = world.size();
    EXPECT_EQ(ranks, world_size);
    const char *requested = std::getenv("DFPT_TEST_RANKS");
    if (requested != nullptr)
    {
        const std::string actual = std::to_string(ranks);
        EXPECT_EQ(actual, requested) << "DFPT_TEST_RANKS must match the MPI pool size";
    }
    if (failed_in_pool(pool))
    {
        return;
    }

    const int grid_xy = 10;
    const int block_xy = 1;
    const bool gamma_only = false;
    const ModuleBase::Matrix3 cell;
    ModulePW::PW_Basis_Big density("cpu", "double");
    ModulePW::PW_Basis_K_Big wfc("cpu", "double");
    density.setbxyz(block_xy, block_xy, block_z);
    wfc.setbxyz(block_xy, block_xy, block_z);
    ModulePW::PW_Basis &rho = density;
    rho.initmpi(ranks, rank, POOL_WORLD);
    rho.initgrids(ModuleBase::TWO_PI, cell, grid_xy, grid_xy, nz);
    rho.initparameters(gamma_only, charge_cutoff);
    rho.setuptransform();
    rho.collect_local_pw();
    const ModuleBase::Vector3<double> shifted_k(0.25, -0.125, 0.375);
    const ModuleBase::Vector3<double> kpoints[] = {gamma, shifted_k};
    wfc.initmpi(ranks, rank, POOL_WORLD);
    wfc.initgrids(ModuleBase::TWO_PI, cell, rho.nx, rho.ny, rho.nz);
    wfc.initparameters(gamma_only, wave_cutoff, nk, kpoints);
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
    int *plane_counts = planes.data();
    pool.sum(plane_counts, nz);
    for (const int count : planes)
    {
        EXPECT_EQ(count, one_owner);
    }

    ModuleBase::Vector3<double> *const density_end = rho.gcar + rho.npw;
    const std::vector<ModuleBase::Vector3<double>> density_g(rho.gcar, density_end);
    check_sphere(pool, rho, density_g, gamma, charge_cutoff);
    const std::vector<std::complex<double>> phase = local_phase(rho);
    std::vector<double> potential(rho.nrxx);
    for (int i = 0; i < rho.nrxx; ++i)
    {
        potential[i] = v_mean + v_cos * phase[i].real() + v_sin * phase[i].imag();
    }
    UnitCell empty;
    empty.tpiba2 = 1.0;
    check_cg_step(empty, rho, wfc);
    ModuleDFPT::DFPT_HamiltShift op(empty, &rho, &wfc, potential, nullptr);
    for (int ik = 0; ik < nk; ++ik)
    {
        SCOPED_TRACE(ik);
        op.set_context(gamma, ik);
        const ModuleDFPT::DFPT_KQ_Basis &basis = op.basis();
        const int npw = op.dimension();
        EXPECT_EQ(npw, wfc.npwk[ik]);
        EXPECT_GT(npw, 0);
        if (failed_in_pool(pool))
        {
            return;
        }
        const std::vector<ModuleBase::Vector3<double>> &wave_g = basis.get_gcar_all();
        check_sphere(pool, wfc, wave_g, kpoints[ik], wave_cutoff);
        int remote_g = 0;
        for (int ig = 0; ig < npw; ++ig)
        {
            const ModuleBase::Vector3<double> g = basis.get_gcar(ig);
            const ModuleBase::Vector3<double> wave_vec = wfc.getgcar(ik, ig);
            EXPECT_EQ(g, wave_vec);
            const ModuleBase::Vector3<double> gk = g + kpoints[ik];
            const double kinetic = basis.get_gk2(ig);
            const double expected = gk.norm2();
            EXPECT_DOUBLE_EQ(kinetic, expected);
            const int ix = (static_cast<int>(g.x) + rho.nx) % rho.nx;
            const int iy = (static_cast<int>(g.y) + rho.ny) % rho.ny;
            const int rho_owner = rho.fftixy2ip[ix * rho.fftny + iy];
            EXPECT_GE(rho_owner, 0);
            EXPECT_LT(rho_owner, ranks);
            const int irho = basis.get_ig_rho(ig);
            if (rho_owner != rank)
            {
                EXPECT_EQ(irho, -1);
                ++remote_g;
            }
            else
            {
                const bool local_g = irho >= 0 && irho < rho.npw;
                EXPECT_TRUE(local_g);
                if (local_g)
                {
                    EXPECT_EQ(g, rho.gcar[irho]);
                }
            }
        }
        // Each k point must exercise the change of G ownership on these distributed grids.
        const int n_remote_g = pool.sum(remote_g);
        if (ranks == single_rank)
        {
            EXPECT_EQ(n_remote_g, 0);
        }
        else
        {
            EXPECT_GT(n_remote_g, 0);
        }
        if (failed_in_pool(pool))
        {
            return;
        }
        const std::complex<double> zero;
        check_pw_fft(pool, rho, wfc, op, ik, density_g, wave_g, phase, zero);
        const std::complex<double> offset(0.75, -0.5);
        check_pw_fft(pool, rho, wfc, op, ik, density_g, wave_g, phase, offset);
    }
}

TEST(DFPTHamiltShift, GammaOnEvenSlabs) { check_pw_slabs(even_nz, one_k, one_plane); }

TEST(DFPTHamiltShift, GammaWithNonzeroElectronicKOnUnevenSlabs) { check_pw_slabs(uneven_nz, two_k, one_plane); }

TEST(DFPTHamiltShift, ThreeBlocksLeaveOneRealSpaceSlabEmptyOnFourRanks)
{
    const int block_z = 3;
    check_pw_slabs(uneven_nz, two_k, block_z);
}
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
    const int bndpar = 1;
    const int kpar = 1;
    Parallel_Global::init_pools(ranks, rank, bndpar, kpar, group_size, group_rank, group, pool_size, pool_rank, pool);
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    testing::InitGoogleTest(&argc, argv);
    const int test_status = RUN_ALL_TESTS();
    Parallel_Global::finalize_mpi();
    return test_status;
}
