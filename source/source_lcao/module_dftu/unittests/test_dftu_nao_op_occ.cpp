#include "dftu_nao_op_test_fixture.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_lcao/module_dftu/dftu_nao_op.h"

#include <algorithm>
#include <complex>
#include <iostream>
#include <vector>

namespace
{
double raw(
    const int round,
    const int atom,
    const int spin,
    const int component)
{
    return (round == 0 ? 0.08 : 0.04) + 0.01 * atom + 0.02 * spin + 0.005 * component;
}

double seed(const int atom, const int spin, const int component)
{
    return 0.12 + 0.01 * atom + 0.02 * spin + 0.005 * component;
}

} // namespace

template <typename TR>
void DFTUTest::check_onsite_linear_mixing(const int nspin)
{
    using Complex = std::complex<double>;
    const int npol = nspin == 4 ? 2 : 1;
    const int spins = nspin == 2 ? 2 : 1;
    const int components = npol * npol;
    const double beta = 0.25;
    ucell.atoms[0].nwl = 2;
    // Isolate atoms so each occupation and Hamiltonian block is distinguishable.
    for (int atom = 0; atom < test_size; ++atom)
    {
        ucell.atoms[0].tau[atom].x = 10.0 * atom;
    }
    delete HR;
    HR = nullptr;
    delete paraV;
    ucell.set_iat2iwt(npol);
    init_parav();
    hamilt::HContainer<TR> hr(ucell, paraV);
    hamilt::HS_Matrix_K<Complex> hsk(paraV, true);
    const ModuleBase::Vector3<double> origin(0.0, 0.0, 0.0);
    std::vector<ModuleBase::Vector3<double>> kvec(spins, origin);
    module_dm::DensityMatrix<Complex, double> dm(paraV, spins, kvec, 1, nspin);
    dm.init_dmr(hr);
    Grid_Driver grid(0, 0);
    const std::vector<double> cutoffs(1, 1.0);
    for (const int mode : {0, 1, 2}) // unseeded, file-seeded, fixed occupation
    {
        SCOPED_TRACE(mode);
        dftu.init_occ_mat = mode;
        const std::vector<int> channels = {2};
        dftu.occmat().init(ucell, channels, nspin, npol);
        std::vector<unsigned char> &initialized = dftu.onsite_occ_initialized();
        const int blocks = test_size * spins;
        const unsigned char seeded = mode != 0;
        initialized.assign(blocks, seeded);
        for (int atom = 0; atom < test_size; ++atom)
        {
            for (int spin = 0; spin < spins; ++spin)
            {
                std::vector<double> values(25 * components);
                for (int entry = 0; entry < values.size(); ++entry)
                {
                    values[entry] = seed(atom, spin, entry / 25);
                }
                dftu.occmat().set_flat(atom, 2, spin, values);
            }
        }
        if (mode == 0)
        {
            dftu.set_occmat_stale();
        }
        else
        {
            dftu.set_occmat_ready();
        }
        for (int round = 0; round < 2; ++round)
        {
            SCOPED_TRACE(round);
            // Rebuild operators while keeping the same DFT+U occupation and flags.
            hamilt::DFTU_onsite<hamilt::OperatorLCAO<Complex, TR>> op(
                &hsk, kvec, &hr, ucell, &grid, &intor_, cutoffs, &dftu, nspin, onsite_radius_test, &dm);
            op.set_occupation_linear_mixing(beta, initialized);
            dm.cal_dmr(-1);
            for (int spin = 0; spin < spins; ++spin)
            {
                for (int atom = 0; atom < test_size; ++atom)
                {
                    const int spin_index = spin + 1;
                    hamilt::BaseMatrix<double> *block = dm.get_dmr_ptr(spin_index)->find_matrix(atom, atom, 0, 0, 0);
                    if (block == nullptr)
                    {
                        continue;
                    }
                    const std::vector<int> rows = paraV->get_indexes_row(atom);
                    const std::vector<int> cols = paraV->get_indexes_col(atom);
                    const double degeneracy = nspin == 1 ? 2.0 : 1.0;
                    for (int i = 0; i < rows.size(); ++i)
                    {
                        for (int j = 0; j < cols.size(); ++j)
                        {
                            // DMR already stores Pauli components for SOC.
                            const int component = (rows[i] % npol) * npol + cols[j] % npol;
                            block->get_pointer()[i * cols.size() + j] =
                                degeneracy * raw(round, atom, spin, component) / 25.0;
                        }
                    }
                }
            }
            for (int spin = 0; spin < spins; ++spin)
            {
                hr.set_zero();
                op.contributeHR();
                for (int atom = 0; atom < test_size; ++atom)
                {
                    std::vector<double> expected(components);
                    for (int component = 0; component < components; ++component)
                    {
                        const double previous = mode == 0 ? raw(0, atom, spin, component) : seed(atom, spin, component);
                        expected[component] = raw(round, atom, spin, component);
                        if (mode == 2 || (mode == 1 && round == 0))
                        {
                            expected[component] = seed(atom, spin, component);
                        }
                        else if (round == 1)
                        {
                            expected[component] = beta * expected[component] + (1.0 - beta) * previous;
                        }
                        for (int entry = 0; entry < 25; ++entry)
                        {
                            EXPECT_NEAR(occ_mat_c(atom, spin, component * 25 + entry), expected[component], 1e-11);
                        }
                    }
                    EXPECT_EQ(initialized[atom * spins + spin], 1);
                    const hamilt::BaseMatrix<TR> *block = hr.find_matrix(atom, atom, 0, 0, 0);
                    if (block == nullptr)
                    {
                        continue;
                    } // no local rows/columns on this rank
                    const std::vector<int> rows = paraV->get_indexes_row(atom);
                    const std::vector<int> cols = paraV->get_indexes_col(atom);
                    ASSERT_FALSE(rows.empty());
                    ASSERT_FALSE(cols.empty());
                    for (int i = 0; i < rows.size(); ++i)
                    {
                        for (int j = 0; j < cols.size(); ++j)
                        {
                            Complex potential = 2.5 - 25.0 * expected[0];
                            if (npol == 2)
                            {
                                const int is = rows[i] % 2;
                                const int js = cols[j] % 2;
                                if (is == js)
                                {
                                    potential = 2.5 - 12.5 * (expected[0] + (is == 0 ? expected[3] : -expected[3]));
                                }
                                else
                                {
                                    potential = -12.5 * Complex(expected[1], is == 0 ? -expected[2] : expected[2]);
                                }
                            }
                            // All mock overlaps are one: sum the Hubbard potential over m,m'.
                            EXPECT_NEAR(
                                std::abs(block->get_pointer()[i * cols.size() + j] - U_test * potential), 0.0, 1e-10);
                        }
                    }
                }
            }
            EXPECT_EQ(dftu.is_occmat_ready(), mode == 2);
        }
    }
    dftu.init_occ_mat = 0;
    dftu.set_occmat_stale();
}

TEST_F(DFTUTest, LinearOccupationFeedsHamiltonianAcrossReconstruction)
{
    check_onsite_linear_mixing<double>(1);
    check_onsite_linear_mixing<double>(2);
    check_onsite_linear_mixing<std::complex<double>>(4);
}

TEST_F(DFTUTest, FullStarMixedDensityFeedsOccupationAndHamiltonian)
{
    // The k-space density stays zero; give the real-space potential an independently
    // restored density, then mix its existing buffers as the SCF driver does.
    const std::vector<ModuleBase::Vector3<double>> kvec(1);
    hamilt::HS_Matrix_K<double> hsk(paraV, true);
    module_dm::DensityMatrix<double, double> dm(paraV, 1);
    module_dm::DensityMatrix<double, double> restored(paraV, 1);
    dm.init_dmr(*HR);
    restored.init_dmr(*HR);
    dm.cal_dmr(-1);
    restored.cal_dmr(-1);
    const double terms = test_nw * test_nw * test_size * test_size;
    hamilt::HContainer<double>* const raw = restored.get_dmr_ptr(1);
    std::fill_n(raw->get_wrapper(), raw->get_nnr(), 1.0 / terms);
    double* const wrapper = dm.get_dmr_ptr(1)->get_wrapper();
    dm.use_full_star_dmr(restored);
    EXPECT_TRUE(dm.is_full_star_dmr());
    EXPECT_EQ(wrapper, dm.get_dmr_ptr(1)->get_wrapper());
    for (int i = 0; i < raw->get_nnr(); ++i)
    {
        wrapper[i] *= 0.4;
    }

    Grid_Driver grid(0, 0);
    const std::vector<double> cutoffs = {1.0};
    hamilt::DFTU_onsite<hamilt::OperatorLCAO<double, double>> op(
        &hsk, kvec, HR, ucell, &grid, &intor_, cutoffs, &dftu, 1, onsite_radius_test, &dm);
    dftu.set_occmat_stale();
    HR->set_zero();
    op.contributeHR();

    // One spin-degenerate d shell: every occupation is 0.4/2.
    for (int atom = 0; atom < test_size; ++atom)
    {
        for (int m = 0; m < 25; ++m)
        {
            EXPECT_NEAR(occ_mat_c(atom, 0, m), 0.2, 1e-11);
        }
    }
    for (int i = 0; i < HR->get_nnr(); ++i)
    {
        EXPECT_NEAR(HR->get_wrapper()[i], U_test * test_size * (2.5 - 25 * 0.2), 1e-10);
    }
    dm.cal_dmr(-1);
    EXPECT_FALSE(dm.is_full_star_dmr());
}

TEST_F(DFTUTest, LinearOccupationRejectsWrongStoredBlockSize)
{
    // Death-test children cannot participate in a multi-rank collective.
    if (dsize != 1)
    {
        GTEST_SKIP() << "Occupation size error is tested with one MPI rank";
    }
    const ModuleBase::Vector3<double> origin(0.0, 0.0, 0.0);
    std::vector<ModuleBase::Vector3<double>> kvec(1, origin);
    hamilt::HS_Matrix_K<double> hsk(paraV, true);
    module_dm::DensityMatrix<double, double> dm(paraV, 1);
    dm.init_dmr(*HR);
    dm.cal_dmr(-1);
    ASSERT_TRUE(dm.is_dmr_ready());
    const std::vector<double> cutoffs(1, 1.0);
    Grid_Driver grid(0, 0);
    // The projected d shell has 25 elements; corrupt only the stored block.
    dftu.occmat().data()[0][2][0].create(4, 4);
    const std::vector<double> malformed_block(16, 0.12);
    dftu.occmat().set_flat(0, 2, 0, malformed_block);
    dftu.set_occmat_stale();
    std::vector<unsigned char> &initialized = dftu.onsite_occ_initialized();
    initialized.assign(test_size, 0);
    hamilt::DFTU_onsite<hamilt::OperatorLCAO<double, double>> op(
        &hsk, kvec, HR, ucell, &grid, &intor_, cutoffs, &dftu, 1, onsite_radius_test, &dm);
    op.set_occupation_linear_mixing(0.25, initialized);
    EXPECT_EXIT(
        {
            // WARNING_QUIT writes stdout; death-test diagnostics match stderr.
            std::cout.clear();
            std::cout.rdbuf(std::cerr.rdbuf());
            op.contributeHR();
        },
        ::testing::ExitedWithCode(1), "LCAO occupation mixing block size changed");
}
