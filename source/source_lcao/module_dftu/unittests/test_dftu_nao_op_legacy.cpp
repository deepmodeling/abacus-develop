#include "gtest/gtest.h"
#include "source_cell/unitcell.h"
#include "source_lcao/module_dftu/dftu_nao_op_legacy.h"
#include "source_pw/module_pwdft/dftu_types.h"

#include <array>
#include <cmath>
#include <complex>
#include <vector>

/***********************************************************************
 * Unit tests for DFT+U on-site potential and Pauli transfer
 * (dftu_nao_op_legacy.cpp).
 *
 * cal_pot_onsite: nspin=1,2: pot_onsite[is] = U*(0.5*delta - occ^T)
 *                 nspin=4:   pot_onsite[0] = U*(1.0*delta - occ^T),
 *                            pot_onsite[is>0] = -U*occ^T
 * transfer_pot_onsite: Pauli matrix transformation (nspin=4)
 ***********************************************************************/

// =====================================================================
// 1. cal_pot_onsite: Hubbard potential calculation
// =====================================================================

static void cal_pot_onsite(const std::vector<double>& occ, int m_size, double u_value,
                       std::vector<double>& pot_onsite, double& eu)
{
    pot_onsite.assign(occ.size(), 0.0);
    eu = 0.0;
    int spin_fold = occ.size() / m_size / m_size;
    if (spin_fold < 4) // nspin=1,2
    {
        for (int is = 0; is < spin_fold; ++is)
        {
            int start = is * m_size * m_size;
            for (int m1 = 0; m1 < m_size; m1++)
                for (int m2 = 0; m2 < m_size; m2++)
                {
                    pot_onsite[start + m1 * m_size + m2] = u_value * (0.5 * (m1 == m2) - occ[start + m2 * m_size + m1]);
                    eu += u_value * 0.5 * occ[start + m2 * m_size + m1] * occ[start + m1 * m_size + m2];
                }
        }
    }
    else // nspin=4
    {
        for (int m1 = 0; m1 < m_size; m1++)
            for (int m2 = 0; m2 < m_size; m2++)
            {
                pot_onsite[m1 * m_size + m2] = u_value * (1.0 * (m1 == m2) - occ[m2 * m_size + m1]);
                eu += u_value * 0.25 * occ[m2 * m_size + m1] * occ[m1 * m_size + m2];
            }
        for (int is = 1; is < spin_fold; ++is)
        {
            int start = is * m_size * m_size;
            for (int m1 = 0; m1 < m_size; m1++)
                for (int m2 = 0; m2 < m_size; m2++)
                {
                    pot_onsite[start + m1 * m_size + m2] = u_value * (0.0 - occ[start + m2 * m_size + m1]);
                    eu += u_value * 0.25 * occ[start + m2 * m_size + m1] * occ[start + m1 * m_size + m2];
                }
        }
    }
}

class CalVOfUTest : public ::testing::Test { protected: void SetUp() override {} };

TEST_F(CalVOfUTest, Nspin1_SingleOrbital_HalfFilled)
{
    std::vector<double> occ = {0.5};
    std::vector<double> pot_onsite; double eu = 0.0;
    cal_pot_onsite(occ, 1, 4.0, pot_onsite, eu);
    EXPECT_DOUBLE_EQ(pot_onsite[0], 0.0);
    EXPECT_DOUBLE_EQ(eu, 0.5);
}

TEST_F(CalVOfUTest, Nspin2_DOrbital_SpinPolarized)
{
    const int m_size = 5;
    std::vector<double> occ(m_size * m_size * 2, 0.0);
    for (int m = 0; m < m_size; m++) occ[m * m_size + m] = 0.8;
    for (int m = 0; m < m_size; m++) occ[m_size*m_size + m*m_size + m] = 0.2;
    std::vector<double> pot_onsite; double eu = 0.0;
    cal_pot_onsite(occ, m_size, 5.0, pot_onsite, eu);
    for (int m = 0; m < m_size; m++) EXPECT_NEAR(pot_onsite[m*m_size+m], -1.5, 1e-14);
    for (int m = 0; m < m_size; m++) EXPECT_NEAR(pot_onsite[m_size*m_size+m*m_size+m], 1.5, 1e-14);
    EXPECT_NEAR(eu, 8.5, 1e-14);
}

TEST_F(CalVOfUTest, Nspin4_Porbital_PauliBlocks)
{
    const int m_size = 3;
    std::vector<double> occ(m_size * m_size * 4, 0.0);
    for (int m = 0; m < m_size; m++) occ[m * m_size + m] = 0.5;
    std::vector<double> pot_onsite; double eu = 0.0;
    cal_pot_onsite(occ, m_size, 4.0, pot_onsite, eu);
    for (int m = 0; m < m_size; m++) EXPECT_NEAR(pot_onsite[m*m_size+m], 2.0, 1e-14);
    for (int is = 1; is < 4; is++)
        for (int i = 0; i < m_size*m_size; i++) EXPECT_NEAR(pot_onsite[is*m_size*m_size+i], 0.0, 1e-14);
    EXPECT_NEAR(eu, 0.75, 1e-14);
}

// =====================================================================
// 2. transfer_pot_onsite: Pauli matrix transformation (nspin=4)
// =====================================================================

static void transfer_pot_onsite(const std::vector<double>& pot_onsite_tmp,
                        std::vector<std::complex<double>>& pot_onsite)
{
    const int m_size = int(sqrt(pot_onsite_tmp.size()) / 2);
    const int m_size2 = m_size * m_size;
    pot_onsite.resize(pot_onsite_tmp.size());
    for (int m1 = 0; m1 < m_size; m1++)
        for (int m2 = 0; m2 < m_size; m2++)
        {
            int idx[4] = {m1*m_size+m2, m1*m_size+m2+m_size2, m2*m_size+m1+2*m_size2, m2*m_size+m1+3*m_size2};
            pot_onsite[idx[0]] = 0.5 * (pot_onsite_tmp[idx[0]] + pot_onsite_tmp[idx[3]]);
            pot_onsite[idx[3]] = 0.5 * (pot_onsite_tmp[idx[0]] - pot_onsite_tmp[idx[3]]);
            pot_onsite[idx[1]] = 0.5 * (pot_onsite_tmp[idx[1]] + std::complex<double>(0,1) * pot_onsite_tmp[idx[2]]);
            pot_onsite[idx[2]] = 0.5 * (pot_onsite_tmp[idx[1]] - std::complex<double>(0,1) * pot_onsite_tmp[idx[2]]);
        }
}

class Transferpot_onsiteTest : public ::testing::Test { protected: void SetUp() override {} };

TEST_F(Transferpot_onsiteTest, PauliI_IdentityInput)
{
    std::vector<double> pot_onsite_tmp = {1.0, 0.0, 0.0, 1.0};
    std::vector<std::complex<double>> pot_onsite;
    transfer_pot_onsite(pot_onsite_tmp, pot_onsite);
    EXPECT_NEAR(pot_onsite[0].real(), 1.0, 1e-15); EXPECT_NEAR(pot_onsite[0].imag(), 0.0, 1e-15);
    EXPECT_NEAR(pot_onsite[3].real(), 0.0, 1e-15);
}

TEST_F(Transferpot_onsiteTest, PureSigmaZ)
{
    std::vector<double> pot_onsite_tmp = {1.0, 0.0, 0.0, -1.0};
    std::vector<std::complex<double>> pot_onsite;
    transfer_pot_onsite(pot_onsite_tmp, pot_onsite);
    EXPECT_NEAR(pot_onsite[0].real(), 0.0, 1e-15); EXPECT_NEAR(pot_onsite[3].real(), 1.0, 1e-15);
}

TEST_F(Transferpot_onsiteTest, SigmaX_Y_Combined)
{
    std::vector<double> pot_onsite_tmp_x = {0.0, 1.0, 1.0, 0.0};
    std::vector<std::complex<double>> pot_onsite;
    transfer_pot_onsite(pot_onsite_tmp_x, pot_onsite);
    EXPECT_NEAR(pot_onsite[1].real(), 0.5, 1e-15); EXPECT_NEAR(pot_onsite[1].imag(), 0.5, 1e-15);
    EXPECT_NEAR(pot_onsite[2].real(), 0.5, 1e-15); EXPECT_NEAR(pot_onsite[2].imag(), -0.5, 1e-15);

    std::vector<double> pot_onsite_tmp_y = {0.0, 1.0, -1.0, 0.0};
    transfer_pot_onsite(pot_onsite_tmp_y, pot_onsite);
    EXPECT_NEAR(pot_onsite[1].real(), 0.5, 1e-15); EXPECT_NEAR(pot_onsite[1].imag(), -0.5, 1e-15);
    EXPECT_NEAR(pot_onsite[2].real(), 0.5, 1e-15); EXPECT_NEAR(pot_onsite[2].imag(), 0.5, 1e-15);
}

namespace
{
// Two s orbitals. Only the first carries a Hubbard potential; the other is half filled.
template <typename T>
void check_first_zeta(const double q, const T s12, const T s21)
{
    Atom species;
    species.na = 2;
    species.nw = 1;
    species.nwl = 0;
    species.iw2n = {0};
    species.iw2l = {0};
    species.iw2m = {0};
    UnitCell cell;
    cell.nat = 2;
    cell.ntype = 1;
    cell.atoms = &species;
    cell.itia2iat.create(1, 2);
    cell.itia2iat(0, 0) = 0;
    cell.itia2iat(0, 1) = 1;
    cell.set_iat2itia();
    cell.set_iat2iwt(1);

    Parallel_Orbitals pv;
    Parallel_Blkcyclic& grid = pv.para_2d();
    grid.init(2, 2, 1, MPI_COMM_WORLD, false);
    pv.set_atomic_trace(cell.get_iat2iwt(), 2, 2);
    Plus_U_Base state;
    state.init_base(cell, 1, 2, {0}, false, 0., "", "", "atomic", "cpu", {2.}, 0., 0, 0,
                    DFTU_BASE::SOC_LAYOUT_SPIN_BASIS_REAL);

    typedef ModuleBase::Vector3<double> KPoint;
    const KPoint positive(q, 0., 0.);
    const KPoint negative(-q, 0., 0.);
    const std::vector<KPoint> kpoints{positive, positive, negative, negative};
    const std::vector<int> spin{1, 0, 0, 1};
    hamilt::HContainer<double> hr(&pv);
    hamilt::HS_Matrix_K<T> hs(&pv);
    typedef hamilt::OperatorLCAO<T, double> LcaoOperator;
    hamilt::DFTU_firstzeta<LcaoOperator> first_zeta(&hs, kpoints, &hr, cell, &state, spin);
    LcaoOperator& chain = first_zeta;

    const int nr = grid.nrloc();
    const int size = grid.size();
    const std::array<T, 4> sq{1., s21, s12, 1.};
    const std::array<T, 4> smq{1., s12, s21, 1.};
    struct State
    {
        const char* label;
        bool ready;
        double u;
        double nup;
        double ndown;
        std::array<double, 2> v;
    };
    const State cases[] = {
        {"not ready", false, 2., 0.25, 0.75, {0., 0.}},
        {"polarized", true, 2., 0.25, 0.75, {0.5, -0.5}},
        {"no U", true, 0., 0.25, 0.75, {0., 0.}},
        {"half filled", true, 2., 0.5, 0.5, {0., 0.}},
    };
    const std::array<int, 6> visits{2, 0, 3, 1, 0, 2};
    state.occmat().set(1, 0, 0, 0, 0, 0.5);
    state.occmat().set(1, 0, 1, 0, 0, 0.5);
    for (const State& example : cases)
    {
        state.set_u_current(0, example.u);
        if (example.ready)
        {
            state.set_occmat_ready();
        }
        else
        {
            state.set_occmat_stale();
        }
        state.occmat().set(0, 0, 0, 0, 0, example.nup);
        state.occmat().set(0, 0, 1, 0, 0, example.ndown);
        for (const int ik : visits)
        {
            SCOPED_TRACE(testing::Message() << "case=" << example.label << " k=" << ik);
            const std::array<T, 4>& overlap = ik < 2 ? sq : smq;
            for (int p = 0; p < size; ++p)
            {
                const int ij = grid.irglb(p % nr) + 2 * grid.icglb(p / nr);
                hs.get_sk()[p] = overlap[ij];
            }
            chain.init(ik);
            const double v0 = example.v[spin[ik]];
            // With V=diag(v0,0), (VS+SV)/2 has the following four known entries.
            const std::array<T, 4> expected{v0, 0.5 * v0 * overlap[1], 0.5 * v0 * overlap[2], 0.};
            for (int p = 0; p < size; ++p)
            {
                const int ij = grid.irglb(p % nr) + 2 * grid.icglb(p / nr);
                EXPECT_NEAR(std::abs(hs.get_hk()[p] - expected[ij]), 0., 1e-12) << "element=" << ij;
            }
        }
    }
}

TEST(FirstZetaChain, RealOverlap)
{
    check_first_zeta(0., 0.125, 0.125);
}
TEST(FirstZetaChain, ComplexOverlap)
{
    const std::complex<double> upper(0.125, 0.25);
    const std::complex<double> lower = std::conj(upper);
    check_first_zeta(0.25, upper, lower);
}
} // namespace
