#include "../overlap.h"
#include "../test/test_operator_basis.h"

#include "gtest/gtest.h"

#include <algorithm>
#include <memory>
#include <vector>

namespace
{
const int overlap_test_nat = 10;
const int overlap_test_nw = 10;
} // namespace

class OverlapTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
#ifdef __MPI
        MPI_Comm_size(MPI_COMM_WORLD, &dsize);
        MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
#endif
        ucell.ntype = 1;
        ucell.nat = overlap_test_nat;
        ucell.atoms = new Atom[ucell.ntype];
        ucell.iat2it.resize(ucell.nat);
        ucell.iat2ia.resize(ucell.nat);
        ucell.itia2iat.create(ucell.ntype, ucell.nat);
        Atom &atom0 = ucell.atoms[0];
        atom0.tau.resize(ucell.nat);
        atom0.na = ucell.nat;
        atom0.nw = overlap_test_nw;
        atom0.iw2l.resize(overlap_test_nw);
        atom0.iw2m.resize(overlap_test_nw);
        atom0.iw2n.resize(overlap_test_nw);
        for (int iat = 0; iat < ucell.nat; ++iat)
        {
            ucell.iat2it[iat] = 0;
            ucell.iat2ia[iat] = iat;
            atom0.tau[iat] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
            ucell.itia2iat(0, iat) = iat;
        }
        for (int iw = 0; iw < overlap_test_nw; ++iw)
        {
            atom0.iw2l[iw] = 0;
            atom0.iw2m[iw] = 0;
            atom0.iw2n[iw] = 0;
        }
        orb_cutoff.assign(1, 1.0);
        reset_layout(1);
    }

    void TearDown() override
    {
        delete SR;
        SR = nullptr;
        delete paraV;
        paraV = nullptr;
        delete[] ucell.atoms;
        ucell.atoms = nullptr;
    }

    void reset_layout(const int npol)
    {
        delete SR;
        SR = nullptr;
        delete paraV;
        paraV = nullptr;
        ucell.set_iat2iwt(npol);
#ifdef __MPI
        const int global_size = overlap_test_nat * overlap_test_nw * npol;
        const int nb = 10;
        paraV = new Parallel_Orbitals();
        paraV->para_2d().init(global_size, global_size, nb, MPI_COMM_WORLD, false);
        paraV->set_atomic_trace(ucell.get_iat2iwt(), ucell.nat, global_size);
#endif
        if (npol == 1)
        {
            SR = new hamilt::HContainer<double>(paraV);
        }
        else
        {
            SR = operator_test::make_spatial_overlap(ucell, *paraV, spatial_paraV, spatial_iat2iwt);
        }
    }

    void fill_dmR(hamilt::HContainer<double> &dmR) const
    {
        for (int iap = 0; iap < SR->size_atom_pairs(); ++iap)
        {
            const hamilt::AtomPair<double> &sr_pair = SR->get_atom_pair(iap);
            for (int iR = 0; iR < sr_pair.get_R_size(); ++iR)
            {
                const ModuleBase::Vector3<int> r_index = sr_pair.get_R_index(iR);
                dmR.insert_pair(sr_pair.get_atom_i(), sr_pair.get_atom_j(), r_index);
            }
        }
        dmR.allocate(nullptr, true);
        for (int iap = 0; iap < dmR.size_atom_pairs(); ++iap)
        {
            hamilt::AtomPair<double> &pair = dmR.get_atom_pair(iap);
            double *values = pair.get_pointer(0);
            const int count = pair.get_row_size() * pair.get_col_size();
            for (int i = 0; i < count; ++i)
            {
                values[i] = 0.1;
            }
        }
    }

    void check_stress_symmetry(const ModuleBase::matrix &stress) const
    {
        for (int i = 0; i < 3; ++i)
        {
            for (int j = 0; j < 3; ++j)
            {
                EXPECT_NEAR(stress(i, j), stress(j, i), 1e-8);
            }
        }
    }

    void run_npol1_force_stress(const bool cal_force, const bool cal_stress, const bool check_symmetry)
    {
        ucell.lat0 = 1.0;
        ucell.omega = 1000.0;
        ucell.latvec.e11 = 10.0;
        ucell.latvec.e22 = 10.0;
        ucell.latvec.e33 = 10.0;
        const std::vector<ModuleBase::Vector3<double>> kvec(1, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
        hamilt::HS_Matrix_K<double> hsk(paraV);
        hsk.set_zero_sk();
        Grid_Driver gd(0, 0);
        const BasisFlattenedIndexing basis = operator_test::make_s_orbital_basis(ucell);
        hamilt::Overlap<hamilt::OperatorLCAO<double, double>> op(
            &hsk, kvec, nullptr, SR, basis, paraV->para_2d(), &ucell, orb_cutoff, &gd, &intor_);
        op.contributeHR();
        hamilt::HContainer<double> dmR(paraV);
        fill_dmR(dmR);
        ModuleBase::matrix force(ucell.nat, 3);
        ModuleBase::matrix stress(3, 3);
        op.cal_force_stress(cal_force, cal_stress, &dmR, force, stress);
        if (check_symmetry)
        {
            check_stress_symmetry(stress);
        }
    }

    void run_npol2_force_stress(const bool cal_force, const bool cal_stress, const bool check_symmetry)
    {
        reset_layout(2);
        ucell.lat0 = 1.0;
        ucell.omega = 1000.0;
        ucell.latvec.e11 = 10.0;
        ucell.latvec.e22 = 10.0;
        ucell.latvec.e33 = 10.0;
        const std::vector<ModuleBase::Vector3<double>> kvec(1, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
        hamilt::HS_Matrix_K<std::complex<double>> hsk(paraV);
        hsk.set_zero_sk();
        Grid_Driver gd(0, 0);
        const BasisFlattenedIndexing basis = operator_test::make_s_orbital_basis(ucell);
        hamilt::Overlap<hamilt::OperatorLCAO<std::complex<double>, std::complex<double>>> op(
            &hsk, kvec, nullptr, SR, basis, paraV->para_2d(), &ucell, orb_cutoff, &gd, &intor_);
        op.contributeHR();
        hamilt::HContainer<double> dmR(paraV);
        fill_dmR(dmR);
        ModuleBase::matrix force(ucell.nat, 3);
        ModuleBase::matrix stress(3, 3);
        op.cal_force_stress(cal_force, cal_stress, &dmR, force, stress);
        if (check_symmetry)
        {
            check_stress_symmetry(stress);
        }
    }

    UnitCell ucell;
    hamilt::HContainer<double> *SR = nullptr;
    Parallel_Orbitals *paraV = nullptr;
    Parallel_Orbitals spatial_paraV;
    std::vector<int> spatial_iat2iwt;
    std::vector<double> orb_cutoff;
    TwoCenterIntegrator intor_;
    int dsize = 0;
    int my_rank = 0;
};

TEST_F(OverlapTest, constructHRcd2cd)
{
    const std::vector<ModuleBase::Vector3<double>> kvec(1, ModuleBase::Vector3<double>(0.1, 0.2, 0.3));
    hamilt::HS_Matrix_K<std::complex<double>> hsk(paraV);
    hsk.set_zero_sk();
    Grid_Driver gd(0, 0);
    const BasisFlattenedIndexing basis = operator_test::make_s_orbital_basis(ucell);
    hamilt::Overlap<hamilt::OperatorLCAO<std::complex<double>, std::complex<double>>> op(
        &hsk, kvec, nullptr, SR, basis, paraV->para_2d(), &ucell, orb_cutoff, &gd, &intor_);
    op.contributeHR();
    op.contributeHk(0);
    std::complex<double> *sk = hsk.get_sk();
    bool has_nonzero = false;
    for (int i = 0; i < hsk.get_size(); ++i)
    {
        if (std::abs(sk[i]) > 1e-10)
        {
            has_nonzero = true;
            break;
        }
    }
    if (hsk.get_size() > 0)
    {
        EXPECT_TRUE(has_nonzero);
    }
}

TEST_F(OverlapTest, constructSpinorOverlap)
{
    reset_layout(2);
    std::vector<ModuleBase::Vector3<double>> kvec(2, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
    kvec[1] = ModuleBase::Vector3<double>(0.1, 0.2, 0.3);
    hamilt::HS_Matrix_K<std::complex<double>> hsk(paraV);
    hsk.set_zero_sk();
    Grid_Driver gd(0, 0);
    const BasisFlattenedIndexing basis = operator_test::make_s_orbital_basis(ucell);
    hamilt::Overlap<hamilt::OperatorLCAO<std::complex<double>, std::complex<double>>> op(
        &hsk, kvec, nullptr, SR, basis, paraV->para_2d(), &ucell, orb_cutoff, &gd, &intor_);
    op.contributeHR();
    for (int iap = 0; iap < SR->size_atom_pairs(); ++iap)
    {
        hamilt::AtomPair<double> &pair = SR->get_atom_pair(iap);
        const double *values = pair.get_pointer(0);
        const int count = pair.get_row_size() * pair.get_col_size();
        for (int i = 0; i < count; ++i)
        {
            EXPECT_EQ(values[i], 1.0);
        }
    }

    std::complex<double> *sk = hsk.get_sk();
    for (int ik = 0; ik < 2; ++ik)
    {
        hsk.set_zero_sk();
        op.contributeHk(ik);
        int i = 0;
        for (int irow = 0; irow < paraV->para_2d().nrloc(); ++irow)
        {
            for (int icol = 0; icol < paraV->para_2d().ncloc(); ++icol)
            {
                if (irow % 2 == icol % 2)
                {
                    const double expected_real = ik == 0 ? 1.0 : -0.80901699437494723;
                    const double expected_imag = ik == 0 ? 0.0 : -0.58778525229247336;
                    EXPECT_NEAR(sk[i].real(), expected_real, 1e-10);
                    EXPECT_NEAR(sk[i].imag(), expected_imag, 1e-10);
                }
                else
                {
                    EXPECT_NEAR(sk[i].real(), 0.0, 1e-10);
                    EXPECT_NEAR(sk[i].imag(), 0.0, 1e-10);
                }
                ++i;
            }
        }
    }
}

TEST_F(OverlapTest, getSk)
{
    const std::vector<ModuleBase::Vector3<double>> kvec(1, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
    hamilt::HS_Matrix_K<double> hsk(paraV);
    hsk.set_zero_sk();
    Grid_Driver gd(0, 0);
    const BasisFlattenedIndexing basis = operator_test::make_s_orbital_basis(ucell);
    hamilt::Overlap<hamilt::OperatorLCAO<double, double>> op(
        &hsk, kvec, nullptr, SR, basis, paraV->para_2d(), &ucell, orb_cutoff, &gd, &intor_);
    op.contributeHR();
    op.contributeHk(0);
    double *sk_from_method = op.getSk();
    double *sk_from_hsk = hsk.get_sk();
    EXPECT_EQ(sk_from_method, sk_from_hsk);
    for (int i = 0; i < hsk.get_size(); ++i)
    {
        EXPECT_EQ(sk_from_method[i], sk_from_hsk[i]);
    }
}

TEST_F(OverlapTest, kVectorCaching)
{
    std::vector<ModuleBase::Vector3<double>> kvec(2, ModuleBase::Vector3<double>(0.1, 0.2, 0.3));
    hamilt::HS_Matrix_K<std::complex<double>> hsk(paraV);
    hsk.set_zero_sk();
    Grid_Driver gd(0, 0);
    const BasisFlattenedIndexing basis = operator_test::make_s_orbital_basis(ucell);
    hamilt::Overlap<hamilt::OperatorLCAO<std::complex<double>, double>> op(
        &hsk, kvec, nullptr, SR, basis, paraV->para_2d(), &ucell, orb_cutoff, &gd, &intor_);
    op.contributeHR();
    op.contributeHk(0);
    std::complex<double> *sk = hsk.get_sk();
    std::complex<double> first_value = sk[0];
    hsk.set_zero_sk();
    op.contributeHk(1);
    std::complex<double> second_value = sk[0];
    EXPECT_NEAR(first_value.real(), second_value.real(), 1e-10);
    EXPECT_NEAR(first_value.imag(), second_value.imag(), 1e-10);
}

TEST_F(OverlapTest, singleAtom)
{
    UnitCell ucell_single;
    Atom atom_storage[1];
    ucell_single.ntype = 1;
    ucell_single.nat = 1;
    ucell_single.atoms = atom_storage;
    ucell_single.iat2it.resize(1, 0);
    ucell_single.iat2ia.resize(1, 0);
    ucell_single.itia2iat.create(1, 1);
    ucell_single.itia2iat(0, 0) = 0;
    ucell_single.atoms[0].tau.resize(1, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
    ucell_single.atoms[0].na = 1;
    ucell_single.atoms[0].nw = 5;
    ucell_single.atoms[0].iw2l.resize(5, 0);
    ucell_single.atoms[0].iw2m.resize(5, 0);
    ucell_single.atoms[0].iw2n.resize(5, 0);
    ucell_single.set_iat2iwt(1);

    std::unique_ptr<Parallel_Orbitals> paraV_single;
#ifdef __MPI
    paraV_single.reset(new Parallel_Orbitals());
    paraV_single->para_2d().init(5, 5, 5, MPI_COMM_WORLD, false);
    paraV_single->set_atomic_trace(ucell_single.get_iat2iwt(), 1, 5);
#endif
    hamilt::HContainer<double> sr_single(paraV_single.get());
    const std::vector<ModuleBase::Vector3<double>> kvec(1, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
    hamilt::HS_Matrix_K<double> hsk(paraV_single.get());
    hsk.set_zero_sk();
    Grid_Driver gd(0, 0);
    const BasisFlattenedIndexing basis = operator_test::make_s_orbital_basis(ucell_single);
    hamilt::Overlap<hamilt::OperatorLCAO<double, double>> op(
        &hsk, kvec, nullptr, &sr_single, basis, paraV_single->para_2d(), &ucell_single, orb_cutoff, &gd, &intor_);
    op.contributeHR();
    op.contributeHk(0);
}

TEST_F(OverlapTest, differentOrbitals)
{
    ucell.atoms[0].iw2l = {0, 1, 1, 1, 2, 0, 0, 0, 0, 0};
    ucell.atoms[0].iw2m = {0, -1, 0, 1, 0, 0, 0, 0, 0, 0};
    const std::vector<ModuleBase::Vector3<double>> kvec(1, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
    hamilt::HS_Matrix_K<double> hsk(paraV);
    hsk.set_zero_sk();
    Grid_Driver gd(0, 0);
    const BasisFlattenedIndexing basis = operator_test::make_s_orbital_basis(ucell);
    hamilt::Overlap<hamilt::OperatorLCAO<double, double>> op(
        &hsk, kvec, nullptr, SR, basis, paraV->para_2d(), &ucell, orb_cutoff, &gd, &intor_);
    op.contributeHR();
    op.contributeHk(0);
}

TEST_F(OverlapTest, forceCalculation) { run_npol1_force_stress(true, false, false); }

TEST_F(OverlapTest, stressCalculation) { run_npol1_force_stress(false, true, true); }

TEST_F(OverlapTest, forceStressTogether) { run_npol1_force_stress(true, true, true); }

TEST_F(OverlapTest, zeroOrbitalCutoff)
{
    const std::vector<double> zero_cutoff(1, 0.0);
    const std::vector<ModuleBase::Vector3<double>> kvec(1, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
    hamilt::HS_Matrix_K<double> hsk(paraV);
    Grid_Driver gd(0, 0);
    const BasisFlattenedIndexing basis = operator_test::make_s_orbital_basis(ucell);
    hamilt::Overlap<hamilt::OperatorLCAO<double, double>> op(
        &hsk, kvec, nullptr, SR, basis, paraV->para_2d(), &ucell, zero_cutoff, &gd, &intor_);
    op.contributeHR();
    EXPECT_GE(SR->size_atom_pairs(), 0);
}

TEST_F(OverlapTest, largeOrbitalCutoff)
{
    const std::vector<double> large_cutoff(1, 1000.0);
    const std::vector<ModuleBase::Vector3<double>> kvec(1, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
    hamilt::HS_Matrix_K<double> hsk(paraV);
    Grid_Driver gd(0, 0);
    const BasisFlattenedIndexing basis = operator_test::make_s_orbital_basis(ucell);
    hamilt::Overlap<hamilt::OperatorLCAO<double, double>> op(
        &hsk, kvec, nullptr, SR, basis, paraV->para_2d(), &ucell, large_cutoff, &gd, &intor_);
    op.contributeHR();
    op.contributeHk(0);
}

TEST_F(OverlapTest, cutoffBoundary)
{
    ucell.lat0 = 1.0;
    ucell.latvec.e11 = 10.0;
    ucell.latvec.e22 = 10.0;
    ucell.latvec.e33 = 10.0;
    ucell.atoms[0].tau[1] = ModuleBase::Vector3<double>(0.5, 0.0, 0.0);
    const std::vector<double> cutoff(1, 2.5);
    const std::vector<ModuleBase::Vector3<double>> kvec(1, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
    hamilt::HS_Matrix_K<double> hsk(paraV);
    Grid_Driver gd(0, 0);
    const BasisFlattenedIndexing basis = operator_test::make_s_orbital_basis(ucell);
    hamilt::Overlap<hamilt::OperatorLCAO<double, double>> op(
        &hsk, kvec, nullptr, SR, basis, paraV->para_2d(), &ucell, cutoff, &gd, &intor_);
    op.contributeHR();
    EXPECT_GE(SR->size_atom_pairs(), 0);
}

TEST_F(OverlapTest, hermitianProperty)
{
    const std::vector<ModuleBase::Vector3<double>> kvec(1, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
    hamilt::HS_Matrix_K<std::complex<double>> hsk(paraV);
    hsk.set_zero_sk();
    Grid_Driver gd(0, 0);
    const BasisFlattenedIndexing basis = operator_test::make_s_orbital_basis(ucell);
    hamilt::Overlap<hamilt::OperatorLCAO<std::complex<double>, double>> op(
        &hsk, kvec, nullptr, SR, basis, paraV->para_2d(), &ucell, orb_cutoff, &gd, &intor_);
    op.contributeHR();
    op.contributeHk(0);
    std::complex<double> *sk = hsk.get_sk();
    const int nrow = paraV->para_2d().nrloc();
    const int ncol = paraV->para_2d().ncloc();
    for (int i = 0; i < std::min(nrow, ncol); ++i)
    {
        const int idx = i * ncol + i;
        if (idx < nrow * ncol)
        {
            EXPECT_NEAR(sk[idx].imag(), 0.0, 1e-8);
        }
    }
}

TEST_F(OverlapTest, nullSRPointer)
{
    const std::vector<ModuleBase::Vector3<double>> kvec(1, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
    hamilt::HS_Matrix_K<double> hsk(paraV);
    hsk.set_zero_sk();
    Grid_Driver gd(0, 0);
    const BasisFlattenedIndexing basis = operator_test::make_s_orbital_basis(ucell);
    hamilt::Overlap<hamilt::OperatorLCAO<double, double>> op(
        &hsk, kvec, nullptr, nullptr, basis, paraV->para_2d(), &ucell, orb_cutoff, &gd, &intor_);
    SUCCEED();
}

TEST_F(OverlapTest, forceCalculationNpol2) { run_npol2_force_stress(true, false, false); }

TEST_F(OverlapTest, stressCalculationNpol2) { run_npol2_force_stress(false, true, true); }

int main(int argc, char **argv)
{
#ifdef __MPI
    MPI_Init(&argc, &argv);
#endif
    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();
#ifdef __MPI
    MPI_Finalize();
#endif
    return result;
}
