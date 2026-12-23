#ifndef ABACUS_DFTU_NAO_OP_TEST_FIXTURE_H
#define ABACUS_DFTU_NAO_OP_TEST_FIXTURE_H

#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include "gtest/gtest.h"

extern Plus_U_Base dftu;
extern int test_size;
extern int test_nw;

class DFTUTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
#ifdef __MPI
        MPI_Comm_size(MPI_COMM_WORLD, &dsize);
        MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
#endif

        ucell.ntype = 1;
        ucell.nat = test_size;
        ucell.atoms = new Atom[ucell.ntype];
        ucell.iat2it.resize(ucell.nat);
        ucell.iat2ia.resize(ucell.nat);
        ucell.atoms[0].tau.resize(ucell.nat);
        ucell.lat0 = 1.0;
        ucell.itia2iat.create(ucell.ntype, ucell.nat);
        for (int iat = 0; iat < ucell.nat; iat++)
        {
            ucell.iat2it[iat] = 0;
            ucell.iat2ia[iat] = iat;
            ucell.atoms[0].tau[iat] = ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
            ucell.itia2iat(0, iat) = iat;
        }
        ucell.atoms[0].na = test_size;
        ucell.atoms[0].nw = test_nw;
        ucell.atoms[0].iw2l.resize(test_nw);
        ucell.atoms[0].iw2m.resize(test_nw);
        ucell.atoms[0].iw2n.resize(test_nw);
        for (int iw = 0; iw < test_nw; ++iw)
        {
            ucell.atoms[0].iw2l[iw] = 2;
            ucell.atoms[0].iw2m[iw] = 0;
            ucell.atoms[0].iw2n[iw] = 0;
        }
        ucell.set_iat2iwt(1);
        init_parav();
        HR = new hamilt::HContainer<double>(ucell, paraV);

        dftu.occmat().data().resize(test_size);
        for (int iat = 0; iat < test_size; iat++)
        {
            dftu.occmat().data()[iat].resize(3);
            for (int l = 0; l < 3; l++)
            {
                dftu.occmat().data()[iat][l].resize(2);
                dftu.occmat().data()[iat][l][0].create(2 * l + 1, 2 * l + 1);
                dftu.occmat().data()[iat][l][1].create(2 * l + 1, 2 * l + 1);
            }
        }
        dftu.u_current = {U_test};
        dftu.l_channel = {orbital_c_test};
    }

    void TearDown() override
    {
        delete HR;
        delete paraV;
        delete[] ucell.atoms;
    }

    double occ_mat_c(int iat, int spin, int icc) const { return dftu.occmat().data()[iat][2][spin].c[icc]; }

    template <typename TK>
    void check_density_built_spin_factors();

    template <typename TR>
    void check_onsite_linear_mixing(const int nspin);

#ifdef __MPI
    void init_parav()
    {
        int nb = 10;
        int global_row = test_size * test_nw * ucell.get_npol();
        int global_col = global_row;
        std::ofstream ofs_running;
        paraV = new Parallel_Orbitals();
        paraV->para_2d().init(global_row, global_col, nb, MPI_COMM_WORLD, false);
        paraV->set_atomic_trace(ucell.get_iat2iwt(), test_size, global_row);
    }
#else
    void init_parav() {}
#endif

    UnitCell ucell;
    hamilt::HContainer<double> *HR;
    Parallel_Orbitals *paraV;
    TwoCenterIntegrator intor_;

    int dsize = 1;
    int my_rank = 0;
    double U_test = 1.0;
    int orbital_c_test = 2;
    double onsite_radius_test = 1.0;
};

#endif // ABACUS_DFTU_NAO_OP_TEST_FIXTURE_H
