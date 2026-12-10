#include "source_base/matrix3.h"
#include "source_base/parallel_global.h"
#include "source_base/parallel_grid.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_parallel.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_parameter/parameter.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

bool XC_Functional::ked_flag = false;
void XC_Functional::set_xc_type(const std::string xc_func_in)
{
    ked_flag = xc_func_in == "scan";
}
Charge::Charge()
{
}
Charge::~Charge()
{
}

auto sum_array = [](const double* v, const int& nv) {
    double sum = 0;
    for (int i = 0; i < nv; ++i)
    {
        sum += v[i];
    }
    return sum;
};
/************************************************
 *  unit test of module_charge/chg_parallel.cpp
 ***********************************************/

/**
 * - Tested Functions:
 *   - rho_mpi: module_charge::rho_mpi()
 *     - test rho_mpi
 *   - reduce_diff_pools: module_charge::reduce_diff_pools()
 *     - test reduce_diff_pools
 *     - using rhopw and GlobalV
 */

class ChargeMpiTest : public ::testing::Test
{
  protected:
    Charge* charge;
    std::string output;
    double lat0 = 4;
    ModuleBase::Matrix3 latvec;
    int world_size = 1;
    void SetUp() override
    {
        charge = new Charge;
        MPI_Comm_size(MPI_COMM_WORLD, &world_size);
    }
    void TearDown() override
    {
        delete charge;
    }
};

TEST_F(ChargeMpiTest, reduce_diff_pools1)
{
    if (GlobalV::NPROC >= 2 && GlobalV::NPROC % 2 == 0)
    {
        const int kpar = 2;
        GlobalV::KPAR = kpar;  // reduce_across_pools still reads the global
        Parallel_Global::init_pools(GlobalV::NPROC,
                                    GlobalV::MY_RANK,
                                    PARAM.inp.bndpar,
                                    kpar,
                                    GlobalV::NPROC_IN_BNDGROUP,
                                    GlobalV::RANK_IN_BPGROUP,
                                    GlobalV::MY_BNDGROUP,
                                    GlobalV::NPROC_IN_POOL,
                                    GlobalV::RANK_IN_POOL,
                                    GlobalV::MY_POOL);
        ModulePW::PW_Basis* rhopw = new ModulePW::PW_Basis();
        rhopw->initmpi(GlobalV::NPROC_IN_POOL, GlobalV::RANK_IN_POOL, POOL_WORLD);
        rhopw->initgrids(lat0, latvec, 40);
        rhopw->initparameters(false, 10);
        rhopw->setuptransform();
        Parallel_Grid pgrid;
        pgrid.init(rhopw->nx, rhopw->ny, rhopw->nz, rhopw->nplane, rhopw->nrxx, rhopw->nz, 1, world_size, kpar);
        charge->pgrid = &pgrid;

        int nz = rhopw->nz;
        const int nrxx = rhopw->nrxx;
        const int nxy = rhopw->nxy;
        const int nplane = rhopw->nplane;
        charge->nrxx = nrxx;
        double* array_rho = new double[nrxx];
        for (int ir = 0; ir < nxy; ++ir)
        {
            for (int iz = 0; iz < nplane; ++iz)
            {
                array_rho[nplane * ir + iz] = (rhopw->startz_current + iz + ir * nz) / double(nxy * nz);
            }
        }
        double refsum = sum_array(array_rho, nrxx);

        module_charge::reduce_diff_pools(array_rho, *charge, kpar,
                                         PARAM.globalv.all_ks_run, PARAM.inp.bndpar);
        double sum = sum_array(array_rho, nrxx);
        EXPECT_EQ(sum, refsum * kpar);

        delete[] array_rho;
        delete rhopw;
    }
}

TEST_F(ChargeMpiTest, reduce_diff_pools2)
{
    if (GlobalV::NPROC >= 3)
    {
        const int kpar = 3;
        GlobalV::KPAR = kpar;  // reduce_across_pools still reads the global
        Parallel_Global::divide_pools(GlobalV::NPROC,
                                      GlobalV::MY_RANK,
                                      PARAM.inp.bndpar,
                                      kpar,
                                      GlobalV::NPROC_IN_BNDGROUP,
                                      GlobalV::RANK_IN_BPGROUP,
                                      GlobalV::MY_BNDGROUP,
                                      GlobalV::NPROC_IN_POOL,
                                      GlobalV::RANK_IN_POOL,
                                      GlobalV::MY_POOL);
        ModulePW::PW_Basis* rhopw = new ModulePW::PW_Basis();
        rhopw->initmpi(GlobalV::NPROC_IN_POOL, GlobalV::RANK_IN_POOL, POOL_WORLD);
        rhopw->initgrids(lat0, latvec, 40);
        rhopw->initparameters(false, 10);
        rhopw->setuptransform();
        charge->rhopw = rhopw;
        Parallel_Grid pgrid;
        pgrid.init(rhopw->nx, rhopw->ny, rhopw->nz, rhopw->nplane, rhopw->nrxx, rhopw->nz, 1, world_size, kpar);
        charge->pgrid = &pgrid;

        int nz = rhopw->nz;
        const int nrxx = rhopw->nrxx;
        const int nxy = rhopw->nxy;
        const int nplane = rhopw->nplane;
        charge->nrxx = nrxx;
        double* array_ref = new double[nxy * nz];
        for (int ixyz = 0; ixyz < nxy * nz; ++ixyz)
        {
            array_ref[ixyz] = ixyz / double(nxy * nz);
        }
        double refsum = sum_array(array_ref, nxy * nz);

        double* array_rho = new double[nrxx];
        for (int ir = 0; ir < nxy; ++ir)
        {
            for (int iz = 0; iz < nplane; ++iz)
            {
                array_rho[nplane * ir + iz] = (rhopw->startz_current + iz + ir * nz) / double(nxy * nz);
            }
        }

        module_charge::reduce_diff_pools(array_rho, *charge, kpar,
                                         PARAM.globalv.all_ks_run, PARAM.inp.bndpar);
        double sum = sum_array(array_rho, nrxx);
        MPI_Allreduce(MPI_IN_PLACE, &sum, 1, MPI_DOUBLE, MPI_SUM, POOL_WORLD);
        EXPECT_EQ(sum, refsum * kpar);

        delete[] array_rho;
        delete rhopw;
        delete[] array_ref;
    }
}

TEST_F(ChargeMpiTest, rho_mpi)
{
    if (GlobalV::NPROC >= 2)
    {
        const int kpar = 2;
        GlobalV::KPAR = kpar;  // reduce_across_pools still reads the global
        Parallel_Global::divide_pools(GlobalV::NPROC,
                                      GlobalV::MY_RANK,
                                      PARAM.inp.bndpar,
                                      kpar,
                                      GlobalV::NPROC_IN_BNDGROUP,
                                      GlobalV::RANK_IN_BPGROUP,
                                      GlobalV::MY_BNDGROUP,
                                      GlobalV::NPROC_IN_POOL,
                                      GlobalV::RANK_IN_POOL,
                                      GlobalV::MY_POOL);
        ModulePW::PW_Basis* rhopw = new ModulePW::PW_Basis();
        rhopw->initmpi(GlobalV::NPROC_IN_POOL, GlobalV::RANK_IN_POOL, POOL_WORLD);
        rhopw->initgrids(lat0, latvec, 40);
        rhopw->initparameters(false, 10);
        rhopw->setuptransform();
        charge->rhopw = rhopw;
        Parallel_Grid pgrid;
        pgrid.init(rhopw->nx, rhopw->ny, rhopw->nz, rhopw->nplane, rhopw->nrxx, rhopw->nz, 1, world_size, kpar);
        charge->pgrid = &pgrid;
        ASSERT_EQ(PARAM.inp.nspin, 1);
        charge->rho = new double*[1];
        charge->kin_r = new double*[1];

        int nz = rhopw->nz;
        const int nrxx = rhopw->nrxx;
        const int nxy = rhopw->nxy;
        const int nplane = rhopw->nplane;
        charge->nrxx = nrxx;
        charge->rho[0] = new double[nrxx];
        charge->kin_r[0] = new double[nrxx];
        module_charge::rho_mpi(*charge, kpar, PARAM.globalv.all_ks_run,
                               PARAM.inp.bndpar, PARAM.inp.nspin);

        delete[] charge->rho[0];
        delete[] charge->rho;
        delete[] charge->kin_r[0];
        delete[] charge->kin_r;
        delete rhopw;
    }

    const int kpar = 1;
    GlobalV::KPAR = kpar;  // reduce_across_pools still reads the global
    module_charge::rho_mpi(*charge, kpar, PARAM.globalv.all_ks_run,
                           PARAM.inp.bndpar, PARAM.inp.nspin);
}

TEST_F(ChargeMpiTest, kin_r_mpi)
{
    if (GlobalV::NPROC >= 2 && GlobalV::NPROC % 2 == 0)
    {
        ASSERT_EQ(PARAM.inp.nspin, 1);
        ASSERT_EQ(PARAM.inp.bndpar, 1);
        const int kpar = 2;
        GlobalV::KPAR = kpar;  // reduce_across_pools still reads the global

        Parallel_Global::divide_pools(GlobalV::NPROC,
                                      GlobalV::MY_RANK,
                                      PARAM.inp.bndpar,
                                      kpar,
                                      GlobalV::NPROC_IN_BNDGROUP,
                                      GlobalV::RANK_IN_BPGROUP,
                                      GlobalV::MY_BNDGROUP,
                                      GlobalV::NPROC_IN_POOL,
                                      GlobalV::RANK_IN_POOL,
                                      GlobalV::MY_POOL);
        ModulePW::PW_Basis* rhopw = new ModulePW::PW_Basis();
        rhopw->initmpi(GlobalV::NPROC_IN_POOL, GlobalV::RANK_IN_POOL, POOL_WORLD);
        rhopw->initgrids(lat0, latvec, 40);
        rhopw->initparameters(false, 10);
        rhopw->setuptransform();
        charge->rhopw = rhopw;
        Parallel_Grid pgrid;
        pgrid.init(rhopw->nx, rhopw->ny, rhopw->nz, rhopw->nplane, rhopw->nrxx, rhopw->nz, 1, world_size, kpar);
        charge->pgrid = &pgrid;

        const int nz = rhopw->nz;
        const int nrxx = rhopw->nrxx;
        const int nxy = rhopw->nxy;
        const int nplane = rhopw->nplane;
        charge->nrxx = nrxx;
        charge->kin_r = new double*[1];
        charge->kin_r[0] = new double[nrxx];

        for (int ir = 0; ir < nxy; ++ir)
        {
            for (int iz = 0; iz < nplane; ++iz)
            {
                charge->kin_r[0][nplane * ir + iz] = (rhopw->startz_current + iz + ir * nz) / double(nxy * nz);
            }
        }
        const double refsum = sum_array(charge->kin_r[0], nrxx);

        module_charge::kin_r_mpi(*charge, kpar, PARAM.globalv.all_ks_run,
                                 PARAM.inp.bndpar, PARAM.inp.nspin);
        const double sum = sum_array(charge->kin_r[0], nrxx);
        EXPECT_EQ(sum, refsum * kpar);

        delete[] charge->kin_r[0];
        delete[] charge->kin_r;
        delete rhopw;
    }
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    MPI_Comm_size(MPI_COMM_WORLD, &GlobalV::NPROC);
    MPI_Comm_rank(MPI_COMM_WORLD, &GlobalV::MY_RANK);
    int result = 0;
    testing::InitGoogleTest(&argc, argv);
    result = RUN_ALL_TESTS();
    MPI_Finalize();
    return result;
}
