#include "source_basis/module_pw/pw_basis_sup.h"

#include "source_base/constants.h"
#ifdef __MPI
#include "source_base/parallel_global.h"
#include "source_base/parallel_reduce.h"
#endif

#include <cstddef>
#include <gtest/gtest.h>
#include <string>
#include <vector>

namespace
{

int g_nproc_in_pool = 1;
int g_rank_in_pool = 0;

} // namespace

TEST(PwBasisSupTest, DistributeDenseConsistentWithSmooth)
{
#ifdef __FLOAT_FFTW
    const std::string precision_flag = "mixing";
#else
    const std::string precision_flag = "double";
#endif
    const std::string device_flag = "cpu";

    const ModuleBase::Matrix3 latvec(20, 1, 0, 0, 1, 0, 0, 0, 5);
    const bool gamma_only = false;
    const double wfcecut = 70.0;
    const double wfcecutdense = 100.0;
    const double lat0 = 1.0;
    const int distribution_type = 1;
    const bool xprime = false;

    ModulePW::PW_Basis pwsmooth(device_flag, precision_flag);
#ifdef __MPI
    pwsmooth.initmpi(g_nproc_in_pool, g_rank_in_pool, POOL_WORLD);
#endif
    pwsmooth.initgrids(lat0, latvec, wfcecut);
    pwsmooth.initparameters(gamma_only, wfcecut, distribution_type, xprime);
    pwsmooth.setuptransform();
    pwsmooth.collect_local_pw();
    pwsmooth.collect_uniqgg();

    ModulePW::PW_Basis_Sup pwdense(device_flag, precision_flag);
#ifdef __MPI
    pwdense.initmpi(g_nproc_in_pool, g_rank_in_pool, POOL_WORLD);
#endif
    pwdense.initgrids(lat0, latvec, wfcecutdense);
    pwdense.initparameters(gamma_only, wfcecutdense, distribution_type, xprime);
    pwdense.setuptransform(&pwsmooth);
    pwdense.collect_local_pw();
    pwdense.collect_uniqgg();

    const ModuleBase::Matrix3 gt_mat = latvec.Inverse();
    const ModuleBase::Matrix3 g_mat = gt_mat.Transpose();
    const ModuleBase::Matrix3 ggt_mat = g_mat * gt_mat;
    const double tpiba2 = ModuleBase::TWO_PI * ModuleBase::TWO_PI / lat0 / lat0;
    const double ggecut = wfcecutdense / tpiba2;

    const int totnpw_ref = 1751;
    const int totnst_ref = 161;
    const int nx_ref = 64;
    const int ny_ref = 3;
    const int nz_ref = 15;
    const int nxyz_ref = nx_ref * ny_ref * nz_ref;

    const int npw_per_ref[12][12] = {
        {1751},
        {874, 877},
        {583, 584, 584},
        {438, 438, 439, 436},
        {351, 350, 350, 351, 349},
        {293, 293, 293, 290, 291, 291},
        {251, 251, 251, 251, 249, 249, 249},
        {220, 221, 218, 218, 218, 220, 218, 218},
        {196, 196, 196, 194, 194, 194, 194, 194, 193},
        {175, 176, 176, 176, 176, 174, 174, 176, 175, 173},
        {161, 159, 161, 161, 158, 159, 158, 158, 159, 158, 159},
        {148, 148, 148, 145, 145, 145, 145, 145, 145, 146, 145, 146},
    };
    const int nst_per_ref[12][12] = {
        {161},
        {80, 81},
        {53, 54, 54},
        {40, 40, 41, 40},
        {33, 32, 32, 33, 31},
        {27, 27, 27, 26, 27, 27},
        {23, 23, 23, 23, 23, 23, 23},
        {20, 21, 20, 20, 20, 20, 20, 20},
        {18, 18, 18, 18, 18, 18, 18, 18, 17},
        {17, 16, 16, 16, 16, 16, 16, 16, 17, 15},
        {15, 15, 15, 15, 14, 15, 14, 14, 15, 14, 15},
        {14, 14, 14, 13, 13, 13, 13, 13, 13, 14, 13, 14},
    };

    std::vector<int> npw_per(static_cast<std::size_t>(g_nproc_in_pool), 0);
    npw_per[static_cast<std::size_t>(g_rank_in_pool)] = pwdense.npw;
#ifdef __MPI
    Parallel_Reduce::reduce_int_pool(npw_per.data(), g_nproc_in_pool);
#endif
    if (g_rank_in_pool == 0 && g_nproc_in_pool <= 12)
    {
        const int row = g_nproc_in_pool - 1;
        for (int ip = 0; ip < g_nproc_in_pool; ++ip)
        {
            const int actual_npw = npw_per[static_cast<std::size_t>(ip)];
            const int actual_nst = pwdense.nst_per[ip];
            EXPECT_EQ(npw_per_ref[row][ip], actual_npw);
            EXPECT_EQ(nst_per_ref[row][ip], actual_nst);
        }
    }

    int tot_npw = pwdense.npw;
#ifdef __MPI
    Parallel_Reduce::reduce_int_pool(tot_npw);
#endif
    EXPECT_EQ(pwdense.nx, nx_ref);
    EXPECT_EQ(pwdense.ny, ny_ref);
    EXPECT_EQ(pwdense.nz, nz_ref);
    EXPECT_EQ(pwdense.fftnx, nx_ref);
    EXPECT_EQ(pwdense.fftny, ny_ref);
    EXPECT_EQ(tot_npw, totnpw_ref);
    EXPECT_EQ(pwdense.npwtot, totnpw_ref);
    EXPECT_EQ(pwdense.nstot, totnst_ref);
    EXPECT_EQ(pwdense.nxyz, nxyz_ref);

    const std::size_t grid_size = static_cast<std::size_t>(pwdense.nxyz);
    std::vector<int> tmpx(grid_size, 0);
    std::vector<int> tmpy(grid_size, 0);
    std::vector<int> tmpz(grid_size, 0);

    std::vector<int> startnst(static_cast<std::size_t>(g_nproc_in_pool), 0);
    for (int ip = 1; ip < g_nproc_in_pool; ++ip)
    {
        const std::size_t cur_ip = static_cast<std::size_t>(ip);
        const std::size_t prev_ip = static_cast<std::size_t>(ip - 1);
        startnst[cur_ip] = startnst[prev_ip] + pwdense.nst_per[ip - 1];
    }

    const int rank_stick_offset = startnst[static_cast<std::size_t>(g_rank_in_pool)];
    for (int ig = 0; ig < pwdense.npw; ++ig)
    {
        const int istot = pwdense.ig2isz[ig] / pwdense.nz + rank_stick_offset;
        const int iz = pwdense.ig2isz[ig] % pwdense.nz;
        const int iy = pwdense.istot2ixy[istot] % pwdense.ny;
        const int ix = pwdense.istot2ixy[istot] / pwdense.ny;
        const std::size_t flat = static_cast<std::size_t>(iz + (iy + ix * pwdense.ny) * pwdense.nz);
        tmpx[flat] = static_cast<int>(pwdense.gdirect[ig].x);
        tmpy[flat] = static_cast<int>(pwdense.gdirect[ig].y);
        tmpz[flat] = static_cast<int>(pwdense.gdirect[ig].z);
    }

#ifdef __MPI
    Parallel_Reduce::reduce_int_pool(tmpx.data(), pwdense.nxyz);
    Parallel_Reduce::reduce_int_pool(tmpy.data(), pwdense.nxyz);
    Parallel_Reduce::reduce_int_pool(tmpz.data(), pwdense.nxyz);
#endif

    if (g_rank_in_pool == 0)
    {
        for (int iz = 0; iz < pwdense.nz; ++iz)
        {
            for (int iy = 0; iy < pwdense.ny; ++iy)
            {
                for (int ix = 0; ix < pwdense.nx; ++ix)
                {
                    ModuleBase::Vector3<double> f(ix, iy, iz);
                    if (iz >= (pwdense.nz / 2) + 1)
                    {
                        f.z -= pwdense.nz;
                    }
                    if (iy >= (pwdense.ny / 2) + 1)
                    {
                        f.y -= pwdense.ny;
                    }
                    if (ix >= (pwdense.nx / 2) + 1)
                    {
                        f.x -= pwdense.nx;
                    }
                    const double modulus = f * (ggt_mat * f);
                    if (modulus <= ggecut)
                    {
                        const std::size_t flat = static_cast<std::size_t>(iz + (iy + ix * pwdense.ny) * pwdense.nz);
                        const int fx = static_cast<int>(f.x);
                        const int fy = static_cast<int>(f.y);
                        const int fz = static_cast<int>(f.z);
                        EXPECT_EQ(tmpx[flat], fx);
                        EXPECT_EQ(tmpy[flat], fy);
                        EXPECT_EQ(tmpz[flat], fz);
                    }
                }
            }
        }
    }

    for (int ig = 0; ig < pwdense.npw; ++ig)
    {
        const ModuleBase::Vector3<double> f = pwdense.gdirect[ig];
        const ModuleBase::Vector3<double> gcar = f * g_mat;
        const double modulus = f * ggt_mat * f;
        const int uniq_idx = pwdense.ig2igg[ig];
        EXPECT_NEAR(gcar.x, pwdense.gcar[ig].x, 1.0e-6);
        EXPECT_NEAR(gcar.y, pwdense.gcar[ig].y, 1.0e-6);
        EXPECT_NEAR(gcar.z, pwdense.gcar[ig].z, 1.0e-6);
        EXPECT_NEAR(modulus, pwdense.gg[ig], 1.0e-6);
        EXPECT_NEAR(pwdense.gg[ig], pwdense.gg_uniq[uniq_idx], 1.0e-8);
    }

    for (int igg = 1; igg < pwdense.ngg; ++igg)
    {
        const double cur_gg = pwdense.gg_uniq[igg];
        const double prev_gg = pwdense.gg_uniq[igg - 1];
        EXPECT_GT(cur_gg, prev_gg);
    }

    if (pwdense.ig_gge0 >= 0)
    {
        const double zero_gg = pwdense.gg[pwdense.ig_gge0];
        EXPECT_NEAR(0.0, zero_gg, 1.0e-8);
    }

    for (int ig = 0; ig < pwsmooth.npw; ++ig)
    {
        EXPECT_DOUBLE_EQ(pwsmooth.gcar[ig].x, pwdense.gcar[ig].x);
        EXPECT_DOUBLE_EQ(pwsmooth.gcar[ig].y, pwdense.gcar[ig].y);
        EXPECT_DOUBLE_EQ(pwsmooth.gcar[ig].z, pwdense.gcar[ig].z);
    }
}

int main(int argc, char** argv)
{
#ifdef __MPI
    int nproc = 1;
    int nthread = 1;
    int my_rank = 0;
    Parallel_Global::read_pal_param(argc, argv, nproc, nthread, my_rank);
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;

    const int bndpar = 1;
    const int kpar = 1;
    int nproc_in_bndgroup = 1;
    int rank_in_bpgroup = 0;
    int my_bndgroup = 0;
    int my_pool = 0;
    Parallel_Global::init_pools(nproc,
                                my_rank,
                                bndpar,
                                kpar,
                                nproc_in_bndgroup,
                                rank_in_bpgroup,
                                my_bndgroup,
                                g_nproc_in_pool,
                                g_rank_in_pool,
                                my_pool);
#endif

    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();

#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return result;
}
