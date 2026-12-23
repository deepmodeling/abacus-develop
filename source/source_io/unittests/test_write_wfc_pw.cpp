#include "gtest/gtest.h"

#include "source_base/parallel_reduce.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_io/module_wf/write_wfc_pw.h"
#include "source_psi/psi.h"

#ifdef __MPI
#include "mpi.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/module_parallel/para_world.h"
#include "source_base/parallel_global.h"
#include "source_basis/module_pw/test/test_tool.h"
#endif

#include <complex>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

UnitCell::UnitCell()
{
}
UnitCell::~UnitCell()
{
}
Magnetism::Magnetism()
{
}
Magnetism::~Magnetism()
{
}
SepPot::SepPot()
{
}
SepPot::~SepPot()
{
}
Sep_Cell::Sep_Cell() noexcept
{
}
Sep_Cell::~Sep_Cell() noexcept
{
}

/**
 * - Tested Functions:
 *  - write_wfc_pw() with out_wfc_pw = 2: every byte of the binary file
 */

namespace
{
// Size of the pool and rank in it. All processes form one pool.
int pool_size = 1;
int pool_rank = 0;

template <typename T>
void append_bytes(std::string& bytes, const T& value)
{
    bytes.append(reinterpret_cast<const char*>(&value), sizeof(T));
}

// Coefficient of a band and spinor component at a plane wave of the whole pool.
std::complex<double> coefficient(const int band, const int component, const int ig_pool)
{
    return std::complex<double>(1000.0 * band + ig_pool + 0.25, -500.0 * component - ig_pool);
}

void check_binary_file(const int npol)
{
    const int nks = 1;
    const int nbands = 3;
    const int nspin = (npol == 2) ? 4 : 1;
    const int nproc = pool_size;
    const int rank = pool_rank;
    const double ecutwfc = 20.0;

    K_Vectors kv;
    kv.set_nkstot(nks);
    kv.set_nks(nks);
    kv.isk = {0};
    kv.ik2iktot = {0};
    kv.wk = {2.0};
    kv.kvec_d = {ModuleBase::Vector3<double>(0.1, 0.2, 0.3)};

    ModulePW::PW_Basis_K wfcpw;
#ifdef __MPI
    wfcpw.initmpi(nproc, rank, POOL_WORLD);
#endif
    wfcpw.initgrids(5.3233, ModuleBase::Matrix3(-0.5, 0.0, 0.5, 0.0, 0.5, 0.5, -0.5, 0.5, 0.0), 80);
    wfcpw.initparameters(false, ecutwfc, nks, kv.kvec_d.data());
    wfcpw.setuptransform();
    wfcpw.collect_local_pw();
    kv.kvec_c = {wfcpw.kvec_c[0]};
    kv.ngk = {wfcpw.npwk[0]};

    // The processes of a pool append their plane waves in rank order.
    const int ng = wfcpw.npwk[0];
    std::vector<int> ng_ranks(nproc, 0);
    ng_ranks[rank] = ng;
    Parallel_Reduce::reduce_all(ng_ranks.data(), nproc);
    int ng_pool = 0;
    int ng_before = 0;
    for (int ip = 0; ip < nproc; ++ip)
    {
        ng_before += (ip < rank) ? ng_ranks[ip] : 0;
        ng_pool += ng_ranks[ip];
    }

    const int nfftixyz = 3 * ng_pool;
    std::vector<int> fftixyz(nfftixyz, 0);
    for (int ig = 0; ig < ng; ++ig)
    {
        const int isz = wfcpw.igl2isz_k[ig];
        const int ixy = wfcpw.is2fftixy[isz / wfcpw.nz];
        fftixyz[3 * (ng_before + ig)] = ixy / wfcpw.fftny;
        fftixyz[3 * (ng_before + ig) + 1] = ixy % wfcpw.fftny;
        fftixyz[3 * (ng_before + ig) + 2] = isz % wfcpw.nz;
    }
    Parallel_Reduce::reduce_all(fftixyz.data(), nfftixyz);

    // Entries behind the plane waves of a component must not reach the file.
    const int npwk_max = wfcpw.npwk_max;
    const int nbasis = npwk_max * npol;
    psi::Psi<std::complex<double>> psi(nks, nbands, nbasis, kv.ngk, true);
    for (int ib = 0; ib < nbands; ++ib)
    {
        for (int i = 0; i < nbasis; ++i)
        {
            const int ig = i % npwk_max;
            const int component = i / npwk_max;
            psi(0, ib, i) = (ig < ng) ? coefficient(ib, component, ng_before + ig) : std::complex<double>(-7.0, -7.0);
        }
    }

    // Runs with another number of processes may use the same directory.
    const std::string prefix
        = testing::TempDir() + "write_wfc_pw_np" + std::to_string(nproc) + "_npol" + std::to_string(npol) + "_";
    std::ofstream running_log;
    ModuleIO::write_wfc_pw(/*istep=*/-1,
                           /*iter=*/-1,
                           /*append_step=*/-1,
                           /*kpar=*/1,
                           /*my_pool=*/0,
                           rank,
                           nbands,
                           nspin,
                           npol,
                           rank,
                           nproc,
                           /*out_wfc_pw=*/2,
                           /*out_app_flag=*/0,
                           ecutwfc,
                           prefix,
                           psi,
                           kv,
                           &wfcpw,
                           running_log,
                           "",
                           /*band_group=*/0);
#ifdef __MPI
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("test_write_wfc_pw", MPI_COMM_WORLD);
    Parallel::barrier(world);
#endif
    if (rank != 0)
    {
        return;
    }

    std::string expected;
    append_bytes(expected, 72);
    append_bytes(expected, 1);
    append_bytes(expected, nks);
    append_bytes(expected, kv.kvec_c[0].x);
    append_bytes(expected, kv.kvec_c[0].y);
    append_bytes(expected, kv.kvec_c[0].z);
    append_bytes(expected, kv.wk[0]);
    append_bytes(expected, ng_pool);
    append_bytes(expected, nbands);
    append_bytes(expected, ecutwfc);
    append_bytes(expected, wfcpw.lat0);
    append_bytes(expected, wfcpw.tpiba);
    append_bytes(expected, 72);
    append_bytes(expected, 72);
    const std::vector<double> lattice = {wfcpw.G.e11, wfcpw.G.e12, wfcpw.G.e13, wfcpw.G.e21, wfcpw.G.e22,
                                         wfcpw.G.e23, wfcpw.G.e31, wfcpw.G.e32, wfcpw.G.e33};
    for (const double element: lattice)
    {
        append_bytes(expected, element);
    }
    append_bytes(expected, 72);
    const int fftixyz_bytes = 4 * nfftixyz;
    append_bytes(expected, fftixyz_bytes);
    for (const int index: fftixyz)
    {
        append_bytes(expected, index);
    }
    append_bytes(expected, fftixyz_bytes);
    const int band_bytes = 16 * npol * ng_pool;
    for (int ib = 0; ib < nbands; ++ib)
    {
        append_bytes(expected, band_bytes);
        for (int component = 0; component < npol; ++component)
        {
            for (int ig = 0; ig < ng_pool; ++ig)
            {
                append_bytes(expected, coefficient(ib, component, ig));
            }
        }
        append_bytes(expected, band_bytes);
    }

    const std::string name = (nspin == 4) ? "wfk1s4_pw.dat" : "wfk1_pw.dat";
    const std::string file = prefix + name;
    std::ifstream ifs(file.c_str(), std::ios::binary);
    ASSERT_TRUE(ifs.is_open()) << file;
    const std::string written((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    ifs.close();
    std::remove(file.c_str());
    ASSERT_EQ(written.size(), expected.size());
    EXPECT_TRUE(written == expected);
}
} // namespace

TEST(WriteWfcPwTest, BinaryFile)
{
    check_binary_file(1);
}

TEST(WriteWfcPwTest, BinaryFileTwoSpinorComponents)
{
    check_binary_file(2);
}

int main(int argc, char** argv)
{
#ifdef __MPI
    int nproc_world = 1;
    int rank_world = 0;
    setupmpi(argc, argv, nproc_world, rank_world);
    int nproc_in_bndgroup = 1;
    int rank_in_bpgroup = 0;
    int my_bndgroup = 0;
    int my_pool = 0;
    Parallel_Global::divide_pools(nproc_world,
                                  rank_world,
                                  /*BNDPAR=*/1,
                                  /*KPAR=*/1,
                                  nproc_in_bndgroup,
                                  rank_in_bpgroup,
                                  my_bndgroup,
                                  pool_size,
                                  pool_rank,
                                  my_pool);
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    finishmpi();
#endif
    return result;
}
