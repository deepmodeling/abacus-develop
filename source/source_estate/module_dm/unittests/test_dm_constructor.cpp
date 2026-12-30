#include <chrono>
#include <limits>
#include <stdexcept>
#include <utility>

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_cell/klist.h"
/************************************************
 *  unit test of DensityMatrix constructor
 ***********************************************/

/**
 * This unit test construct a DensityMatrix object
 */

// test_size is the number of atoms in the unitcell
// modify test_size to test different size of unitcell
int test_size = 10;
int test_nw = 26;

class DMTest : public testing::Test
{
  protected:
    Parallel_Orbitals* paraV;
    int dsize;
    int my_rank = 0;
    UnitCell ucell;
    void SetUp() override
    {
#ifdef __MPI
        // MPI parallel settings
        MPI_Comm_size(MPI_COMM_WORLD, &dsize);
        MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
#endif

        // set up a unitcell, with one element and test_size atoms, each atom has test_nw orbitals
        ucell.ntype = 1;
        ucell.nat = test_size;
        ucell.atoms = new Atom[ucell.ntype];
        ucell.iat2it.resize(ucell.nat);
        ucell.iat2ia.resize(ucell.nat);
        ucell.atoms[0].tau.resize(ucell.nat);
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
            ucell.atoms[0].iw2l[iw] = 0;
            ucell.atoms[0].iw2m[iw] = 0;
            ucell.atoms[0].iw2n[iw] = 0;
        }
        ucell.set_iat2iwt(1);
        init_parav();
        // set paraV
        init_parav();
    }

    void TearDown()
    {
        delete paraV;
        delete[] ucell.atoms;
    }

#ifdef __MPI
    void init_parav()
    {
        int nb = 2;
        int global_row = test_size * test_nw;
        int global_col = test_size * test_nw;
        std::ofstream ofs_running;
        paraV = new Parallel_Orbitals();
        paraV->para_2d().init(global_row, global_col, nb, MPI_COMM_WORLD, false);
        paraV->set_atomic_trace(ucell.get_iat2iwt(), test_size, global_row);
    }
#else
    void init_parav()
    {
    }
#endif
};

TEST_F(DMTest, DmkElementCountUsesSizeT)
{
    // Issue #8342: the local block can exceed INT_MAX elements even when
    // nrloc() and ncloc() themselves fit in int.  Use a metadata-only serial
    // layout so the local product is above INT_MAX without allocating a
    // density matrix.
    const int nloc = 50000; // 50000 * 50000 = 2.5e9 > INT_MAX
    Parallel_Orbitals large_pv;
    large_pv.para_2d().set_serial(nloc, nloc);

    const std::size_t count = module_dm::dmk_element_count(&large_pv);
    const std::size_t expected = static_cast<std::size_t>(nloc) * static_cast<std::size_t>(nloc);
    EXPECT_EQ(count, expected);
    EXPECT_GT(count, static_cast<std::size_t>(std::numeric_limits<int>::max()));
}

TEST_F(DMTest, DmkIndexUsesSizeT)
{
    const std::size_t index = module_dm::dmk_index(200000, 100000, 377884);
    const std::size_t expected = static_cast<std::size_t>(100000) * 377884 + 200000;
    EXPECT_EQ(index, expected);
}

TEST(DensityMatrixStorage, AdoptSpinMajorBlocks)
{
    Parallel_Orbitals pv;
    pv.para_2d().set_serial(2, 2);
    const std::vector<ModuleBase::Vector3<double>> kvec = {{0, 0, 0}, {0.5, 0, 0}};
    using Complex = std::complex<double>;
    std::vector<std::vector<Complex>> blocks(4, std::vector<Complex>(4));
    blocks[3][2] = Complex(0.4, -0.2);
    const Complex* const first = blocks.front().data();
    const Complex* const last = blocks.back().data();
    module_dm::DensityMatrix<Complex, double> dm(&pv, 2, kvec, std::move(blocks));
    EXPECT_EQ(dm.get_dmk_nks(), 4);
    EXPECT_EQ(dm.get_dmk_ptr(0), first);
    EXPECT_EQ(dm.get_dmk_ptr(3), last);
    EXPECT_EQ(dm.get_dmk(2, 1, 0, 1), Complex(0.4, -0.2));
    EXPECT_FALSE(dm.is_dmr_ready());
}

TEST(DensityMatrixStorage, RejectInconsistentBlocks)
{
    Parallel_Orbitals pv;
    pv.para_2d().set_serial(2, 2);
    const std::vector<ModuleBase::Vector3<double>> kvec(1);
    using DM = module_dm::DensityMatrix<double, double>;
    std::vector<std::vector<double>> blocks(1, std::vector<double>(4));
    EXPECT_THROW(DM(&pv, 2, kvec, std::move(blocks)), std::invalid_argument);
    blocks[0].resize(3);
    EXPECT_THROW(DM(&pv, 1, kvec, std::move(blocks)), std::invalid_argument);
}

TEST_F(DMTest, DMConstructor_GammaOnly)
{
    // construct DM
    std::cout << "dim0: " << paraV->para_2d().nrproc() << "    dim1:" << paraV->para_2d().ncproc() << std::endl;
    std::cout << "nrow: " << paraV->para_2d().nrloc() << "    ncol:" << paraV->para_2d().ncloc() << std::endl;
    int nspin = 2;
    module_dm::DensityMatrix<double, double> DM(paraV, nspin);
    // compare
    EXPECT_EQ(DM.get_dmk_size(), nspin);
    EXPECT_EQ(DM.get_dmk_nrow(), paraV->para_2d().nrloc());
    EXPECT_EQ(DM.get_dmk_ncol(), paraV->para_2d().ncloc());
}

TEST_F(DMTest, DMConstructor_nspin1)
{
    // initalize a kvectors
    K_Vectors* kv = nullptr;
    int nks = 2;
    kv = new K_Vectors;
    kv->set_nks(nks);
    kv->kvec_d.resize(nks);
    kv->kvec_d[1].x = 0.5;
    // construct DM
    std::cout << "dim0: " << paraV->para_2d().nrproc() << "    dim1:" << paraV->para_2d().ncproc() << std::endl;
    std::cout << "nrow: " << paraV->para_2d().nrloc() << "    ncol:" << paraV->para_2d().ncloc() << std::endl;
    int nspin = 1;
    module_dm::DensityMatrix<double, double> DM(paraV, nspin, kv->kvec_d, nks);
    // compare
    EXPECT_EQ(DM.get_dmk_nks(), kv->get_nks());
    EXPECT_EQ(DM.get_dmk_nrow(), paraV->para_2d().nrloc());
    EXPECT_EQ(DM.get_dmk_ncol(), paraV->para_2d().ncloc());

    // set elements of DMK
    for (int is = 1; is <= nspin; is++)
    {
        for (int ik = 0; ik < kv->get_nks() / nspin; ik++)
        {
            for (int i = 0; i < paraV->para_2d().nrloc(); i++)
            {
                for (int j = 0; j < paraV->para_2d().ncloc(); j++)
                {
                    DM.set_dmk(is, ik, i, j, is + ik * i + j);
                }
            }
        }
    }
    // compare
    for (int is = 1; is <= nspin; is++)
    {
        for (int ik = 0; ik < kv->get_nks() / nspin; ik++)
        {
            for (int i = 0; i < paraV->para_2d().nrloc(); i++)
            {
                for (int j = 0; j < paraV->para_2d().ncloc(); j++)
                {
                    EXPECT_EQ(DM.get_dmk(is, ik, i, j), is + ik * i + j);
                }
            }
        }
    }
    // test for get_dmk_ptr
    for (int is = 1; is <= nspin; is++)
    {
        int ik_begin = (is - 1) * kv->get_nks() / nspin;
        for (int ik = 0; ik < kv->get_nks() / nspin; ik++)
        {
            double* ptr = DM.get_dmk_ptr(ik + ik_begin);
            for (int i = 0; i < paraV->para_2d().nrloc(); i++)
            {
                for (int j = 0; j < paraV->para_2d().ncloc(); j++)
                {
                    // Column-major storage of P(i,j).
                    EXPECT_EQ(ptr[j * paraV->para_2d().nrloc() + i], is + ik * i + j);
                }
            }
        }
    }
    // delete kv
    delete kv;
}

TEST_F(DMTest, DMConstructor_nspin2)
{
    // initalize a kvectors
    K_Vectors* kv = nullptr;
    int nspin = 2;
    int nks = 4; // since nspin = 2
    kv = new K_Vectors;
    kv->set_nks(nks);
    kv->kvec_d.resize(nks);
    kv->kvec_d[1].x = 0.5;
    kv->kvec_d[3].x = 0.5;
    // construct DM
    std::cout << "dim0: " << paraV->para_2d().nrproc() << "    dim1:" << paraV->para_2d().ncproc() << std::endl;
    std::cout << "nrow: " << paraV->para_2d().nrloc() << "    ncol:" << paraV->para_2d().ncloc() << std::endl;
    module_dm::DensityMatrix<double, double> DM(paraV, nspin, kv->kvec_d, kv->get_nks() / nspin);
    // compare
    EXPECT_EQ(DM.get_dmk_nks(), kv->get_nks());
    EXPECT_EQ(DM.get_dmk_nrow(), paraV->para_2d().nrloc());
    EXPECT_EQ(DM.get_dmk_ncol(), paraV->para_2d().ncloc());

    // set elements of DMK
    for (int is = 1; is <= nspin; is++)
    {
        for (int ik = 0; ik < kv->get_nks() / nspin; ik++)
        {
            for (int i = 0; i < paraV->para_2d().nrloc(); i++)
            {
                for (int j = 0; j < paraV->para_2d().ncloc(); j++)
                {
                    DM.set_dmk(is, ik, i, j, ik * i + j);
                }
            }
        }
    }
    // compare
    for (int ik = 0; ik < kv->get_nks() / nspin; ik++)
    {
        for (int i = 0; i < paraV->para_2d().nrloc(); i++)
        {
            for (int j = 0; j < paraV->para_2d().ncloc(); j++)
            {
                EXPECT_EQ(DM.get_dmk(1, ik, i, j), ik * i + j);
                EXPECT_EQ(DM.get_dmk(1, ik, i, j), DM.get_dmk(2, ik, i, j));
            }
        }
    }
    // test for get_dmk_ptr
    for (int is = 1; is <= nspin; is++)
    {
        int ik_begin = (is - 1) * kv->get_nks() / nspin;
        for (int ik = 0; ik < kv->get_nks() / nspin; ik++)
        {
            double* ptr = DM.get_dmk_ptr(ik + ik_begin);
            for (int i = 0; i < paraV->para_2d().nrloc(); i++)
            {
                for (int j = 0; j < paraV->para_2d().ncloc(); j++)
                {
                    // Column-major storage of P(i,j).
                    EXPECT_EQ(ptr[j * paraV->para_2d().nrloc() + i], ik * i + j);
                }
            }
        }
    }
    // delete kv
    delete kv;
}

int main(int argc, char** argv)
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
