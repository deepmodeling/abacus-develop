#ifndef READ_WFC_NAO_FIXTURE_H
#define READ_WFC_NAO_FIXTURE_H

#include "source_base/global_function.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/module_parallel/para_world.h"
#include "source_base/parallel_common.h"
#include "source_base/vector3.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "gtest/gtest.h"

#include <cstdio>
#include <fstream>
#include <random>
#include <string>
#include <vector>

// Domain-aware barrier wrapper (no direct MPI calls in tests); no-op in serial builds.
inline void world_barrier()
{
#ifdef __MPI
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("test_read_wfc_nao", MPI_COMM_WORLD);
    Parallel::barrier(world);
#endif
}

class ReadWfcNaoTest : public ::testing::Test
{
  protected:
    int my_rank = 0;
    int nproc = 1;
    std::string binary_test_dir;
    const std::vector<ModuleBase::Vector3<double>> no_kpoints;
    const bool strict_kvec = true;

    void SetUp() override
    {
#ifdef __MPI
        const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("test_read_wfc_nao", MPI_COMM_WORLD);
        my_rank = world.rank();
        nproc = world.size();
#endif
        if (my_rank == 0)
        {
            std::random_device random;
            const unsigned int nonce = random();
            binary_test_dir = testing::TempDir() + "read_wfc_nao_" + std::to_string(nonce) + "/";
        }
#ifdef __MPI
        Parallel_Common::bcast_string(binary_test_dir);
#endif
        ModuleBase::GlobalFunc::MAKE_DIR(binary_test_dir);
        world_barrier();
    }

    void TearDown() override
    {
        world_barrier();
        if (my_rank == 0)
        {
            std::remove((binary_test_dir + "wf_nao.dat").c_str());
            std::remove((binary_test_dir + "wf_nao.txt").c_str());
            std::remove((binary_test_dir + "wfk1_nao.dat").c_str());
            std::remove(binary_test_dir.substr(0, binary_test_dir.size() - 1).c_str());
        }
        world_barrier();
    }

    void initialize_parallel_orbitals(Parallel_Orbitals &para, const int nlocal, const int nbands)
    {
#ifdef __MPI
        std::ofstream ofs_running;
        std::ofstream ofs_warning;
        para.para_2d().init(nlocal, nlocal, 1, MPI_COMM_WORLD, false);
        para.set_wfc_and_mo_sizes(nbands, ofs_running, ofs_warning);
        para.set_wfc_and_mo_layouts(nlocal, nbands);
#else
        para.para_2d().set_serial(nlocal, nlocal);
        para.nrow_bands = nlocal;
        para.ncol_bands = nbands;
#endif
    }
};

#endif
