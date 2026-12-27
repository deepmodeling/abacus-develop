#include "source_esolver/esolver_dfpt_pw.h"

#include "source_cell/unitcell.h"
#include "source_io/module_parameter/input_parameter.h"

#include <gtest/gtest.h>
#ifndef __LIBXC
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#ifdef __MPI
#include "source_base/parallel_global.h"
#endif
#endif

namespace
{
class DfptGroundState : public ModuleESolver::ESolver_DFPT_PW
{
  public:
    double next_diag_thr(const Input_para &scf_params, const double prev_drho)
    {
        inp_ = &scf_params;
        diag_ethr = scf_params.pw_diag_thr;
        drho = prev_drho;
        UnitCell cell;
        const int ionic_step = 0;
        const int second_iter = 2;
        ESolver_KS::iter_init(cell, ionic_step, second_iter);
        return diag_ethr;
    }
};

TEST(DfptGroundState, AdaptiveDiag)
{
    Input_para scf_params;
    scf_params.esolver_type = "dfpt";
    scf_params.basis_type = "pw";
    scf_params.nelec = 8.0;
    scf_params.pw_diag_thr = 1.0e-2;
    const double prev_drho = 8.0e-4;
    DfptGroundState ground_state;
    const double diag_thr = ground_state.next_diag_thr(scf_params, prev_drho);
    EXPECT_DOUBLE_EQ(1.0e-5, diag_thr);
    EXPECT_EQ("dfpt", scf_params.esolver_type);
}

#ifndef __LIBXC
void start_dfpt(const std::string &suffix)
{
#ifdef __MPI
    // The production entry queries the world rank. Only the child uses MPI.
    const int argc = 0;
    int world_size = 1;
    int threads = 1;
    int world_rank = 0;
    Parallel_Global::read_pal_param(argc, nullptr, world_size, threads, world_rank);
    // Initialization stops before the driver creates any subcommunicators.
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
    std::atexit(Parallel_Global::finalize_mpi);
#endif
    std::streambuf *diagnostics = std::cerr.rdbuf();
    std::cout.rdbuf(diagnostics);
    UnitCell cell;
    Input_para scf_params;
    scf_params.suffix = suffix;
    ModuleESolver::ESolver_DFPT_PW solver;
    solver.before_all_runners(cell, scf_params);
}

TEST(DfptGroundState, RequiresLibxc)
{
    char scratch[] = "OUT.dfpt-xc-XXXXXX";
    ASSERT_NE(nullptr, mkdtemp(scratch));
    const std::string output_dir = scratch;
    const std::string prefix = "OUT.";
    const std::string suffix = output_dir.substr(prefix.size());
    ::testing::FLAGS_gtest_death_test_style = "fast";
    EXPECT_EXIT(start_dfpt(suffix), ::testing::ExitedWithCode(1), "PW-DFPT requires Libxc.*-DENABLE_LIBXC=ON");

    const std::string status_path = output_dir + "/dfpt.status";
    std::ifstream status(status_path);
    std::string header;
    std::string run_key;
    std::string state_key;
    std::string count_key;
    std::string run_id;
    std::string state;
    int products = -1;
    std::getline(status, header);
    status >> run_key >> run_id >> state_key >> state >> count_key >> products;
    EXPECT_EQ("run_id", run_key);
    EXPECT_EQ("state", state_key);
    EXPECT_EQ("product_count", count_key);
    EXPECT_EQ("Failed", state);
    EXPECT_EQ(0, products);
    status.close();

    const std::string run_dir = output_dir + "/" + run_id;
    const std::string staging_dir = run_dir + "/products";
    EXPECT_EQ(0, std::remove(staging_dir.c_str()));
    EXPECT_EQ(0, std::remove(run_dir.c_str()));
    EXPECT_EQ(0, std::remove(status_path.c_str()));
    EXPECT_EQ(0, std::remove(output_dir.c_str()));
}
#endif
} // namespace
