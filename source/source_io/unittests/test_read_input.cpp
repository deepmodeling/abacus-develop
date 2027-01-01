#include "source_base/parallel_global.h"
#include "source_io/module_parameter/read_input.h"

#include <cstdio>
#include <cstdlib>
#include <mpi.h>
#include <string>

int main(int argc, char** argv)
{
    if (argc != 2)
    {
        return 2;
    }
    int process_count = 1;
    int thread_count = 1;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, process_count, thread_count, rank);
    // A rank-local exit() would block here while peers wait in a broadcast.
    // MPI_Abort bypasses atexit and terminates the job.
    std::atexit([] { MPI_Finalize(); });

    const std::string filename = argv[1];
    ModuleIO::ReadInput reader(rank);
    reader.check_ntype_flag = false;
    Parameter input;
    input.set_pal_param(rank, process_count, thread_count);
    reader.read_parameters(input, filename);
    std::printf("Rank %d finished reading INPUT\n", rank);
    if (input.inp.suffix == "force_bcast")
    {
        std::printf("Required defaults received: %d %d %s %d\n", input.inp.cal_force, input.inp.cal_stress,
                    input.mdp.md_pcouple.c_str(), input.inp.of_hold_rho0);
    }
    if (input.inp.suffix == "dftu_dc_bcast")
    {
        std::printf("DFTU DC received: %s %.17g\n", input.inp.dftu_dc.c_str(), input.inp.dftu_alpha);
    }
    if (input.inp.suffix == "stage_bcast")
    {
        std::printf("Staged values received: %s %d %.17g %d %d\n", input.inp.device.c_str(),
                    input.inp.diago_proc, input.mdp.md_plast, input.inp.scf_nmax, input.inp.out_freq_elec);
    }
    return 0;
}
