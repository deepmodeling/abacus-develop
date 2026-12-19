#include "force_rt_moving.h"

#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "td_moving_gauge.h"

#include <cmath>

namespace module_rt
{

void cal_foverlap_moving(ModuleBase::matrix& foverlap,
                         const module_dm::DensityMatrix<std::complex<double>, double>& dm,
                         hamilt::Hamilt<std::complex<double>>& hamiltonian,
                         const K_Vectors& kv,
                         const UnitCell& ucell,
                         const TD_info& td_info)
{
    const TD_MovingGauge& moving = *td_info.moving_gauge();
    const TD_MovingGauge::HybridPhase phase{td_info.endpoint_A(), td_info.get_phase_hybrid()};
    const TD_MovingGauge::HybridPhase* hybrid = td_info.field().gauge() == 2 ? &phase : nullptr;
    ModuleBase::matrix dynamic(ucell.nat, 3);
    for (int ik = 0; ik < kv.get_nks(); ++ik)
    {
        hamiltonian.updateHk(ik);
        hamilt::MatrixBlock<std::complex<double>> hk;
        hamilt::MatrixBlock<std::complex<double>> sk;
        hamiltonian.matrix(hk, sk);
        const std::complex<double>* dmk = dm.get_dmk_ptr(ik);
        moving.add_force_k(ucell, kv.kvec_d[ik], td_info.layout(), sk.p, dmk, hybrid, dynamic);
    }

    // The ordinary and hybrid overlap forces have already been reduced.
    // Only the BB and C contributions still need a global sum.
    Parallel_Reduce::reduce_all(dynamic.c, dynamic.nr * dynamic.nc);
    for (int i = 0; i < dynamic.nr * dynamic.nc; ++i)
    {
        if (!std::isfinite(dynamic.c[i]))
        {
            ModuleBase::WARNING_QUIT("cal_foverlap_moving", "Non-finite moving-basis force.");
        }
    }
    foverlap += dynamic;
}

void cal_foverlap_moving(ModuleBase::matrix&,
                         const module_dm::DensityMatrix<double, double>&,
                         hamilt::Hamilt<double>&,
                         const K_Vectors&,
                         const UnitCell&,
                         const TD_info&)
{
    ModuleBase::WARNING_QUIT("cal_foverlap_moving", "Moving-basis forces require complex DMK.");
}

} // namespace module_rt
