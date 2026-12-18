#include "source_io/module_parameter/parameter.h"

#ifdef __MLALGO

#include "deepks_orbital.h"
#include "source_base/global_function.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_title.h"
#include "source_base/timer.h"

template <typename TK, typename TH>
void DeePKS_domain::cal_o_delta(const std::vector<TH>& dm_hl,
                                const std::vector<std::vector<TK>>& h_delta,
                                ModuleBase::matrix& o_delta,
                                const Parallel_Orbitals& pv,
                                const int nks,
                                const int nspin)
{
    ModuleBase::TITLE("DeePKS_domain", "cal_o_delta");
    ModuleBase::timer::start("DeePKS_domain", "cal_o_delta");

    // Use the same potential layout as DeePKS::contributeHk. The DMK buffer is always column-major.
    const bool column_major = ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(PARAM.inp.ks_solver);
    for (int ik = 0; ik < nks / nspin; ik++)
    {
        TK o_delta_tmp = TK(0.0);
        for (int i = 0; i < PARAM.globalv.nlocal; ++i)
        {
            for (int j = 0; j < PARAM.globalv.nlocal; ++j)
            {
                const int mu = pv.para_2d().irloc(j);
                const int nu = pv.para_2d().icloc(i);

                if (mu >= 0 && nu >= 0)
                {
                    const int iic = column_major ? mu + nu * pv.para_2d().nrloc()
                                                 : mu * pv.para_2d().ncloc() + nu;
                    for (int is = 0; is < nspin; is++)
                    {
                        const int iks = ik + is * nks / nspin;
                        const std::complex<double> term = std::conj(dm_hl[iks](nu, mu)) * h_delta[ik][iic];
                        o_delta_tmp += term.real();
                    }
                }
            }
        }
        Parallel_Reduce::reduce_all(o_delta_tmp);

        const double* o_delta_ptr = reinterpret_cast<const double*>(&o_delta_tmp);
        o_delta(ik, 0) = o_delta_ptr[0]; // real part in complex case
    }
    ModuleBase::timer::end("DeePKS_domain", "cal_o_delta");
    return;
}

template void DeePKS_domain::cal_o_delta<double, ModuleBase::matrix>(const std::vector<ModuleBase::matrix>& dm_hl,
                                                                     const std::vector<std::vector<double>>& h_delta,
                                                                     ModuleBase::matrix& o_delta,
                                                                     const Parallel_Orbitals& pv,
                                                                     const int nks,
                                                                     const int nspin);

template void DeePKS_domain::cal_o_delta<std::complex<double>, ModuleBase::ComplexMatrix>(
    const std::vector<ModuleBase::ComplexMatrix>& dm_hl,
    const std::vector<std::vector<std::complex<double>>>& h_delta,
    ModuleBase::matrix& o_delta,
    const Parallel_Orbitals& pv,
    const int nks,
    const int nspin);

#endif
