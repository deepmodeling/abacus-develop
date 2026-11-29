#include "force_pw.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_cell/ionic_state.h"
#include "source_pw/module_pwdft/fs_nonlocal_tools.h"

#ifdef _OPENMP
#include <omp.h>
#endif

template <typename FPTYPE, typename Device>
void Forces<FPTYPE, Device>::cal_force_nl(
    const hamilt::NLOrbData<FPTYPE, Device> *nl_orbs,
    ModuleBase::matrix &forcenl,
    const ModuleBase::Vector3<double> &nonlocal_a,
    const std::vector<ModuleBase::Vector3<double>> &ion_vel,
    const ModuleBase::matrix &wg,
    const ModuleBase::matrix &ekb,
    const K_Vectors *p_kv,
    const ModulePW::PW_Basis_K *wfc_basis,
    const Structure_Factor *p_sf,
    const pseudopot_cell_vnl &nlpp,
    const UnitCell &ucell_in,
    const psi::Psi<std::complex<FPTYPE>, Device> *psi_in)
{
    ModuleBase::TITLE("Forces", "cal_force_nl");
    if (nlpp.nkb == 0 || psi_in == nullptr || wfc_basis == nullptr)
    {
        return;
    }
    ModuleBase::timer::start("Forces", "cal_force_nl");

    // allocate memory for the force
    FPTYPE *force = nullptr;
    resmem_var_op()(force, ucell_in.nat * 3);
    base_device::memory::set_memory_op<FPTYPE, Device>()(force, 0.0, ucell_in.nat * 3);

    hamilt::FS_Nonlocal_tools<FPTYPE, Device> nl_tools(&nlpp, &ucell_in, p_kv, wfc_basis, p_sf, wg, &ekb);

    const int nks = wfc_basis->nks;
    const int max_nbands = wg.nc;
    const int cols = psi_in->get_nbands() * psi_in->get_npol();

    // PW RT-TDDFT can share endpoint overlaps already reduced over the plane-wave pool.
    const bool reuse = nl_orbs != nullptr;
    if (reuse && !nl_orbs->matches(ucell_in, nonlocal_a, ion_vel, nks, wfc_basis->npwk_max, cols, nlpp.nkb, 0))
    {
        ModuleBase::WARNING_QUIT("Forces::cal_force_nl", "Shared products belong to another force sample.");
    }

    for (int ik = 0; ik < nks; ik++) // loop k points
    {
        // skip zero weights to speed up
        int nbands_occ = wg.nc;
        while (wg(ik, nbands_occ - 1) == 0.0)
        {
            nbands_occ--;
            if (nbands_occ == 0)
            {
                break;
            }
        }
        const int npm = nbands_occ;

        // RT-TDDFT evaluates the position force at fixed nuclear velocities; non-RT callers supply empty velocities.
        if (reuse)
        {
            const std::complex<FPTYPE> *beta = nl_orbs->beta(ik);
            const std::complex<FPTYPE> *proj = nl_orbs->proj(ik);
            nl_tools.load_orbs(ik, nl_orbs->cols(), nl_orbs->ld(), beta, proj);
        }
        else
        {
            nl_tools.cal_vkb(ik, max_nbands, nonlocal_a, ion_vel);
            nl_tools.cal_becp(ik, npm, &psi_in[0](ik, 0, 0));
            nl_tools.reduce_pool_becp(max_nbands);
        }

        for (int ipol = 0; ipol < 3; ipol++)
        {
            nl_tools.cal_vkb_deri_f(ik, max_nbands, ipol);
            // calculate dbecp = <psi|\nabla beta> for all beta functions
            nl_tools.cal_dbecp_f(ik, max_nbands, npm, ipol, &psi_in[0](ik, 0, 0));
            nl_tools.revert_vkb(ik, ipol);
        }

        // calculate the force_i = \sum_{n,k}f_{nk}\sum_I \sum_{lm,l'm'}D_{l,l'}^{I} becp * dbecp_i
        nl_tools.cal_force(ik, max_nbands, npm, true, force);
    } // end ik

    syncmem_var_d2h_op()(forcenl.c, force, forcenl.nr * forcenl.nc);
    delmem_var_op()(force);
    // sum up forcenl from all processors
    Parallel_Reduce::reduce_all(forcenl.c, forcenl.nr * forcenl.nc);

    ModuleBase::timer::end("Forces", "cal_force_nl");
}

template class Forces<double, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class Forces<double, base_device::DEVICE_GPU>;
#endif
