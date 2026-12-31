// ============================================================
// This code is added by Mohan Chen on 2026-05-18.
// This code is currently in the design phase and has not been
// put into production yet. It may change in the future.
// Please use this code with caution. Only developers who know
// what they are doing should use this code.
// ============================================================

#include "esolver_dfpt_pw.h"

#include "source_base/global_variable.h"
#include "source_base/macros.h"
#include "source_base/parallel_cell.h"
#include "source_base/tool_quit.h"
#include "source_estate/module_charge/charge.h"
#include "source_io/module_parameter/parameter.h"
#include "source_pw/module_dfpt/dfpt_gs_extract.h"
#include "source_pw/module_dfpt/dfpt_pw.h"
#include "source_pw/module_dfpt/dfpt_symm.h"
#include "source_pw/module_dfpt/dfpt_validation.h"
#include "source_pw/module_dfpt/dfpt_write_dyn.h"

#include <complex>
#include <iostream>
#include <vector>

namespace ModuleESolver
{

ESolver_DFPT_PW::ESolver_DFPT_PW()
{
    this->classname = "ESolver_DFPT_PW";
    this->basisname = "PW";
}

ESolver_DFPT_PW::~ESolver_DFPT_PW() = default;

void ESolver_DFPT_PW::before_all_runners(BaseCell &basecell, const Input_para &inp)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    ModuleBase::TITLE("ESolver_DFPT_PW", "before_all_runners");

    const std::string output_directory = "OUT." + inp.suffix;
    const int output_rank = ModuleBase::world_comm_domain().rank();
    std::string error;
    if (!dfpt_session_.begin(output_directory, output_rank, &GlobalV::ofs_running, error))
    {
        dfpt_session_.mark_failed();
        ModuleBase::WARNING_QUIT("ESolver_DFPT_PW", error);
    }

#ifndef __LIBXC
    dfpt_session_.mark_failed();
    ModuleBase::WARNING_QUIT(
        "ESolver_DFPT_PW", "PW-DFPT requires Libxc for the analytic XC kernel. Rebuild ABACUS with -DENABLE_LIBXC=ON.");
#endif

    ESolver_KS_PW<std::complex<double>, base_device::DEVICE_CPU>::before_all_runners(ucell, inp);

    // capture the (possibly autoset) ground-state scalars once; inp aliases
    // the global input record and read_pseudo/ParamUpdater have run inside
    // the base call
    nspin_ = inp.nspin;
    nelec_ = inp.nelec;
    ecutwfc_ = inp.ecutwfc;
    dft_plus_u_ = inp.dft_plus_u;

    // static DFPT configuration from INPUT (explicit passing, rule 1); the
    // ground-state data wiring happens in init_dfpt after the SCF converges
    dfpt_.reset(new ModuleDFPT::DFPT_PW());
    dfpt_->set_qmesh(inp.dfpt_qmesh[0], inp.dfpt_qmesh[1], inp.dfpt_qmesh[2]);
    dfpt_->set_qfile(inp.dfpt_qfile);
    dfpt_->set_conv_thr(inp.dfpt_conv_thr);
    dfpt_->set_max_iter(inp.dfpt_max_iter);
    dfpt_->set_lin_conv_thr(inp.dfpt_lin_conv_thr);
    dfpt_->set_lin_max_iter(inp.dfpt_lin_max_iter);
    dfpt_->set_mix_beta(inp.dfpt_mix_beta);
    dfpt_->set_asr(inp.dfpt_asr);
    dfpt_->set_mix_type(inp.dfpt_mix_type);
    dfpt_->set_kerker_a2(inp.dfpt_kerker_a2);
    dfpt_->set_broyden_ndim(inp.dfpt_broyden_ndim);
    dfpt_->set_compute_q0(inp.dfpt_compute_q0);
    dfpt_->set_loto(inp.dfpt_loto);
}

void ESolver_DFPT_PW::runner(BaseCell &basecell, const int istep)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    ModuleBase::TITLE("ESolver_DFPT_PW", "runner");

    if (!gs_done_)
    {
        run_gs(ucell);
        gs_done_ = true;
    }

    if (dfpt_ != nullptr)
    {
        if (!dfpt_wired_)
        {
            init_dfpt(ucell);
            dfpt_wired_ = true;
        }
        const ModuleDFPT::DFPT_PW::ResponseResult response = dfpt_->run_report();
        if (!response.ok)
        {
            dfpt_session_.mark_failed();
            ModuleBase::WARNING_QUIT("DFPT_PW", response.message);
        }
    }

    run_post_process(ucell);
}

void ESolver_DFPT_PW::after_all_runners(BaseCell &basecell)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    ModuleBase::TITLE("ESolver_DFPT_PW", "after_all_runners");

    ESolver_KS_PW<std::complex<double>, base_device::DEVICE_CPU>::after_all_runners(ucell);
}

std::string ESolver_DFPT_PW::diag_policy(const int) const
{
    // Only the ground state uses the KS SCF loop.
    return "ksdft";
}

void ESolver_DFPT_PW::run_gs(UnitCell &ucell)
{
    ModuleBase::TITLE("ESolver_DFPT_PW", "run_gs");

    ESolver_KS_PW<std::complex<double>, base_device::DEVICE_CPU>::runner(ucell, 0);
    if (!this->conv_esolver)
    {
        dfpt_session_.mark_failed();
    }
    ModuleDFPT::validate_scf_convergence(this->conv_esolver);
}

void ESolver_DFPT_PW::init_dfpt(UnitCell &ucell)
{
    ModuleBase::TITLE("ESolver_DFPT_PW", "init_dfpt");

    if (nspin_ != 1)
    {
        ModuleBase::WARNING_QUIT("ESolver_DFPT_PW::init_dfpt", "DFPT currently supports nspin = 1 only");
    }
    if (this->pelec == nullptr || this->pelec->charge == nullptr || this->pelec->pot == nullptr ||
        this->stp.psi_cpu == nullptr || this->pw_rho == nullptr || this->pw_wfc == nullptr)
    {
        ModuleBase::WARNING_QUIT("ESolver_DFPT_PW::init_dfpt", "ground state is not ready");
    }
    if (this->pelec->charge->nrxx != this->pw_rho->nrxx)
    {
        ModuleBase::WARNING_QUIT("ESolver_DFPT_PW::init_dfpt", "charge is not on the rho grid (DFPT supports NCPP)");
    }

    // converged effective potential on the shared rho grid (row 0: nspin = 1)
    const ModuleBase::matrix &veff_smooth = this->pelec->pot->get_veff_smooth();
    const std::vector<double> veff_r = ModuleDFPT::extract_veff_smooth(veff_smooth, this->pw_rho->nrxx);

    // functional guard: the first-order XC kernel supports LDA/GGA only
    ModuleDFPT::validate_xc_functional(ucell);

    xc_kernel_ = ModuleDFPT::build_xc_kernel(*this->pelec->charge, *this->pw_rho);
    if (!xc_kernel_)
    {
        dfpt_session_.mark_failed();
        ModuleBase::WARNING_QUIT("ESolver_DFPT_PW", "Failed to build the DFPT XC kernel");
    }

    // ground-state XC potential on the rho grid, consumed by the nlcc
    // diagonal 2n+1 term when some species carries a core correction
    const std::vector<double> vxc_r =
        ModuleDFPT::build_nlcc_vxc(ucell, *this->pelec->charge, *this->pw_rho, this->inp_->gga_grad);

    const std::vector<ModuleBase::Vector3<double>> *full_kmesh = nullptr;
    if (this->kv.is_uniform_mp())
    {
        full_kmesh = &this->kv.kvec_c_full;
    }

    this->stp.sync_cpu();
    const int gs_full_mesh_count = static_cast<int>(this->kv.kvec_c_full.size());
    const int gs_representative_count = this->stp.psi_cpu->get_nk();
    const bool gs_tr_reduced = ModuleDFPT::has_gamma_tr_reduction(
        ModuleSymmetry::Symmetry::symm_flag, ucell.symm.nrotk, gs_full_mesh_count, gs_representative_count,
        this->kv.kstars);

    const int myrank = ModuleBase::world_comm_domain().rank();
    const Plus_U_Base *dftu = dft_plus_u_ ? this->dftu_.get() : nullptr;
    const ModuleDFPT::DFPT_PW_InitContext ctx{gs_tr_reduced, &ucell, this->stp.psi_cpu, this->pw_rho, this->pw_wfc,
        &this->sf, &veff_r, &this->pelec->wg, &this->pelec->ekb, xc_kernel_.get(), nelec_, ecutwfc_, dftu, myrank,
        &vxc_r, full_kmesh};
    dfpt_->init(ctx);
}

void ESolver_DFPT_PW::run_post_process(UnitCell &ucell)
{
    ModuleBase::TITLE("ESolver_DFPT_PW", "run_post_process");

    if (dfpt_ == nullptr)
    {
        return;
    }
    const ModuleDFPT::DFPT_PW::ResponseResult results = dfpt_->verify_response_qualification();
    if (!results.ok)
    {
        dfpt_session_.mark_failed();
        ModuleBase::WARNING_QUIT("DFPT_PW", results.message);
    }
    std::string error;
    if (!dfpt_session_.verify(error))
    {
        dfpt_session_.mark_failed();
        ModuleBase::WARNING_QUIT("ESolver_DFPT_PW", error);
    }

    // multi-q frequency report (one block per q of the list, plus the LO-TO
    // corrected Gamma block along the data-layer direction when enabled);
    // the tensor blocks below stay design-phase std::cout until the io
    // layer integration of the data-layer consolidation stage
    const int nq = dfpt_->get_nq();
    for (int q_idx = 0; q_idx < nq; ++q_idx)
    {
        std::cout << dfpt_->format_q_report(q_idx);
        if (q_idx == 0)
        {
            std::cout << dfpt_->format_loto_report();
        }
    }
    const ModuleBase::matrix &eps = dfpt_->get_dielectric_tensor();
    if (eps.nr == 3 && eps.nc == 3)
    {
        std::cout << " DFPT dielectric tensor (epsilon_inf):" << std::endl;
        for (int a = 0; a < eps.nr; ++a)
        {
            std::cout << "   ";
            for (int b = 0; b < eps.nc; ++b)
            {
                std::cout << eps(a, b) << " ";
            }
            std::cout << std::endl;
        }
    }
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        const ModuleBase::matrix &zstar = dfpt_->get_born_charges(iat);
        if (zstar.nr != 3 || zstar.nc != 3)
        {
            continue;
        }
        std::cout << " DFPT Born effective charge atom " << iat << ":" << std::endl;
        for (int a = 0; a < zstar.nr; ++a)
        {
            std::cout << "   ";
            for (int b = 0; b < zstar.nc; ++b)
            {
                std::cout << zstar(a, b) << " ";
            }
            std::cout << std::endl;
        }
    }

    if (this->inp_->dfpt_out_dyn)
    {
        const std::string out_dir = dfpt_session_.staging_directory();
        const bool written = ModuleDFPT::DFPT_Write_Dyn(
            ucell, dfpt_->get_data(), nq, out_dir, dfpt_->get_myrank(), dfpt_session_.running_log());
        if (!written)
        {
            error = "DFPT dynamical-matrix staging failed";
            dfpt_session_.mark_failed();
            ModuleBase::WARNING_QUIT("ESolver_DFPT_PW", error);
        }
    }
    if (!dfpt_session_.commit(nq, this->inp_->dfpt_out_dyn, error))
    {
        dfpt_session_.mark_failed();
        ModuleBase::WARNING_QUIT("ESolver_DFPT_PW", error);
    }
}

} // namespace ModuleESolver
