#include "deepks_pair_exx.h"

#if defined(__EXX) && defined(__MLALGO)
#include "source_base/formatter.h"
#include "source_base/tool_quit.h"
#include "source_base/vector3.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include "source_lcao/module_operator_lcao/op_exx_lcao.h"
#include "source_lcao/module_ri/exx_lri_interface.h"
#include "source_lcao/module_ri/lri_cv_tools.h"
#include "source_lcao/module_ri/ri_2d_comm.h"

#include <cmath>

namespace DeePKS_domain
{
template <typename TK>
void PairExx<TK>::init(
    const std::string &functional,
    const Input_para &inp,
    const Exx_Info &active_info,
    const Exx_NAO<TK> &active_exx,
    const UnitCell &ucell,
    const K_Vectors &kv)
{
    if (!xc_uses_exact_exchange(functional))
    {
        return;
    }
    xc_parameters_ = XC_Functional::get_runtime_parameters();
    const std::string active = FmtCore::lower(inp.dft_functional);
    if (functional == active)
    {
        info = active_info;
        geometry_source_ = &active_exx;
    }
    else
    {
        Input_para side_input = inp;
        side_input.dft_functional = functional;
        const ExxFunctionalDefaults defaults = exx_functional_defaults(functional, inp.basis_type);
        side_input.exx_fock_alpha = defaults.fock_alpha;
        side_input.exx_erfc_alpha = defaults.erfc_alpha;
        side_input.exx_erfc_omega = defaults.erfc_omega;
        side_input.exx_ccp_rmesh_times = defaults.radial_extent;
        side_input.exx_singularity_correction = defaults.singularity_correction;
        init_exx_info(info, side_input);
        xc_parameters_.exx_fock_alpha = defaults.fock_alpha;
        xc_parameters_.exx_erfc_alpha = defaults.erfc_alpha;
    }
    if (!kv.is_uniform_mp())
    {
        ModuleBase::WARNING_QUIT("PairExx", "EXX pair labels require a uniform Gamma or MP mesh in KPT.");
    }
    // H(R) needs the image phase when exp(-2 pi i k0.N) differs from 1.
    const ModuleBase::Vector3<double> &k0 = kv.kvec_d.at(0);
    bool shifted = false;
    for (int d = 0; d < 3; ++d)
    {
        const double cycles = k0[d] * kv.nmp[d];
        if (std::abs(std::remainder(cycles, 0.5)) > ModuleBase::epsilon)
        {
            ModuleBase::WARNING_QUIT("PairExx", "EXX pair labels require a time-reversal invariant k mesh.");
        }
        shifted = shifted || std::abs(std::remainder(cycles, 1.0)) > ModuleBase::epsilon;
    }
    if (shifted || inp.deepks_grad || inp.deepks_v_delta < 0)
    {
        if (inp.cal_force || inp.cal_stress)
        {
            derivatives_.init(ucell, info);
        }
        info.info_ri.unfold_hybrid_images = true;
        info.info_ri.exx_symmetry_realspace = false;
    }
    evaluator.init(ucell, info);
}

template <typename TK>
void PairExx<TK>::set_xc_parameters() const
{
    if (info.info_global.cal_exx)
    {
        XC_Functional::set_hybrid_alpha(info.info_global.hybrid_alpha);
        XC_Functional::set_hse_omega(info.info_global.hse_omega);
        XC_Functional::set_runtime_parameters(xc_parameters_);
    }
}

template <typename TK>
void PairExx<TK>::prepare_exx_geometry(
    const UnitCell &ucell,
    const K_Vectors &kv,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Input_para &inp)
{
    const bool use_gpu = inp.device_exx == "gpu";
#ifdef __CUDA
    const bool use_gpu_tables = inp.device == "gpu";
#else
    const bool use_gpu_tables = false;
#endif
    for (Exx_NAO<TK> *exx : {&evaluator, &derivatives_})
    {
        if (exx->exd)
        {
            const Exx_LRI_Interface<TK, double> *source = geometry_source_ ? geometry_source_->exd.get() : nullptr;
            exx->exd->prepare_exx_geometry(source, ucell, kv, orb, pv.para_2d(), use_gpu, use_gpu_tables);
        }
        else if (exx->exc)
        {
            const Exx_LRI_Interface<TK, std::complex<double>> *source =
                geometry_source_ ? geometry_source_->exc.get() : nullptr;
            exx->exc->prepare_exx_geometry(source, ucell, kv, orb, pv.para_2d(), use_gpu, use_gpu_tables);
        }
    }
}

template <typename TK>
double PairExx<TK>::evaluate(
    const module_dm::DensityMatrix<TK, double> &dm,
    const UnitCell &ucell,
    const K_Vectors &kv,
    const Parallel_Orbitals &pv,
    const int nspin,
    hamilt::HContainer<double> &hr)
{
    const double alpha = info.info_global.hybrid_alpha;
    const int npol = ucell.get_npol();
    if (evaluator.exd)
    {
        evaluator.exd->cal_exx_fixed_density(dm, ucell, kv, pv, nspin);
        const std::vector<LRI_CV_Tools::TLRI<double>> &hexx = evaluator.exd->get_Hexxs();
        hamilt::reallocate_hcontainer(hexx, &hr);
        RI_2D_Comm::add_HexxR(0, alpha, hexx, pv, npol, hr, nullptr);
        return alpha * evaluator.exd->get_Eexx();
    }
    if (evaluator.exc)
    {
        evaluator.exc->cal_exx_fixed_density(dm, ucell, kv, pv, nspin);
        const std::vector<LRI_CV_Tools::TLRI<std::complex<double>>> &hexx = evaluator.exc->get_Hexxs();
        hamilt::reallocate_hcontainer(hexx, &hr);
        RI_2D_Comm::add_HexxR(0, alpha, hexx, pv, npol, hr, nullptr);
        return alpha * evaluator.exc->get_Eexx();
    }
    return 0.0;
}

template <typename TK>
Exx_NAO<TK> &PairExx<TK>::prepare_force_stress(
    const module_dm::DensityMatrix<TK, double> &dm,
    const UnitCell &ucell,
    const K_Vectors &kv,
    const Parallel_Orbitals &pv,
    const int nspin)
{
    if (derivatives_.exd)
    {
        derivatives_.exd->cal_exx_fixed_density(dm, ucell, kv, pv, nspin);
    }
    else if (derivatives_.exc)
    {
        derivatives_.exc->cal_exx_fixed_density(dm, ucell, kv, pv, nspin);
    }
    else
    {
        return evaluator;
    }
    return derivatives_;
}

template class PairExx<double>;
template class PairExx<std::complex<double>>;
} // namespace DeePKS_domain
#endif
