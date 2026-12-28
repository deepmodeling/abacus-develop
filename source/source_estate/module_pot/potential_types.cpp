#include "h_hartree_pw.h"
#include "efield.h"
#include "gatefield.h"
#include "pot_local.h"
#include "pot_mt.h"
#include "pot_periodic_dipole.h"
#include "pot_pcc.h"
#include "pot_sccs.h"
#include "pot_sep.h"
#include "pot_surchem.h"
#include "pot_xc.h"
#include "potential_new.h"
#include "source_base/global_function.h"
#include "source_base/global_variable.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_io/module_parameter/parameter.h"
#include "h_tddft_pw.h"
#ifdef __MLALGO
#include "pot_ml_exx.h"
#endif

namespace elecstate
{
PotBase* Potential::make_sccs_pot(const Input_para& input, const SccsResume& resume)
{
    ModuleSccs::SccsConfig config;
    ModuleSccs::PolarizationSolverParameters solver;
    sccs_cfg_input(input, config, solver);
    if (this->ucell_ != nullptr)
    {
        const std::string structure_warning = check_sccs_cell(config, *this->ucell_);
        if (!structure_warning.empty())
        {
            ModuleBase::WARNING("Potential::make_sccs_pot", structure_warning);
        }
        const std::string charge_warning = check_charge(config, *this->ucell_, input.nelec);
        if (!charge_warning.empty())
        {
            ModuleBase::WARNING("Potential::make_sccs_pot", charge_warning);
        }
    }
    return new PotSccs(this->rho_basis_, config, solver, input.nelec, resume);
}

PotBase* Potential::get_pot_type(const std::string& pot_type, const Input_para& input, const SccsResume& resume)
{
    ModuleBase::TITLE("Potential", "get_pot_type");
    if (pot_type == "local")
    {
        return new PotLocal(this->vloc_, &(this->structure_factors_->strucFac), this->rho_basis_, this->vl_of_0);
    }
    else if (pot_type == "hartree")
    {
        return new PotHartree(this->rho_basis_);
    }
    else if (pot_type == "xc")
    {
        const bool xc_gpu = input.device_xc == "gpu";
        return new PotXC(PARAM.globalv.domag, PARAM.globalv.domag_z, input.gga_grad, xc_gpu,
                         this->rho_basis_, this->etxc_, this->vtxc_, &(this->vofk_eff));
    }
    else if (pot_type == "pcc" || pot_type == "pcc_2d")
    {
        const double electron_count = input.nelec;
        if (pot_type == "pcc")
        {
            return new PotPcc(this->rho_basis_, electron_count);
        }
        const int open_axis = input.isolated_2d_axis;
        return new PotPcc(this->rho_basis_, PotPcc::Dimension::slab, open_axis, electron_count);
    }
    else if (pot_type == "mt_0d" || pot_type == "mt_2d")
    {
        const PotMt::Dimension dimension = pot_type == "mt_0d" ? PotMt::Dimension::molecule : PotMt::Dimension::slab;
        const PotMt::Density density = input.basis_type == "lcao" ? PotMt::Density::localized : PotMt::Density::affine;
        return new PotMt(this->rho_basis_, dimension, input.isolated_2d_axis, density);
    }
    else if (pot_type == "sccs")
    {
        return this->make_sccs_pot(input, resume);
    }
    else if (pot_type == "surchem")
    {
        return new PotSurChem(this->rho_basis_, this->structure_factors_, this->v_eff_fixed.data(), this->solvent_);
    }
    else if (pot_type == "efield")
    {
        return new PotEfield(this->rho_basis_, this->ucell_, this->solvent_, input.dip_cor_flag);
    }
    else if (pot_type == "gatefield")
    {
        return new PotGate(this->rho_basis_, this->ucell_);
    }
    else if (pot_type == "tddft")
    {
        // The RT-TDDFT ESolver injects this manager before potential
        // registration so the potential does not own a separate time counter.
        if (input.td_stype == 3)
        {
            if (!this->td_field_manager_)
            {
                ModuleBase::WARNING_QUIT("Potential::get_pot_type", "Periodic dipole sources require a field manager.");
            }
            if (!dipole_grid_)
            {
                dipole_grid_ = std::make_shared<PeriodicDipoleGrid>(*rho_basis_, *ucell_, *td_field_manager_);
            }
            return new PotPeriodicDipole(*ucell_, dipole_grid_, td_field_manager_);
        }
        return new H_TDDFT_pw(this->rho_basis_, this->ucell_, this->td_field_manager_);
    }
#ifdef __MLALGO
    else if (pot_type == "ml_exx")
    {
        return new PotML_EXX(this->rho_basis_, this->ucell_);
    }
#endif
    else if (pot_type == "dfthalf")
    {
        return new PotSep(this->rho_basis_, *this->vsep_r_);
    }
    else
    {
        ModuleBase::WARNING_QUIT("Potential::get_pot_type", "Please input correct component of potential!");
        __builtin_unreachable();
    }
}

} // namespace elecstate
