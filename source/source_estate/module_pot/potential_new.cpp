#include "potential_new.h"
#include "pot_sccs.h"
#include "sol_grid_field.h"

#include "pot_ml_exx.h"
#include "source_base/constants.h"
#include "source_base/global_function.h"
#include "source_base/global_variable.h"
#include "source_base/memory_recorder.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_parameter/parameter.h"

#include <cmath>
#include <map>

namespace elecstate
{
Potential::Potential(const ModulePW::PW_Basis* rho_basis_in,
                     const ModulePW::PW_Basis* rho_basis_smooth_in,
                     const UnitCell* ucell_in,
                     const ModuleBase::matrix* vloc_in,
                     Structure_Factor* structure_factors_in,
                     surchem* solvent_in,
                     double* etxc_in,
                     double* vtxc_in,
                     const std::vector<double>* vsep_r_in)
    : ucell_(ucell_in), vloc_(vloc_in), structure_factors_(structure_factors_in), solvent_(solvent_in), vsep_r_(vsep_r_in),
      etxc_(etxc_in), vtxc_(vtxc_in)
{
    this->rho_basis_ = rho_basis_in;
    this->rho_basis_smooth_ = rho_basis_smooth_in;
    this->fixed_mode = true;
    this->dynamic_mode = true;
    this->use_gpu_ = (PARAM.inp.basis_type == "pw" && PARAM.inp.device == "gpu");

    // allocate memory for Potential.
    this->allocate();
}

Potential::~Potential()
{
    if (this->components.size() > 0)
    {
        for (elecstate::PotBase* comp: this->components)
        {
            delete comp;
        }
        this->components.clear();
    }
    if (use_gpu_)
    {
        delmem_sd_op()(s_veff_smooth);
        delmem_sd_op()(s_vofk_smooth);
        delmem_dd_op()(d_veff_smooth);
        delmem_dd_op()(d_vofk_smooth);
    }
    else
    {
        delmem_sh_op()(s_veff_smooth);
        delmem_sh_op()(s_vofk_smooth);
    }
}

void Potential::pot_register(const std::vector<std::string>& components_list)
{
    this->pot_register(components_list, PARAM.inp);
}

void Potential::pot_register(const std::vector<std::string>& components_list, const Input_para& input)
{
    ModuleBase::TITLE("Potential", "pot_register");
    // The SCCS activation and warm start of an earlier ionic step, taken
    // before the old components are deleted.
    const SccsResume resume = this->get_resume();
    // delete old components first.
    if (this->components.size() > 0)
    {
        for (elecstate::PotBase* comp: this->components)
        {
            delete comp;
        }
        this->components.clear();
    }

    // register components
    //---------------------------
    // mapping for register
    //---------------------------
    for (std::string comp: components_list)
    {
        PotBase* tmp = this->get_pot_type(comp, input, resume);
        this->components.push_back(tmp);
    }

    // after register, reset fixed_done to false
    this->fixed_done = false;

    return;
}

void Potential::allocate()
{
    ModuleBase::TITLE("Potential", "allocate");

    const int nspin = PARAM.inp.nspin;
    assert(nspin == 1 || nspin == 2 || nspin == 4);

    const int nrxx = this->rho_basis_->nrxx;
    const int nrxx_smooth = this->rho_basis_smooth_->nrxx;

    if (nrxx == 0)
    {
        return;
    }
    if (nrxx_smooth == 0)
    {
        return;
    }

    this->v_eff_fixed.resize(nrxx);
    ModuleBase::Memory::record("Pot::veff_fix", sizeof(double) * nrxx);

    this->v_eff.create(nspin, nrxx);
    ModuleBase::Memory::record("Pot::veff", sizeof(double) * nspin * nrxx);

    this->veff_smooth.create(nspin, nrxx_smooth);
    ModuleBase::Memory::record("Pot::veff_smooth", sizeof(double) * nspin * nrxx_smooth);

    if (XC_Functional::get_ked_flag())
    {
        this->vofk_eff.create(nspin, nrxx);
        ModuleBase::Memory::record("Pot::vofk", sizeof(double) * nspin * nrxx);

        this->vofk_smooth.create(nspin, nrxx_smooth);
        ModuleBase::Memory::record("Pot::vofk_smooth", sizeof(double) * nspin * nrxx_smooth);
    }
    const int vofk_size = this->vofk_smooth.nr * this->vofk_smooth.nc;
    if (use_gpu_)
    {
        if (PARAM.globalv.has_float_data)
        {
            resmem_sd_op()(s_veff_smooth, nspin * nrxx_smooth);
            resmem_sd_op()(s_vofk_smooth, vofk_size);
        }
        if (PARAM.globalv.has_double_data)
        {
            resmem_dd_op()(d_veff_smooth, nspin * nrxx_smooth);
            resmem_dd_op()(d_vofk_smooth, vofk_size);
        }
    }
    else
    {
        if (PARAM.globalv.has_float_data)
        {
            resmem_sh_op()(s_veff_smooth, nspin * nrxx_smooth, "POT::sveff_smooth");
            resmem_sh_op()(s_vofk_smooth, vofk_size, "POT::svofk_smooth");
        }
        if (PARAM.globalv.has_double_data)
        {
            this->d_veff_smooth = this->veff_smooth.c;
            this->d_vofk_smooth = this->vofk_smooth.c;
        }
        // There's no need to allocate memory for double precision pointers while in a CPU environment
    }
}

void Potential::update_from_charge(const Charge* const chg, const UnitCell* const ucell)
{
    ModuleBase::TITLE("Potential", "update_from_charge");

    if (!this->fixed_done)
    {
        this->cal_fixed_v(this->v_eff_fixed.data());
        this->fixed_done = true;
    }

    this->cal_v_eff(chg, ucell, this->v_eff);

    // interpolate potential on the smooth mesh if necessary
    this->interpolate_vrs();

    if (this->use_gpu_)
    {
        if (PARAM.globalv.has_float_data)
        {
            castmem_d2s_h2d_op()(s_veff_smooth, this->veff_smooth.c, this->veff_smooth.nr * this->veff_smooth.nc);
            castmem_d2s_h2d_op()(s_vofk_smooth, this->vofk_smooth.c, this->vofk_smooth.nr * this->vofk_smooth.nc);
        }
        if (PARAM.globalv.has_double_data)
        {
            syncmem_d2d_h2d_op()(d_veff_smooth, this->veff_smooth.c, this->veff_smooth.nr * this->veff_smooth.nc);
            syncmem_d2d_h2d_op()(d_vofk_smooth, this->vofk_smooth.c, this->vofk_smooth.nr * this->vofk_smooth.nc);
        }
    }
    else
    {
        if (PARAM.globalv.has_float_data)
        {
            castmem_d2s_h2h_op()(s_veff_smooth, this->veff_smooth.c, this->veff_smooth.nr * this->veff_smooth.nc);
            castmem_d2s_h2h_op()(s_vofk_smooth, this->vofk_smooth.c, this->vofk_smooth.nr * this->vofk_smooth.nc);
        }
        // There's no need to synchronize memory for double precision pointers while in a CPU environment
    }
}

void Potential::cal_fixed_v(double* vl_pseudo)
{
    ModuleBase::TITLE("Potential", "cal_fixed_v");
    ModuleBase::timer::start("Potential", "cal_fixed_v");

    this->v_eff_fixed.assign(this->v_eff_fixed.size(), 0.0);
    for (size_t i = 0; i < this->components.size(); i++)
    {
        if (this->components[i]->fixed_mode)
        {
            this->components[i]->cal_fixed_v(vl_pseudo);
        }
    }

    ModuleBase::timer::end("Potential", "cal_fixed_v");
}

void Potential::cal_v_eff(const Charge* const chg, const UnitCell* const ucell, ModuleBase::matrix& v_eff)
{
    ModuleBase::TITLE("Potential", "cal_veff");
    ModuleBase::timer::start("Potential", "cal_veff");

    const int nspin_current = this->v_eff.nr;
    const int nrxx = this->v_eff.nc;
    // first of all, set v_eff to zero.
    this->v_eff.zero_out();

    // add fixed potential components
    // nspin = 2, add fixed components for all
    // nspin = 4, add fixed components on first colomn
    for (int i = 0; i < nspin_current; i++)
    {
        if (i == 0 || nspin_current == 2)
        {
            ModuleBase::GlobalFunc::COPYARRAY(this->v_eff_fixed.data(), this->get_eff_v(i), nrxx);
        }
    }

    // cal eff by every components
    for (size_t i = 0; i < this->components.size(); i++)
    {
        if (this->components[i]->dynamic_mode)
        {
            this->components[i]->cal_v_eff(chg, ucell, v_eff);
        }
    }

    ModuleBase::timer::end("Potential", "cal_veff");
}

void Potential::init_pot(const Charge* const chg)
{
    ModuleBase::TITLE("Potential", "init_pot");
    ModuleBase::timer::start("Potential", "init_pot");

    // fixed components only calculated in the beginning of SCF
    this->fixed_done = false;

    this->update_from_charge(chg, this->ucell_);

    ModuleBase::timer::end("Potential", "init_pot");
    return;
}

void Potential::get_vnew(const Charge* chg, ModuleBase::matrix& vnew)
{
    ModuleBase::TITLE("Potential", "get_vnew");
    vnew.create(this->v_eff.nr, this->v_eff.nc);
    vnew = this->v_eff;

    this->update_from_charge(chg, this->ucell_);
    //(used later for scf correction to the forces )
    for (int iter = 0; iter < vnew.nr * vnew.nc; ++iter)
    {
        vnew.c[iter] = this->v_eff.c[iter] - vnew.c[iter];
    }

    return;
}

void Potential::interpolate_vrs(void)
{
    ModuleBase::TITLE("Potential", "interpolate_vrs");
    ModuleBase::timer::start("Potential", "interpolate_vrs");

    const int nspin = PARAM.inp.nspin;
    assert(nspin == 1 || nspin == 2 || nspin == 4);

    if (rho_basis_ != rho_basis_smooth_)
    {
        if (rho_basis_->gamma_only != rho_basis_smooth_->gamma_only)
        {
            ModuleBase::WARNING_QUIT("Potential::interpolate_vrs", "gamma_only is not consistent");
        }

        ModuleBase::ComplexMatrix vrs(nspin, rho_basis_->npw);
        for (int is = 0; is < nspin; is++)
        {
            rho_basis_->real2recip(&v_eff(is, 0), &vrs(is, 0));
            rho_basis_smooth_->recip2real(&vrs(is, 0), &veff_smooth(is, 0));
        }

        if (XC_Functional::get_ked_flag())
        {
            ModuleBase::ComplexMatrix vrs_ofk(nspin, rho_basis_->npw);
            for (int is = 0; is < nspin; is++)
            {
                rho_basis_->real2recip(&vofk_eff(is, 0), &vrs_ofk(is, 0));
                rho_basis_smooth_->recip2real(&vrs_ofk(is, 0), &vofk_smooth(is, 0));
            }
        }
    }
    else
    {
        this->veff_smooth = this->v_eff;
        this->vofk_smooth = this->vofk_eff;
    }

    ModuleBase::timer::end("Potential", "interpolate_vrs");
}

template <>
float* Potential::get_veff_smooth_data()
{
    return this->veff_smooth.nc > 0 ? this->s_veff_smooth : nullptr;
}

template <>
double* Potential::get_veff_smooth_data()
{
    return this->veff_smooth.nc > 0 ? this->d_veff_smooth : nullptr;
}

template <>
float* Potential::get_vofk_smooth_data()
{
    return this->vofk_smooth.nc > 0 ? this->s_vofk_smooth : nullptr;
}

template <>
double* Potential::get_vofk_smooth_data()
{
    return this->vofk_smooth.nc > 0 ? this->d_vofk_smooth : nullptr;
}

double Potential::get_ml_exx_energy() const
{
#ifdef __MLALGO
    for (size_t i = 0; i < this->components.size(); i++)
    {
        PotML_EXX* pot_ml_exx = dynamic_cast<PotML_EXX*>(this->components[i]);
        if (pot_ml_exx != nullptr)
        {
            return pot_ml_exx->get_energy();
        }
    }
    return 0.0;
#else
    return 0.0;
#endif
}

const PotBase* Potential::isolated_component() const
{
    for (const PotBase* component : this->components)
    {
        if (component->isolated_potential() != nullptr)
        {
            return component;
        }
    }
    return nullptr;
}

double Potential::isolated_energy_rydberg() const
{
    const PotBase* correction = this->isolated_component();
    return correction ? correction->get_energy() : 0.0;
}

const std::vector<double>* Potential::isolated_electron_potential() const
{
    const PotBase* correction = this->isolated_component();
    return correction ? correction->isolated_potential() : nullptr;
}

void Potential::add_isolated_force(const UnitCell& cell, ModuleBase::matrix& force) const
{
    const PotBase* correction = this->isolated_component();
    if (correction)
    {
        correction->add_force(cell, force);
    }
}

void Potential::correct_isolated_stress(ModuleBase::matrix& stress) const
{
    const PotBase* correction = this->isolated_component();
    if (correction)
    {
        correction->correct_stress(stress);
    }
}

void Potential::subtract_external_pressure(const Input_para& input, ModuleBase::matrix& stress) const
{
    const double to_kbar = ModuleBase::RYDBERG_SI / std::pow(ModuleBase::BOHR_RADIUS_SI, 3) * 1.0e-8;
    ModuleBase::matrix pressure(3, 3);
    pressure(0, 0) = input.press1 / to_kbar;
    pressure(1, 1) = input.press2 / to_kbar;
    pressure(2, 2) = input.press3 / to_kbar;
    const PotBase* correction = this->isolated_component();
    if (correction)
    {
        correction->project_stress(pressure);
    }
    stress -= pressure;
}

void Potential::sum_sol_force(const UnitCell& cell, ModuleBase::matrix& force) const
{
    for (const PotBase* component : this->components)
    {
        component->add_sol_force(cell, force);
    }
}

void Potential::sum_sol_energy(double& electrostatic, double& non_electrostatic) const
{
    electrostatic = 0.0;
    non_electrostatic = 0.0;
    for (const PotBase* component : this->components)
    {
        double el = 0.0;
        double nonel = 0.0;
        component->sol_energy(el, nonel);
        electrostatic += el;
        non_electrostatic += nonel;
    }
}

const std::vector<double>* Potential::find_sol_pot() const
{
    for (const PotBase* component : this->components)
    {
        const std::vector<double>* value = component->sol_elec_pot();
        if (value != nullptr) { return value; }
    }
    return nullptr;
}

std::vector<SolventGridField> Potential::sol_out_fields() const
{
    std::vector<SolventGridField> fields;
    for (const PotBase* component : this->components)
    {
        component->add_sol_fields(fields);
    }
    return fields;
}

void Potential::td_field_energy(const Charge &charge, double *electronic, double *ionic) const
{
    *electronic = 0.0;
    *ionic = 0.0;
    for (const PotBase *component : components)
    {
        double component_elec = 0.0;
        double component_ion = 0.0;
        component->field_energy(charge, &component_elec, &component_ion);
        *electronic += component_elec;
        *ionic += component_ion;
    }
}

void Potential::td_field_force(const UnitCell &cell, ModuleBase::matrix *force) const
{
    force->zero_out();
    for (const PotBase *component : components)
    {
        component->add_field_force(cell, force);
    }
}

} // namespace elecstate
