#ifndef POTENTIALNEW_H
#define POTENTIALNEW_H

#include "pot_base.h"
#include "pot_periodic_dipole.h"
#include "source_base/complexmatrix.h"
#include "source_cell/stru_fac.h"
#include "source_hamilt/module_surchem/surchem.h"

#include <iosfwd>
#include <memory>
#include <vector>

struct Input_para;

namespace elecstate
{
class PotSccs;
struct SolventGridField;
struct SccsResume;
class TDFieldManager;

/**
 * Potential is the main class of potentials module, it contains:
 * 1. Constructors and deconstructor
 * 2. Func init_pot()
 *     a. need istep for update_for_tddft();
 *     b. need Charge for update_from_charge();
 *     c. it will reset fixed_done to false, v_eff_fixed will be calculated;
 *     d. it should be called after Charge is initialized;
 *     e. it can only be called once in one SCF loop
 * 3. Func pot_register() and components
 *     a. need vector<string> for choose target potentials
 *     b. "local", PotLocal introduces local pseudopotential part of potentials;
 *     c. "hartree", PotHartree introduces Coulombic interaction of electrons part of potentials;
 *     d. "xc", PotXC introduces exchange-correlation including meta-gga part of potentials;
 *     e. "surchem", PotSurChem introduces surface chemistry part of potentials;
 *     f. "efield", PotEfield introduces electronic field including dipole correction part of potentials;
 *     g. "gatefield", PotGate introduces gate field part of potentials;
 * 4. Func update_from_charge()
 *     a. regenerate v_eff
 *     b. if Meta-GGA is choosed, it will regenerate vofk_eff
 * 5. Func update_for_tddft()
 *     a. in principle, it should be added to components, but it related to real time(istep)
 *     b. it should be called after update_from_charge() as a compensation;
 * 6. Func get_vnew()
 *     a. this function is designed for a special demand:
 *         1. update etxc and vtxc when SCF converged and
 *         2. use the final delta_V_eff for calculating force correction
 * 7. Func write_potential()
 * 8. Func write_elecstat_pot()
 * 9. interfaces for v_eff_fixed/v_eff/vofk_eff
 * 10. Func interpolate_vrs()
 *    a. interpolate v_eff on the smooth mesh
 */
class Potential : public PotBase
{
  public:
    // default constructor for UT
    Potential() {};
    // In constructor, size of every potential components should be allocated
    // rho_basis_in is the dense grids, rho_basis_smooth_in is the smooth grids in USPP
    // charge density and potential are defined on dense grids,
    // but eff potential needs to be interpolated on smooth grids in order to compute Veff|psi>
    // Note: rho_basis_in and rho_basis_smooth_in are the same in NCPP
    // vsep_r_in borrows the PW-owned vector; it must remain alive during potential evaluation.
    Potential(const ModulePW::PW_Basis* rho_basis_in,
              const ModulePW::PW_Basis* rho_basis_smooth_in,
              const UnitCell* ucell_in,
              const ModuleBase::matrix* vloc_in,
              Structure_Factor* structure_factors_in,
              surchem* solvent_in,
              double* etxc_in,
              double* vtxc_in,
              const std::vector<double>* vsep_r_in = nullptr);
    ~Potential();

    // initialize potential when SCF begin
    void init_pot(const Charge* const chg);
    // initialize potential components before SCF
    void pot_register(const std::vector<std::string>& components_list);
    void pot_register(const std::vector<std::string>& components_list, const Input_para& input);
    // update potential from current charge
    void update_from_charge(const Charge* const chg, const UnitCell* const ucell);
    // interface for SCF-converged, etxc vtxc for Energy, vnew for force_scc
    void get_vnew(const Charge* chg, ModuleBase::matrix& vnew);

    // resume is the SCCS state of the previous ionic step, used by "sccs" only.
    PotBase* get_pot_type(const std::string& pot_type, const Input_para& input, const SccsResume& resume);

    /// True while a component waits to change its model during the SCF (the
    /// SCCS delayed start); the state is the same on every rank.
    bool model_pending() const;
    /// Called before SCF mixing with the pool-consistent density residual.
    /// True only in the iteration in which a component changes its model;
    /// log, when not null, receives a one-line notice.
    bool update_model(int electronic_iteration, double density_residual, std::ostream* log);
    /// sccs_debug output of the SCCS correction.
    void write_corr_iter(std::ostream& output, int level, double residual) const;
    // Solvation terms of the registered components; not PotBase overrides, so
    // modules that stub Potential need not know about solvation.
    void sum_sol_energy(double& electrostatic, double& non_electrostatic) const;
    void sum_sol_force(const UnitCell& cell, ModuleBase::matrix& force) const;
    const std::vector<double>* find_sol_pot() const;
    const surchem *solvent() const { return solvent_; }
    /// Implicit-solvent fields of the registered components, for out_sol.
    std::vector<SolventGridField> sol_out_fields() const;

    /// @brief Read the shared RT-TDDFT field state.
    const TDFieldManager* td_field_manager() const { return td_field_manager_.get(); }

    /**
     * @brief Inject the shared RT-TDDFT field state before potential setup.
     *
     * @param field_manager Manager shared with the RT-TDDFT ESolver.
     */
    void set_td_field_manager(const std::shared_ptr<TDFieldManager>& field_manager)
    {
        if (td_field_manager_ != field_manager)
        {
            dipole_grid_.reset();
        }
        this->td_field_manager_ = field_manager;
    }

    //! Sum electronic and ionic external scalar-field energies in Ry from the registered components.
    void td_field_energy(const Charge &charge, double *electronic, double *ionic) const;
    //! Overwrite the preallocated matrix with the summed RT ionic field force in Ry/Bohr.
    void td_field_force(const UnitCell &cell, ModuleBase::matrix *force) const;

    // interfaces to get values
    ModuleBase::matrix& get_eff_v()
    {
        return this->v_eff;
    }
    const ModuleBase::matrix& get_eff_v() const
    {
        return this->v_eff;
    }

    double* get_eff_v(int is)
    {
        if (this->v_eff.nc > 0)
        {
            return &(this->v_eff(is, 0));
        }
        else
        {
            return nullptr;
        }
    }
    const double* get_eff_v(int is) const
    {
        if (this->v_eff.nc > 0)
        {
            return &(this->v_eff(is, 0));
        }
        else
        {
            return nullptr;
        }
    }
    ModuleBase::matrix& get_eff_vofk()
    {
        return this->vofk_eff;
    }
    const ModuleBase::matrix& get_eff_vofk() const
    {
        return this->vofk_eff;
    }
    double* get_eff_vofk(int is)
    {
        if (this->vofk_eff.nc > 0)
        {
            return &(this->vofk_eff(is, 0));
        }
        else
        {
            return nullptr;
        }
    }
    const double* get_eff_vofk(int is) const
    {
        if (this->vofk_eff.nc > 0)
        {
            return &(this->vofk_eff(is, 0));
        }
        else
        {
            return nullptr;
        }
    }

    ModuleBase::matrix& get_veff_smooth()
    {
        return this->veff_smooth;
    }
    const ModuleBase::matrix& get_veff_smooth() const
    {
        return this->veff_smooth;
    }

    ModuleBase::matrix& get_vofk_smooth()
    {
        return this->vofk_smooth;
    }
    const ModuleBase::matrix& get_vofk_smooth() const
    {
        return this->vofk_smooth;
    }

    template <typename FPTYPE>
    FPTYPE* get_veff_smooth_data();

    template <typename FPTYPE>
    FPTYPE* get_vofk_smooth_data();

    double* get_fixed_v()
    {
        return this->v_eff_fixed.data();
    }
    const double* get_fixed_v() const
    {
        return this->v_eff_fixed.data();
    }
    const ModulePW::PW_Basis* get_rho_basis() const
    {
        return this->rho_basis_;
    }
    const UnitCell* get_ucell() const
    {
        return this->ucell_;
    }
    // get the local pseudopotential vloc(it, G) table; used by the dH module (out_mat_dh_vl)
    const ModuleBase::matrix* get_vloc() const
    {
        return this->vloc_;
    }
    // What about adding a function to get the wfc?
    // This is useful for the calculation of the exx energy

    /// @brief get the value of vloc at G=0;
    /// @return vl(0)
    double get_vl_of_0() const
    {
        return this->vl_of_0;
    }

    /// @brief  get the ML-EXX energy, avoiding static variable
    /// @return E_ML-EXX
    double get_ml_exx_energy() const;

    /// Aggregate one isolation correction (PCC or MT). Only the registered
    /// components override the corresponding PotBase hooks.
    double isolated_energy_rydberg() const;
    const std::vector<double>* isolated_electron_potential() const;
    void add_isolated_force(const UnitCell& cell, ModuleBase::matrix& force) const;
    void correct_isolated_stress(ModuleBase::matrix& stress) const;
    /// Subtract the target pressure in the same subspace as the reported stress.
    void subtract_external_pressure(const Input_para& input, ModuleBase::matrix& stress) const;

  private:
    void cal_v_eff(const Charge* const chg, const UnitCell* const ucell, ModuleBase::matrix& v_eff) override;
    void cal_fixed_v(double* vl_pseudo) override;
    // interpolate potential on the smooth mesh if necessary
    void interpolate_vrs();

    void allocate();

    const PotBase* isolated_component() const;
    const PotSccs* sccs_component() const;
    PotSccs* sccs_component();
    // The SCCS activation and warm start of an earlier ionic step are passed
    // to the rebuilt component.
    PotBase* make_sccs_pot(const Input_para& input, const SccsResume& resume);
    SccsResume get_resume() const;

    std::vector<double> v_eff_fixed;
    ModuleBase::matrix v_eff;

    ModuleBase::matrix veff_smooth; // used in uspp liuyu 2023-10-12
    ModuleBase::matrix vofk_smooth; // used in uspp liuyu 2023-10-12

    ModuleBase::matrix v_xc; // if PAW is used, vxc must be stored separately

    float* s_veff_smooth = nullptr;
    float* s_vofk_smooth = nullptr;
    double* d_veff_smooth = nullptr;
    double* d_vofk_smooth = nullptr;

    ModuleBase::matrix vofk_eff;

    bool fixed_done = false;

    // gather etxc and vtxc in Potential, will be used in ESolver
    double* etxc_ = nullptr;
    double* vtxc_ = nullptr;

    double vl_of_0 = 0.0;

    std::vector<PotBase*> components;

    const UnitCell* ucell_ = nullptr;
    const ModuleBase::matrix* vloc_ = nullptr;
    Structure_Factor* structure_factors_ = nullptr;
    surchem* solvent_ = nullptr;
    const std::vector<double>* vsep_r_ = nullptr;
    bool use_gpu_ = false;
    std::shared_ptr<TDFieldManager> td_field_manager_;
    // Kept across component re-registration on this Potential's fixed density basis.
    std::shared_ptr<const PeriodicDipoleGrid> dipole_grid_;
};

} // namespace elecstate

#endif
