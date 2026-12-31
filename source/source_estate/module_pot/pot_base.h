#ifndef POTBASE_H
#define POTBASE_H

#include "source_base/complexmatrix.h"
#include "source_base/matrix.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/charge.h"

namespace elecstate
{
struct SolventGridField;

/** This class is the base class of Potential module
 1. Main class Potential is derived from it.
 2. components of potentials on real space grids can derived from it and will be registered into Potential.
    a. cal_fixed_v() is a virtual function, it can be override to contribute potentials which do not change with Charge
 object. b. cal_v_eff() is a virtual function, it can be override to contribute potentials which change with Charge
 object. c. fixed_mode should be set "true" if you want Potential class call cal_fixed_v() d. dynamic_mode should be set
 "true" if you want Potential class call cal_v_eff() e. rho_basis_ is needed to provide number of real space grids(nrxx)
 and number of spin(nspin) and FFT(real<->recip) interface
*/
class PotBase
{
  public:
    PotBase() {}
    virtual ~PotBase() {}

    virtual void cal_v_eff(const Charge *const chg, const UnitCell *const ucell, ModuleBase::matrix &v_eff) {}

    virtual void cal_fixed_v(double *vl_pseudo) {}

    virtual double get_energy() const { return 0.0; }

    /// Isolated electrostatics, in Ry, Ry/Bohr and Ry/Bohr^3 respectively.
    virtual const std::vector<double>* isolated_potential() const { return nullptr; }
    virtual void add_force(const UnitCell&, ModuleBase::matrix&) const {}
    virtual void correct_stress(ModuleBase::matrix&) const {}
    virtual void project_stress(ModuleBase::matrix&) const {}

    //! Electronic and ionic external scalar-field energies in Ry.
    virtual void field_energy(const Charge &, double *electronic, double *ionic) const
    {
        *electronic = 0.0;
        *ionic = 0.0;
    }

    //! Add the direct ionic external-field force in Ry/Bohr.
    virtual void add_field_force(const UnitCell &, ModuleBase::matrix *) const {}

    // Solvation contributions in Ry, added once after the band-energy potential subtraction.
    virtual void sol_energy(double &electrostatic, double &non_electrostatic) const
    {
        electrostatic = 0.0;
        non_electrostatic = 0.0;
    }
    // Explicit ionic solvation force in Ry/Bohr, added to existing contributions.
    virtual void add_sol_force(const UnitCell &, ModuleBase::matrix &) const {}
    // Electronic electrostatic correction only; excludes cavity/surface derivatives.
    virtual const std::vector<double> *sol_elec_pot() const { return nullptr; }
    // Implicit-solvent fields of the last correction for out_sol; none by default.
    virtual void add_sol_fields(std::vector<SolventGridField> &) const {}

    bool fixed_mode = 0;
    bool dynamic_mode = 0;

  protected:
    const ModulePW::PW_Basis *rho_basis_ = nullptr;
    const ModulePW::PW_Basis *rho_basis_smooth_ = nullptr;
};

} // namespace elecstate

#endif
