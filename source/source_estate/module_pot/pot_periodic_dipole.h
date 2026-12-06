#ifndef POT_PERIODIC_DIPOLE_H
#define POT_PERIODIC_DIPOLE_H

#include "source_estate/module_pot/pot_base.h"
#include "source_estate/module_pot/td_field_manager.h"
#include <complex>
#include <memory>
#include <vector>

namespace elecstate
{
/// Unit-moment potentials on the rank-local density grid, in source order.
class PeriodicDipoleGrid
{
  public:
    PeriodicDipoleGrid(const ModulePW::PW_Basis &basis, const UnitCell &cell, const TDFieldManager &fields);
    void add_to(double *potential, const std::vector<double> &moments) const;
    //! Integrate the current electron density against the sampled external potential, in Ry.
    double elec_energy(const Charge &charge, const std::vector<double> &moments) const;
    //! Return ionic energy in Ry; a non-null force receives the additive force in Ry/Bohr.
    double ion_coupling(const UnitCell &cell, const std::vector<double> &moments, ModuleBase::matrix *force) const;

  private:
    double dv_ = 0.0;
    std::vector<std::vector<double>> dipole_space_;
    std::vector<std::vector<std::complex<double>>> dipole_g_;
    std::vector<ModuleBase::Vector3<double>> gdirect_;
    std::vector<ModuleBase::Vector3<double>> gcart_;
    std::vector<double> weights_;
};

/// Three-dimensional periodic scalar potential for analytic dipole sources (td_stype=3).
class PotPeriodicDipole : public PotBase
{
  public:
    PotPeriodicDipole(
        const UnitCell &cell, const std::shared_ptr<const PeriodicDipoleGrid> &grid,
        const std::shared_ptr<TDFieldManager> &fields);
    void cal_fixed_v(double *potential) override;
    //! Electronic and ionic source-coupling energies in Ry at the current field sample.
    void field_energy(const Charge &charge, double *electronic, double *ionic) const override;
    //! Add the direct ionic force at the current positions and field sample.
    void add_field_force(const UnitCell &cell, ModuleBase::matrix *force) const override;

  private:
    const UnitCell &cell_;
    std::shared_ptr<TDFieldManager> fields_;
    std::shared_ptr<const PeriodicDipoleGrid> grid_;
};
} // namespace elecstate
#endif
