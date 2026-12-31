#ifndef POT_MT_H
#define POT_MT_H

#include "pot_base.h"
#include "source_cell/cell_geometry.h"
#include "source_cell/cell_tools.h"

#include <complex>
#include <vector>

namespace elecstate
{
/// Martyna-Tuckerman correction for a fixed cell. The density is positive
/// electron number per Bohr^3. The ionic source has the opposite sign.
class PotMt : public PotBase
{
  public:
    enum class Dimension { molecule, slab };
    enum class Density { affine, localized };
    PotMt(const ModulePW::PW_Basis* basis, Dimension dimension, int open_axis, Density density);

    void cal_v_eff(const Charge* charge, const UnitCell* cell, ModuleBase::matrix& potential) override;
    double get_energy() const override { return energy_; }
    const std::vector<double>* isolated_potential() const override { return &potential_; }
    void add_force(const UnitCell& cell, ModuleBase::matrix& force) const override;
    void correct_stress(ModuleBase::matrix& stress) const override;
    void project_stress(ModuleBase::matrix& stress) const override;

  private:
    void prepare_screen(const UnitCell& cell);
    void prepare_ions(const UnitCell& cell);
    void update_charge(const Charge& charge, const UnitCell& cell);
    void check_span(const std::vector<ModuleBase::Vector3<double>>& positions,
                    const ModuleBase::Vector3<double>& axis,
                    double length) const;

    const Dimension dimension_;
    const int open_axis_;
    const Density density_;
    unitcell::SlabCell slab_;
    unitcell::OrthogonalCell box_;
    std::vector<double> screen_;
    std::vector<unitcell::AtomData> ions_;
    std::vector<std::complex<double>> ionic_;
    std::vector<std::complex<double>> total_;
    std::vector<double> potential_;
    double ionic_charge_ = 0.0;
    double energy_ = 0.0;
    double electronic_virial_ = 0.0;
};
} // namespace elecstate
#endif
