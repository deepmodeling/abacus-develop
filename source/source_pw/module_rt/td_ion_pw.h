#ifndef TD_ION_PW_H
#define TD_ION_PW_H

#include "source_base/matrix.h"
#include "source_base/parallel_grid.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/ionic_state.h"
#include "source_cell/stru_fac.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_pot/potential_new.h"

#include <fstream>
#include <vector>

namespace pw
{
/** @brief Quadratic ionic samples determined by the accepted origin and the actual MD drift. */
class TDIonPath
{
  public:
    TDIonPath(
        const unitcell::IonicState &origin,
        const UnitCell &cell,
        double left,
        double right);
    unitcell::IonicState at(double time) const;
    bool is_fixed() const { return fixed_; }

  private:
    unitcell::IonicState left_;
    unitcell::IonicState right_;
    bool fixed_ = true;
};

/** @brief Refresh ionic operators on the existing PW grids. */
class TDIonPW
{
  public:
    TDIonPW(
        UnitCell *cell,
        Structure_Factor *sf,
        const Parallel_Grid &grid,
        const ModulePW::PW_Basis &rho_basis,
        Charge *charge,
        const bool *numeric,
        bool has_float);
    //! Bind positions and velocities. Return true for the first sample or a change in sampled positions.
    bool bind(const unitcell::IonicState &state);
    void update_pot(const unitcell::IonicState &state, elecstate::Potential *pot);
    const unitcell::IonicState &state() const;
    //! Compute the bound geometry\'s Ewald energy in Ry.
    double cal_ewald(const int &test_energy, std::ofstream *log);

  private:
    UnitCell &cell_;
    Structure_Factor &sf_;
    const Parallel_Grid &grid_;
    const ModulePW::PW_Basis &rho_basis_;
    Charge &charge_;
    const bool has_float_;
    unitcell::IonicState state_;
    ModuleBase::matrix core_rad_;
};
} // namespace pw

#endif
