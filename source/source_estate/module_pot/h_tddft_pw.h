#ifndef H_TDDFT_PW_H
#define H_TDDFT_PW_H

#include "source_base/vector3.h"
#include "source_estate/module_pot/pot_base.h"
#include "source_estate/module_pot/td_field_manager.h"

#include <memory>
#include <vector>

namespace elecstate
{

/**
 * @brief Length-gauge RT-TDDFT potential backed by TDFieldManager.
 *
 * The class consumes the manager's current field samples to construct the
 * periodic real-space potential. Time advancement belongs to the ESolver.
 */
class H_TDDFT_pw : public PotBase
{
  public:
    /**
     * @brief Construct the time-dependent potential component.
     *
     * @param rho_basis_in Real-space grid on which the potential is evaluated.
     * @param ucell_in Unit cell defining Cartesian coordinates and lattice size.
     * @param field_manager Shared source of RT-TDDFT field state.
     */
    H_TDDFT_pw(
        const ModulePW::PW_Basis *rho_basis_in, const UnitCell *ucell_in,
        const std::shared_ptr<TDFieldManager> &field_manager);

    /** @brief Destroy the time-dependent potential component. */
    ~H_TDDFT_pw() {}

    /**
     * @brief Add the current length-gauge external potential to the fixed part.
     *
     * @param vl_pseudo Real-space fixed potential updated in place.
     */
    void cal_fixed_v(double *vl_pseudo) override;
    /** @brief Electronic and ionic scalar field energies in Ry, at the bound endpoint. */
    void field_energy(const Charge &charge, double *electronic, double *ionic) const override;

    /**
     * @brief Add the direct ionic electric-field force.
     *
     * @param[in] cell Unit cell containing the ionic valence charges.
     * @param[out] force Preallocated nat-by-3 matrix receiving forces in Ry/Bohr.
     */
    void add_field_force(const UnitCell &cell, ModuleBase::matrix *force) const override;

  private:
    void add_field_pot(double *potential) const;
    void cal_v_space_length(std::vector<double> &vext_space, int direction) const;
    double cal_v_space_length_potential(double coordinate) const;

    const UnitCell *ucell_ = nullptr;
    std::shared_ptr<TDFieldManager> field_manager_;
};

} // namespace elecstate

#endif
