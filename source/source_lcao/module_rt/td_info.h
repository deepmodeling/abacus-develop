#ifndef TD_INFO_H
#define TD_INFO_H
#include "source_base/atom_basis_view.h"
#include "source_base/timer.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_lcao/module_op/pos_op_mat.h"
#include "source_lcao/module_ri/abfs_vector3_order.h"

#include <map>

class BasisFlattenedIndexing; // Defined in source/source_base/basis_flattened_indexing.h
class Parallel_Blkcyclic; // Defined in source/source_base/parallel_blkcyc.h
namespace module_rt
{
class TD_MovingGauge;
}

// Class to store TDDFT infos, mainly for periodic system.
class TD_info
{
  public:
    TD_info(const UnitCell* ucell_in,
            const BasisFlattenedIndexing& basis,
            const Parallel_Blkcyclic& layout,
            const LCAO_Orbitals& orb,
            const elecstate::TDFieldManager& field_manager,
            const module_rt::TD_MovingGauge* moving_gauge);
    ~TD_info();

    /// @brief switch to control the output of HR
    static bool out_mat_R;

    /// @brief switch to control the output of current
    static int out_current;

    /// @brief switch to control the format of the output current, in total or in each k-point
    static bool out_current_k;

    /// @brief if need to calculate more than once
    static bool evolve_once;

    /** @brief Read the solver-owned field state without copying or publishing it. */
    const elecstate::TDFieldManager& field() const { return field_manager_; }
    /// Solver-owned overlap derivatives shared by propagation and force evaluation.
    const module_rt::TD_MovingGauge* moving_gauge() const { return moving_gauge_; }

    const BasisFlattenedIndexing& basis() const { return basis_; }
    const Parallel_Blkcyclic& layout() const { return layout_; }

    AtomBasisView row_basis(const int iat) const;
    AtomBasisView col_basis(const int iat) const;

    /** @brief Read the current endpoint directly from the shared field manager. */
    const ModuleBase::Vector3<double>& endpoint_A() const;

    /** @brief Refresh hybrid phases using the manager's current endpoint. */
    void update_field();

    // allocate memory for current term.
    void initialize_current_term(const hamilt::HContainer<std::complex<double>>* HR);

    hamilt::HContainer<std::complex<double>>* get_current_term_pointer(const int& i) const
    {
        return this->current_term[i];
    }
    // allocate memory for phase_hybrid.
    template <typename TR>
    void initialize_phase_hybrid(const UnitCell& ucell, const hamilt::HContainer<TR>* hR);

    const std::map<ModuleBase::Vector3<int>, std::complex<double>>& get_phase_hybrid() const
    {
        return this->phase_hybrid;
    }

    void calculate_grad_overlap(const UnitCell& ucell,
                                const Grid_Driver& GridD,
                                const std::vector<double>& orb_cutoff,
                                const TwoCenterIntegrator* intor);
    /// Reuse the solver's moving-basis gradients when available.
    const hamilt::HContainer<double>& get_grad_overlap(int dir) const;
    // set velocity HR.
    void set_velocity_HR(hamilt::HContainer<std::complex<double>>* HR)
    {
        this->velocity_HR = HR;
    }
    hamilt::HContainer<std::complex<double>>* get_velocity_HR_pointer() const
    {
        return this->velocity_HR;
    }

    // For TDDFT velocity gauge, to fix the output of HR
    std::map<Abfs::Vector3_Order<int>, std::map<size_t, std::map<size_t, std::complex<double>>>> HR_sparse_td_vel[2];

    // r_calculator
    Position_op r_calculator;

  private:
    const BasisFlattenedIndexing& basis_;
    const Parallel_Blkcyclic& layout_;
    const elecstate::TDFieldManager& field_manager_;
    const module_rt::TD_MovingGauge* const moving_gauge_;
    /// @brief lattice vectors, used to calculate the extra phase for hybrid gauge
    ModuleBase::Vector3<double> a1, a2, a3;
    double lat0;

    /// @brief store time-dependent phase for hybrid gauge
    std::map<ModuleBase::Vector3<int>, std::complex<double>> phase_hybrid;

    /// @brief store the dS/dD matrix
    std::vector<hamilt::HContainer<double>*> grad_overlap = {nullptr, nullptr, nullptr};

    /// @brief destory HSR data stored
    void destroy_HS_R_td_sparse();

    /// @brief part of Momentum operator, -i∇ - i[r,Vnl]. Used to calculate current.
    std::vector<hamilt::HContainer<std::complex<double>>*> current_term = {nullptr, nullptr, nullptr};

    /// @brief store kinetic hamilton
    hamilt::HContainer<std::complex<double>>* velocity_HR = nullptr;
};

#endif
