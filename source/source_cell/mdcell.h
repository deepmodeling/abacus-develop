#ifndef MDCELL_H
#define MDCELL_H

#include "source_cell/basecell.h"
#include "source_cell/ghost_exchange_plan.h"
#include "source_cell/strumeta.h"
#include "source_cell/module_neighlist/local_atom.h"
#include "source_base/matrix3.h"
#include "source_base/matrix.h"

#ifdef __MPI
#include <mpi.h>
#endif

#include <string>
#include <cstdint>
#include <memory>
#include <vector>

class UnitCell;
class MDCell;
class NeighborSearch;
class DomainDecomposition;
namespace ModuleBase
{
class CommunicationDomain;
}

class MDCell : public BaseCell
{
public:
    /**
     * @brief Select whether synchronization preserves UnitCell velocities or updates them from MD.
     * PW RT-TDDFT retains accepted velocities during the MD drift and receives full velocities at step completion.
     */
    enum class VelSync
    {
        preserve,
        update
    };

    MDCell();
    ~MDCell();
    MDCell(MDCell&&);
    MDCell(const MDCell&) = delete;
    MDCell& operator=(const MDCell&) = delete;
    MDCell& operator=(MDCell&&);

    void initialize_from_owned_atoms(const ModuleBase::Matrix3& latvec,
                                     const ModuleBase::Matrix3& gt,
                                     double lat0,
                                     double omega,
                                     std::int64_t nat,
                                     const std::vector<LocalAtom>& owned_atoms,
                                     const std::vector<std::string>& type_labels,
                                     const std::vector<double>& type_masses,
                                     const std::vector<std::int64_t>& type_atom_counts,
                                     double skin,
                                     const ModuleBase::CommunicationDomain& comm_domain);

    void set_neighbor_cutoff(double cutoff);

    bool has_neighbor_search() const;
    const NeighborSearch& neighbor_search() const;
    void set_lattice_geometry(const ModuleBase::Matrix3& latvec, double lat0);
    void refresh_cart_from_frac();
    //! Synchronize atomic state with explicit velocity handling; mark position updates only when requested.
    void sync_backing_unitcell(const bool positions_updated, const VelSync vel_sync);

    //! Assign type-major forces in Hartree/Bohr to the atoms owned by this rank.
    void set_forces(const ModuleBase::matrix &forces);

    std::vector<LocalAtom>& owned_atoms() { return owned_atoms_; }
    const std::vector<LocalAtom>& owned_atoms() const { return owned_atoms_; }
    std::vector<LocalAtom>& ghost_atoms() { return ghost_atoms_; }
    const std::vector<LocalAtom>& ghost_atoms() const { return ghost_atoms_; }
    const std::vector<std::string>& type_labels() const { return type_labels_; }
    const std::vector<double>& type_masses() const { return type_masses_; }
    const std::vector<std::int64_t>& type_atom_counts() const { return type_atom_counts_; }
    const GhostExchangePlan& get_ghost_exchange_plan() const;
    GhostExchangePlan& get_ghost_exchange_plan();
    StruMeta& mutable_stru_meta() { return stru_meta_; }
    const StruMeta& stru_meta() const { return stru_meta_; }
    int nowned_atoms() const { return static_cast<int>(owned_atoms_.size()); }
    int nghost() const { return static_cast<int>(ghost_atoms_.size()); }
    double cutoff() const { return cutoff_; }
    bool has_backing_unitcell() const { return backing_unitcell_ != nullptr; }
    void set_backing_unitcell(UnitCell& ucell);
    UnitCell& backing_unitcell();
    const UnitCell& backing_unitcell() const;

#ifdef __MPI
    int mpi_rank() const;
    int mpi_size() const;
    MPI_Comm communicator() const { return comm_; }
#endif

private:
    Kind get_kind() const override;
    std::int64_t get_nat() const override;
    double get_lat0() const override;
    double get_omega() const override;
    const ModuleBase::Matrix3& get_latvec() const override;
    const ModuleBase::Matrix3& get_GT() const override;

    friend class DomainDecomposition;
    void clear_ghost_exchange_plan_();
    void set_ghost_exchange_plan_(const GhostExchangePlan& plan);
    void sync_backing_unitcell_geometry_();
    //! Collect selected atom fields in type-major order; preserve leaves the velocity buffer empty.
    void collect_md(
        std::vector<double> *cart,
        std::vector<double> *frac,
        std::vector<double> *vel,
        std::vector<double> *disp,
        std::vector<int> *shift,
        std::vector<int> *mbl,
        const VelSync vel_sync) const;
    void clear_forces_(std::vector<LocalAtom>& atoms);
    static double wrap_fractional_(double value);

    std::int64_t nat_ = 0;
    double lat0_ = 0.0;
    double omega_ = 0.0;
    ModuleBase::Matrix3 latvec_;
    ModuleBase::Matrix3 gt_;
    std::vector<LocalAtom> owned_atoms_;
    std::vector<LocalAtom> ghost_atoms_;
    std::vector<std::string> type_labels_;
    std::vector<double> type_masses_;
    std::vector<std::int64_t> type_atom_counts_;
    StruMeta stru_meta_;
    UnitCell* backing_unitcell_ = nullptr;

    double cutoff_ = 0.0;
    double skin_ = 0.0;
    std::unique_ptr<NeighborSearch> neighbor_search_;
    std::vector<ModuleBase::Vector3<double> > neighbor_reference_frac_;
    bool neighbor_layout_valid_ = false;
    GhostExchangePlan ghost_exchange_plan_;
    bool ghost_exchange_plan_valid_ = false;

#ifdef __MPI
    MPI_Comm comm_ = MPI_COMM_NULL;
    int rank_ = 0;
    int size_ = 1;
#endif
};

#endif
