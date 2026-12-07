#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_INFO_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_INFO_H

#include "big_grid.h"
#include "divide_info.h"
#include "gint_atom.h"
#include "gint_helper.h"
#include "localcell_info.h"
#include "source_cell/atom_spec.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "unitcell_info.h"
#include <map>
#include <memory>
#include <vector>

#ifdef __CUDA
#include "batch_biggrid.h"
#include "source_hamilt/module_gint/kernel/gint_gpu_vars.h"
#endif

namespace ModuleGint
{

class GintInfo
{
  public:
    // constructor
    GintInfo(
        int nbx,
        int nby,
        int nbz,
        int nmx,
        int nmy,
        int nmz,
        int startidx_bx,
        int startidx_by,
        int startidx_bz,
        int nbx_local,
        int nby_local,
        int nbz_local,
        const Numerical_Orbital *Phi,
        const UnitCell &ucell,
        Grid_Driver &gd,
        int nspin,
        bool gamma_only,
        bool domag,
        bool use_gpu,
        int nstream);

    ~GintInfo();

    static GintInfo make_test_instance(const UnitCell &ucell, std::vector<int> ijr_info)
    {
        GintInfo info;
        info.ucell_ = &ucell;
        info.ijr_info_ = std::move(ijr_info);
        return info;
    }

    static GintInfo *make_test_instance_ptr(const UnitCell &ucell, std::vector<int> ijr_info)
    {
        GintInfo *info = new GintInfo();
        info->ucell_ = &ucell;
        info->ijr_info_ = std::move(ijr_info);
        return info;
    }

    // getter functions
    const std::vector<std::shared_ptr<BigGrid>> &get_biggrids() const { return biggrids_; }
    int get_bgrids_num() const { return static_cast<int>(biggrids_.size()); }
    const std::vector<int> &get_trace_lo() const { return trace_lo_; }
    int get_lgd() const { return lgd_; }
    int get_nat() const { return ucell_->nat; } // return the number of atoms in the unitcell
    // Candidate periodic images for this atom, keyed by the grid cell relative to the atom.
    const std::map<Vec3i, GintAtom> &get_atom_images(int iat) const { return atoms_.at(iat); }
    const UnitCell *get_ucell() const { return ucell_; }
    const std::vector<int> &get_ijr_info() const { return ijr_info_; }
    int get_local_mgrid_num() const { return localcell_info_->get_mgrids_num(); }
    double get_mgrid_volume() const { return meshgrid_info_->get_volume(); }
    GintPrecision get_exec_precision() const { return exec_precision_; }
    int get_nspin() const { return nspin_; }
    bool get_domag() const { return domag_; }
    bool use_gpu() const { return use_gpu_; }
    void set_exec_precision(const GintPrecision precision) { exec_precision_ = precision; }

    //=========================================
    // functions about hcontainer
    //=========================================
    template <typename T>
    HContainer<T> get_hr(int npol = 1) const
    {
        HContainer<T> hr = get_hr_shape<T>(npol);
        hr.allocate(nullptr, true);
        return hr;
    }

    template <typename T>
    HContainer<T> get_hr_shape(int npol) const
    {
        HContainer<T> hr(ucell_->nat);
        if (gamma_only_)
        {
            hr.fix_gamma();
        }
        hr.insert_ijrs(&ijr_info_, *ucell_, npol);
        return hr;
    }

  private:
    GintInfo() = default;

    // initialize the atoms
    void init_atoms_(int ntype, const Atom *atoms, const Numerical_Orbital *Phi);

    // initialize trace_lo_ and lgd_
    void init_trace_lo_(const UnitCell &ucell, const int nspin);

    // initialize the ijr_info
    void init_ijr_info_(const UnitCell &ucell, Grid_Driver &gd);

    const UnitCell *ucell_ = nullptr;

    // the unitcell information
    std::shared_ptr<const UnitCellInfo> unitcell_info_;

    // the biggrid information
    std::shared_ptr<const BigGridInfo> biggrid_info_;

    // the meshgrid information
    std::shared_ptr<const MeshGridInfo> meshgrid_info_;

    // the divide information
    std::shared_ptr<const DivideInfo> divide_info_;

    // the localcell information
    std::shared_ptr<const LocalCellInfo> localcell_info_;

    // the big grids on this processor
    std::vector<std::shared_ptr<BigGrid>> biggrids_;

    // the total atoms in the unitcell(include extended unitcell) on this processor
    // atoms[iat][Vec3i] is the atom with index iat in the unitcell with index Vec3i
    // Note: Since GintAtom does not implement a default constructor,
    // the map should not be accessed using [], but rather using the at function
    std::vector<std::map<Vec3i, GintAtom>> atoms_;

    // if the iat-th(global index) atom is in this processor, return true
    std::vector<bool> is_atom_in_proc_;

    // format for storing atomic pair information in hcontainer, used for initializing hcontainer
    std::vector<int> ijr_info_;

    // map the global index of atomic orbitals to local index
    std::vector<int> trace_lo_;

    // store the information about Numerical orbitals
    std::vector<Numerical_Orbital> orbs_;

    // total num of atomic orbitals on this proc
    int lgd_ = 0;

    GintPrecision exec_precision_ = GintPrecision::fp64;
    int nspin_ = 1;
    bool gamma_only_ = false;
    bool domag_ = false;
    bool use_gpu_ = false;

#ifdef __CUDA
  public:
    const std::vector<std::shared_ptr<BatchBigGrid>> &get_bgrid_batches() const { return bgrid_batches_; }
    int get_bgrid_batches_num() const { return static_cast<int>(bgrid_batches_.size()); };
    std::shared_ptr<const GintGpuVars> get_gpu_vars() const { return gpu_vars_; };
    int get_dev_id() const { return gpu_vars_->dev_id_; };
    const GridBatchDimensions &get_batch_dimensions() const { return batch_dimensions_; }
    int get_streams_num() const { return streams_num_; };

  private:
    void init_bgrid_batches_(int batch_size);
    std::vector<std::shared_ptr<BatchBigGrid>> bgrid_batches_;
    GridBatchDimensions batch_dimensions_;
    std::shared_ptr<const GintGpuVars> gpu_vars_;
    // More streams can improve parallelism and may speed up grid integration, at the cost of higher GPU memory usage.
    int streams_num_;
#endif
};

} // namespace ModuleGint

#endif // ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_INFO_H
