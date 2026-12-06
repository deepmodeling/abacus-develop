#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_PHI_OPERATOR_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_PHI_OPERATOR_H

#include "big_grid.h"
#include "gint_dm_layout.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include <memory>
#include <utility>
#include <vector>

namespace ModuleGint
{

/**
 * @brief The class phiOperator is used to perform operations on the wave function matrix phi, dphi, etc.
 *
 * In fact, the variables and functions of this class could be placed in the BigGrid class, but the lifecycle of the
 * BigGrid class is relatively long. We do not want the BigGrid to contain too many member variables, as this could lead
 * to excessive memory usage. Therefore, we separate this class out, so it can be destroyed after use.
 */
class PhiOperator
{
  public:
    enum class TriPart
    {
        Upper,
        Lower,
        Full
    };

    // constructor
    PhiOperator() = default;

    // set the big grid that the phiOperator is associated with
    void set_bgrid(std::shared_ptr<const BigGrid> biggrid);

    // getter
    int get_rows() const { return rows_; }
    int get_cols() const { return cols_; }

    // get phi of the big grid
    // the dimension of phi is num_mgrids * (\sum_{i=0}^{atoms_->size()} atoms_[i]->nw)
    template <typename T>
    void set_phi(T *phi) const;

    // get phi and the gradient of phi of the big grid
    // the dimension of phi and dphi is num_mgrids * (\sum_{i=0}^{atoms_->size()} atoms_[i]->nw)
    // if you do not need phi, you can set phi to nullptr.
    void set_phi_dphi(
        double *phi,
        double *dphi_x,
        double *dphi_y,
        double *dphi_z) const;

    // get the hessian of the wave function values of the big grid
    // the dimension of ddphi is num_mgrids * (\sum_{i=0}^{atoms_->size()} atoms_[i]->nw)
    void set_ddphi(
        double *ddphi_xx,
        double *ddphi_xy,
        double *ddphi_xz,
        double *ddphi_yy,
        double *ddphi_yz,
        double *ddphi_zz) const;

    // phi_dm(ir,iwt_2) = \sum_{iwt_1} phi(ir,iwt_1) * dm(iwt_1,iwt_2)
    // The phi_dm output is always double regardless of Tin: this keeps the
    // downstream phi_dot_phi reading a uniform fp64 right-hand side. When
    // Tin=float the GEMM still runs in fp32 (K is small ~10, so per-call
    // accumulation in fp32 is fine); only the final write into phi_dm casts
    // to double.
    template <typename Tin>
    void phi_mul_dm(
        const Tin *const phi,      // phi(ir,iwt)
        const HContainer<Tin> &dm, // dm(iwt_1,iwt_2)
        const bool is_symm,
        double *const phi_dm) const; // phi_dm(ir,iwt)

    // Read packed values using block offsets from the grid-local layout.
    template <typename T>
    void phi_mul_dm(const T *phi, const GridDmLayout &dm_layout, const T *dm_values,
                    bool is_symm, double *phi_dm) const;

    // result(ir,iwt) = phi(ir,iwt) * vl(ir)
    template <typename T>
    void phi_mul_vldr3(
        const T *const vl, // vl(ir)
        const T dr3,
        const T *const phi,     // phi(ir,iwt)
        T *const result) const; // result(ir,iwt)

    // hr(iwt_i,iwt_j) = \sum_{ir} phi_i(ir,iwt_i) * phi_i(ir,iwt_j)
    // this is a thread-safe function.
    // The accumulator hr is always double: when Tin=float we want fp32 multiplies
    // but fp64 accumulation across many biggrids to avoid catastrophic precision loss.
    template <typename Tin>
    void phi_mul_phi(
        const Tin *const phi_i, // phi_i(ir,iwt)
        const Tin *const phi_j, // phi_j(ir,iwt)
        HContainer<double> &hr, // hr(iwt_i,iwt_j)
        const TriPart part) const;

    template <typename Tin>
    void phi_mul_phi(const Tin *phi_i, const Tin *phi_j, const HContainer<double> &hr_layout,
                     double *hr_values, TriPart part) const;

    // rho(ir) = \sum_{iwt} \phi_i(ir,iwt) * \phi_j(ir,iwt)
    // phi_j is always double-typed (it is the output of phi_mul_dm, which now
    // accumulates into a double buffer regardless of Tin). The inner dot
    // product is accumulated in double too: fp32 phi_i + fp64 phi_j → fp64.
    template <typename Tin>
    void phi_dot_phi(
        const Tin *const phi_i,    // phi_i(ir,iwt)
        const double *const phi_j, // phi_j(ir,iwt)
        double *const rho) const;  // rho(ir)

    void phi_dot_dphi(
        const double *phi,
        const double *dphi_x,
        const double *dphi_y,
        const double *dphi_z,
        ModuleBase::matrix *fvl) const;

    void phi_dot_dphi_r(
        const double *phi,
        const double *dphi_x,
        const double *dphi_y,
        const double *dphi_z,
        ModuleBase::matrix *svl) const;

    void cal_env_gamma(
        const double *phi,
        const double *wfc,
        const vector<int> &trace_lo,
        double *rho) const;

    void cal_env_k(
        const double *phi,
        const std::complex<double> *wfc,
        const vector<int> &trace_lo,
        const int ik,
        const int npol,
        const std::vector<Vec3d> &kvec_d,
        const int grid_size,
        std::complex<double> *wfc_r) const;

    // Whether the two atom images share any sampling point in the current big grid.
    bool has_grid_overlap(int a, int b) const
    {
        const std::pair<int, int>& range = get_atom_pair_start_end_idx_(a, b);
        return range.first <= range.second;
    }

  private:
    template <typename T, typename Lookup>
    void phi_mul_dm_impl(const T *phi, const Lookup &lookup, bool is_symm, double *phi_dm) const;

    void init_atom_pair_idx_();

    // get the index of the first and the last meshgrid that both atom a and atom b affect
    // Note that atom_pair_range_ only stores the cases where a <= b, so this function is needed to retrieve the value
    const std::pair<int, int> &get_atom_pair_start_end_idx_(int a, int b) const
    {
        int x = std::min(a, b);
        int y = std::abs(a - b);
        return atom_pair_range_[(2 * biggrid_->get_atoms_num() - x + 1) * x / 2 + y];
    }

    bool is_atom_on_mgrid(int atom_idx, int mgrid_idx) const { return is_atom_on_mgrid_[atom_idx * rows_ + mgrid_idx]; }

    // the row number of the phi matrix
    // rows_ = biggrid_->get_mgrids_num()
    int rows_;

    // the column number of the phi matrix
    // cols_ = biggrid_->get_phi_len()
    int cols_;

    // the local index of the meshgrids
    std::vector<int> mgrid_lidx_;

    // the big grid that the phi matrix is associated with
    std::shared_ptr<const BigGrid> biggrid_;

    // the relative coordinates of the atoms and the meshgrids
    // atom_rcoords_[i][j] is the relative coordinate of the jth meshgrid and the ith atom
    std::vector<std::vector<Vec3d>> atom_rcoords_;

    // record whether the atom affects the meshgrid
    // is_atom_on_mgrid_[i * rows_ + j] = true if the ith atom affects jhe ith meshgrid, otherwise false
    std::vector<bool> is_atom_on_mgrid_;

    // the start index of the phi of each atom
    std::vector<int> atoms_startidx_;

    // the length of phi of each atom
    // atoms_phi_len_[i] = biggrid_->get_atom(i)->get_nw()
    // TODO: remove it
    std::vector<int> atoms_phi_len_;

    // This data structure is used to store the index of the first and last meshgrid affected by each atom pair
    std::vector<std::pair<int, int>> atom_pair_range_;
};

} // namespace ModuleGint

#endif // ABACUS_SOURCE_HAMILT_MODULE_GINT_PHI_OPERATOR_H
