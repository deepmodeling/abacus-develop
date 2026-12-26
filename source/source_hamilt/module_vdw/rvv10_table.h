#ifndef RVV10_TABLE_H
#define RVV10_TABLE_H

#include "source_base/cubic_spline.h"

#include <algorithm>
#include <vector>

namespace vdw
{
namespace rvv10
{

// The q lattice and the radial samples of a KernelTable; kernel_table() sets the values. The nodes are
// geometric with a fixed ratio on [qa, qb] and widen outwards, each step by the factor growth, up to qmin and qc.
struct TableGrid
{
    double qmin;   // bohr^-2, first node
    double qa;     // bohr^-2, start of the uniform core
    double qb;     // bohr^-2, end of the uniform core
    int ncore;     // number of core intervals
    double growth; // ratio of successive steps outside the core
    double qc;     // bohr^-2, last node, where q saturates
    int nk;        // number of radial samples, more closely spaced near zero where the transform varies fastest
};

// Position of one density point on the q lattice, found once per evaluation and
// shared by every channel (formulas 3.3-3.4).
struct Cell
{
    int left = 0;       // interval [node(left), node(left + 1)]
    double t = 0.0;     // fractional position in it
    bool inside = true; // false where q was clamped to an end of the lattice
};

// Tabulated kernel of the Roman-Perez--Soler expansion: the q lattice, the cardinal splines P_i(q) and the
// kernel matrix phi_ij(k) of every node pair.
class KernelTable
{
  public:
    explicit KernelTable(const TableGrid &grid);

    int size() const { return nq_; }
    double cutoff() const { return nodes_.back(); }

    // Formulas 3.3-3.4: outside the lattice the nearest end value is kept and
    // the cardinal slopes vanish there (the weight derivative does not).
    Cell locate(const double q) const
    {
        Cell cell;
        const double x = std::max(nodes_.front(), std::min(nodes_.back(), q));
        cell.inside = (x == q);
        const std::vector<double>::const_iterator upper = std::upper_bound(nodes_.begin(), nodes_.end(), x);
        cell.left = std::min(static_cast<int>(upper - nodes_.begin()) - 1, nq_ - 2);
        cell.left = std::max(cell.left, 0);
        cell.t = (x - nodes_[cell.left]) / (nodes_[cell.left + 1] - nodes_[cell.left]);
        return cell;
    }

    // P_i(q) and, if requested, dP_i/dq at a located point.
    double cardinal(const int i, const Cell &cell, double *dp) const
    {
        const int k = cell.left;
        const double t = cell.t;
        const double s = 1.0 - t;
        const double h = nodes_[k + 1] - nodes_[k];
        const double sk = slopes_[k * nq_ + i];
        const double sk1 = slopes_[(k + 1) * nq_ + i];
        const double yk = (i == k) ? 1.0 : 0.0;
        const double yk1 = (i == k + 1) ? 1.0 : 0.0;
        if (dp)
        {
            *dp =
                cell.inside ? 6.0 * t * s * (yk1 - yk) / h + sk * s * (1.0 - 3.0 * t) + sk1 * t * (3.0 * t - 2.0) : 0.0;
        }
        return yk * s * s * (1.0 + 2.0 * t) + yk1 * t * t * (3.0 - 2.0 * t) + h * t * s * (sk * s - sk1 * t);
    }

    // Kernel matrix phi_ij(k) and, if slope is given, d phi_ij / dk (formulas 3.1, 4.1).
    void matrix(const double k, double *value, double *slope) const;

  private:
    // Radial samples in z = k/sqrt(q_high): denser near zero, where unlike pairs
    // peak; beyond z = 40 the transform is below exp(-40) and taken as zero.
    static constexpr double zmax_ = 40.0;
    static constexpr double zscale_ = 0.125;
    static std::vector<double> radial_grid(const int nk);
    std::vector<double> nodes_;
    int nq_;
    std::vector<double> length_; // q^-1/2
    std::vector<double> volume_; // q^-3/2
    std::vector<double> slopes_; // [k * nq + i]: dP_i/dq at node k
    std::vector<double> z_;
    ModuleBase::CubicSpline transform_;
    std::vector<int> pairs_;
};

// The table depends on the lattice only, not on b or C; it is built once per process.
const KernelTable &kernel_table();

} // namespace rvv10
} // namespace vdw

#endif // RVV10_TABLE_H
