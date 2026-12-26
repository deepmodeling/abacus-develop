#ifndef ABACUS_RIRS_LOCAL_METRIC_H
#define ABACUS_RIRS_LOCAL_METRIC_H

#include "local_domains.h"
#include "source_basis/module_ao/orb_atomic_lm.h"
#include <vector>

namespace rirs
{
namespace linear
{
using LocalBasis = std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>;
using SparseBlocks = std::vector<std::vector<Row>>;

/// Screened Gamma metric of bare auxiliary orbitals, tabulated once per ionic step.
class LocalMetric
{
  public:
    /// Tabulate the radial transforms and nonzero real Gaunt coefficients by species pair.
    void tabulate(const LocalBasis& basis, double omega, double qmax);

    /// Sum periodic two-center integrals into the locally owned column-major blocks.
    void local_v_metric(const Geometry& g, const LinearLayout& layout, SparseBlocks& metric) const;

    /// Contract the same integrals' Cartesian and strain derivatives with the local adjoint.
    Row derivative(const Geometry& g, const LinearLayout& layout, const SparseBlocks& adjoint, bool strain) const;

  private:
    struct Coupling
    {
        int row;
        int col;
        int lm;
        double gaunt;
    };
    struct Channel
    {
        int l;
        int first;
        int end;
    };
    struct Pair
    {
        double radius = 0.;
        int lmax = 0;
        std::vector<Coupling> terms;
        std::vector<Channel> channels;
        Row samples;
    };
    std::vector<std::vector<Pair>> pairs;
    double dr = 0.;

    void contract(const Geometry& g, const LinearLayout& layout, SparseBlocks* metric,
                  const SparseBlocks* adjoint, Row& response) const;
};
} // namespace linear
} // namespace rirs
#endif
