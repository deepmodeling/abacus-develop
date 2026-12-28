#ifndef ABACUS_RIRS_ATOMIC_GRID_H
#define ABACUS_RIRS_ATOMIC_GRID_H

#include "sampling_points.h"

namespace rirs
{
namespace atomic
{
/// One NAO shell on the species' uniform radial mesh starting at zero.
struct Shell
{
    int l;
    double dr;
    Row psi;
};
using Basis = std::vector<Shell>;

/// Whitened Coulomb moments of ordered orbital pairs.
struct Targets
{
    int nao = 0;
    int naux = 0;
    Row moments; // column-major, ordered AO pairs by whitened auxiliary
};

/// Require finite NAO values on a common uniform mesh before any interpolation.
void validate_shells(const Basis& basis);
/// Construct the small on-site auxiliary space and its three-centre integrals.
Targets coulomb_targets(const Basis& basis);
/// Evaluate the regularized pair-fit loss and its Cartesian gradient.
double fit_loss(const Basis& basis, const Targets& targets, const Points& points, Points& gradient);
/// Optimize atom-relative sample positions for one species, in bohr.
Points generate(const Basis& basis, int alpha);
#ifdef __MPI
/// Share the owner's offsets or fail collectively before the coordinate reduction.
Points shared_grid(const Basis& shells, int alpha, bool owner, size_t count, MPI_Comm comm);
#endif
} // namespace atomic
} // namespace rirs
#endif
