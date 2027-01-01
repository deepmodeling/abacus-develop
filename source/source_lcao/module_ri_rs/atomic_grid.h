#ifndef ABACUS_RIRS_ATOMIC_GRID_H
#define ABACUS_RIRS_ATOMIC_GRID_H

#include "sparse_ao.h"
#include "source_base/module_math/math_lebedev_laikov.h"
#include "source_base/vector3.h"
#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>


namespace rirs
{
using Vec3d = ModuleBase::Vector3<double>;
using Vec3List = std::vector<Vec3d>;
using AtomImage = std::pair<int, std::array<int, 3>>;

namespace atomic
{
// Use the smallest Lebedev rule integrating the product up to degree 31.
inline Vec3List seed_sites(Vec3d center, int nao, int alpha, int la, int lp, double cutoff)
{
    constexpr int sizes[] = {6, 14, 26, 38, 50, 74, 86, 110, 146, 170, 194, 230, 266, 302, 350};
    const long long degree = 2LL * la + lp + 2;
    constexpr int max_degree = 31;
    if (la < 0 || lp < 0) throw std::invalid_argument("invalid angular momentum");
    if (degree > max_degree) throw std::invalid_argument("unsupported Lebedev degree");
    if (nao <= 0 || alpha <= 0) throw std::invalid_argument("invalid atomic sample count");
    if (!std::isfinite(cutoff) || cutoff <= 0.) throw std::invalid_argument("invalid atomic cutoff");
    const int n = sizes[(degree - 2) / 2];
    ModuleBase::Lebedev_laikov_grid sphere(n);
    sphere.generate_grid_points();
    constexpr size_t seed_factor = 2;
    constexpr size_t min_seed_pts = 30;
    constexpr int min_shells = 8;
    const size_t density = seed_factor * alpha;
    const size_t per_orbital = std::max(min_seed_pts, density);
    const size_t needed = (nao * per_orbital + n - 1) / n;
    const int shell_count = dimension(needed);
    const int shells = std::max(min_shells, shell_count);
    const size_t total = size_t(shells) * n;
    const double denominator = shells + 1.;
    const double log_shells = std::log(denominator);
    Vec3List points;
    points.reserve(total);
    for (size_t i = 1; i <= size_t(shells); ++i)
    {
        const double u = -double(i) / denominator;
        const double r = -cutoff * std::log1p(u) / log_shells;
        for (int j = 0; j < n; ++j)
        {
            const Vec3d point = center + r * sphere.get_grid_coor()[j];
            points.push_back(point);
        }
    }
    return points;
}

inline void pick_site(const Vec3List& points, size_t k, Vec3List& selected,
                      std::vector<bool>& unpicked, RealArray& min_dist2)
{
    selected.push_back(points[k]);
    unpicked[k] = false;
    for (size_t i = 0; i < points.size(); ++i)
    {
        const double squared = (points[i] - points[k]).norm2();
        min_dist2[i] = std::min(min_dist2[i], squared);
    }
}

/// Pivot the orbital product Gram matrix, then fill unsampled regions by farthest point selection.
template<class SamplePhi>
Vec3List pivot_sites(const Vec3List& points, size_t count, SamplePhi sample_phi)
{
    if (points.size() < count) throw std::invalid_argument("Insufficient RI-RS candidates");
    constexpr bool available = true;
    constexpr double zero = 0.;
    constexpr double pivot_tol = 1.e-14;
    const size_t nsites = points.size();
    std::vector<bool> unpicked(nsites, available);
    std::vector<RealArray> phi(nsites);
    RealArray residual(nsites);
    for (size_t i = 0; i < points.size(); ++i)
    {
        phi[i] = sample_phi(i);
        const RealArray& x = phi[i];
        if (x.size() != phi.front().size()) throw std::invalid_argument("AO width");
        const double norm = std::inner_product(x.begin(), x.end(), x.begin(), zero);
        residual[i] = norm * norm;
    }

    Vec3List selected;
    std::vector<RealArray> gram_cols;
    const double infinity = std::numeric_limits<double>::infinity();
    RealArray min_dist2(nsites, infinity);
    // Pivot the product Gram matrix without materializing AO pairs.
    for (size_t j = 0; j < count; ++j)
    {
        size_t k = std::max_element(residual.begin(), residual.end()) - residual.begin();
        if (residual[k] <= pivot_tol) break;
        pick_site(points,k,selected,unpicked,min_dist2);
        RealArray col(nsites);
        const double scale = std::sqrt(residual[k]);
        for (size_t i = 0; i < points.size(); ++i)
        {
            const double dot = std::inner_product(phi[i].begin(), phi[i].end(), phi[k].begin(), zero);
            double v = dot * dot;
            for (const RealArray& prev : gram_cols) v -= prev[i] * prev[k];
            col[i] = v / scale;
            residual[i] -= col[i] * col[i];
        }
        residual[k] = 0;
        gram_cols.push_back(std::move(col));
    }
    while (selected.size() < count)
    {
        size_t k = points.size();
        for (size_t i = 0; i < points.size(); ++i)
        {
            if (!unpicked[i]) continue;
            if (k == nsites || min_dist2[i] > min_dist2[k]) k = i;
        }
        pick_site(points,k,selected,unpicked,min_dist2);
    }
    return selected;
}

/// One NAO shell on the species' uniform radial mesh starting at zero.
struct NaoShell
{
    int l;
    double dr;
    RealArray psi;
};
using NaoShells = std::vector<NaoShell>;

/// Whitened Coulomb moments of ordered orbital pairs.
struct PairMoments
{
    int nao = 0;
    int naux = 0;
    RealArray moments; // column-major, ordered AO pairs by whitened auxiliary
};

/// Require finite NAO values on a common uniform mesh before any interpolation.
void validate_shells(const NaoShells& basis);
/// Construct the small on-site auxiliary space and its three-centre integrals.
PairMoments coulomb_targets(const NaoShells& basis);
/// Evaluate the regularized pair-fit loss and its Cartesian gradient.
double fit_loss(const NaoShells& basis, const PairMoments& targets, const Vec3List& points, Vec3List& gradient);
/// Optimize atom-relative sample positions for one species, in bohr.
Vec3List fit_atom_grid(const NaoShells& basis, int alpha);
#ifdef __MPI
/// Share the owner's offsets or fail collectively before the coordinate reduction.
Vec3List share_atom_grid(const NaoShells& shells, int alpha, bool owner, size_t count, MPI_Comm comm);
#endif
} // namespace atomic
} // namespace rirs
#endif
