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
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>


namespace rirs
{
using Point = ModuleBase::Vector3<double>;
using Points = std::vector<Point>;
using Image = std::pair<int, std::array<int, 3>>;

namespace atomic
{
// Use the smallest Lebedev rule integrating the product up to degree 31.
inline Points candidates(Point center, int nao, int alpha, int la, int lp, double cutoff)
{
    constexpr int sizes[] = {6, 14, 26, 38, 50, 74, 86, 110, 146, 170, 194, 230, 266, 302, 350};
    const long long degree = 2LL * la + lp + 2;
    if (degree > 31 || la < 0 || lp < 0 || nao <= 0 || alpha <= 0 || !std::isfinite(cutoff) || cutoff <= 0.)
        throw std::invalid_argument("invalid atomic grid");
    const int n = sizes[(degree - 2) / 2];
    ModuleBase::Lebedev_laikov_grid sphere(n);
    sphere.generate_grid_points();
    const size_t density = size_t(2) * alpha;
    const size_t per_orbital = std::max<size_t>(30, density);
    const size_t needed = (nao * per_orbital + n - 1) / n;
    const int shell_count = dimension(needed);
    const int shells = std::max(8, shell_count);
    const size_t total = size_t(shells) * n;
    const double denominator = shells + 1.;
    const double log_shells = std::log(denominator);
    Points points;
    points.reserve(total);
    for (size_t i = 1; i <= size_t(shells); ++i)
    {
        const double u = -double(i) / denominator;
        const double r = -cutoff * std::log1p(u) / log_shells;
        for (int j = 0; j < n; ++j)
        {
            const Point point = center + r * sphere.get_grid_coor()[j];
            points.push_back(point);
        }
    }
    return points;
}

/// Pivot the orbital product Gram matrix, then fill unsampled regions by farthest point selection.
template<class Evaluate>
Points select(const Points& points, size_t count, Evaluate evaluate)
{
    if (points.size() < count) throw std::invalid_argument("Insufficient RI-RS candidates");
    std::vector<bool> owned(points.size(),true);
    std::vector<Row> phi(points.size());
    Row residual(points.size());
    for (size_t i = 0; i < points.size(); ++i)
    {
        phi[i] = evaluate(i);
        const Row& x = phi[i];
        if (x.size() != phi.front().size()) throw std::invalid_argument("AO width");
        const double norm = std::inner_product(x.begin(), x.end(), x.begin(), 0.);
        residual[i] = norm * norm;
    }

    Points result;
    std::vector<Row> columns;
    Row distance(points.size(), std::numeric_limits<double>::infinity());
    const std::function<void(size_t)> take = [&](size_t k) {
        result.push_back(points[k]);
        owned[k] = false;
        for (size_t i = 0; i < points.size(); ++i)
        {
            const double squared = (points[i] - points[k]).norm2();
            distance[i] = std::min(distance[i], squared);
        }
    };
    // Pivot the product Gram matrix without materializing AO pairs.
    for (size_t j = 0; j < count; ++j)
    {
        size_t k = std::max_element(residual.begin(), residual.end()) - residual.begin();
        if (residual[k] <= 1e-14) break;
        take(k);
        Row col(points.size());
        const double scale = std::sqrt(residual[k]);
        for (size_t i = 0; i < points.size(); ++i)
        {
            const double dot = std::inner_product(phi[i].begin(), phi[i].end(), phi[k].begin(), 0.);
            double v = dot * dot;
            for (const Row& prev : columns) v -= prev[i] * prev[k];
            col[i] = v / scale;
            residual[i] -= col[i] * col[i];
        }
        residual[k] = 0;
        columns.push_back(std::move(col));
    }
    while (result.size() < count)
    {
        size_t k = points.size();
        for (size_t i = 0; i < points.size(); ++i)
            if (owned[i] && (k == points.size() || distance[i] > distance[k])) k = i;
        take(k);
    }
    return result;
}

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
