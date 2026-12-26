#ifndef ABACUS_RIRS_SAMPLING_POINTS_H
#define ABACUS_RIRS_SAMPLING_POINTS_H

#include "distribution.h"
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

// Bin explicit lattice images in Cartesian space. Sorting the short query
// result preserves the tie breaking of orbital selection at cell faces.
class ImageCells
{
    using Bin = std::array<int, 3>;
    struct Hash
    {
        size_t operator()(const Bin& bin) const
        {
            return size_t(bin[0]) * 73856093u ^ size_t(bin[1]) * 19349663u ^ size_t(bin[2]) * 83492791u;
        }
    };
    using Buckets = std::unordered_map<Bin, std::vector<size_t>, Hash>;
    Buckets buckets;
    double width;

    Bin index(const Point& point) const
    {
        Bin bin;
        for (int axis = 0; axis < 3; ++axis)
        {
            const double coordinate = point[axis] / width;
            const double x = std::floor(coordinate);
            if (!(x > INT_MIN && x < INT_MAX)) throw std::out_of_range("RI-RS image bin");
            bin[axis] = static_cast<int>(x);
        }
        return bin;
    }

  public:
    ImageCells(const Points& sites, double spacing) : width(spacing)
    {
        if (!(width > 0.) || !std::isfinite(width)) throw std::invalid_argument("RI-RS bin width");
        for (size_t i = 0; i < sites.size(); ++i)
        {
            const Bin bin = index(sites[i]);
            buckets[bin].push_back(i);
        }
    }

    // Stop on the first matching site. The caller decides the precise distance test.
    template<class Match>
    bool any(const Point& point, double radius, const Match& match) const
    {
        if (!(radius >= 0.)) throw std::invalid_argument("RI-RS image radius");
        const Point span(radius, radius, radius);
        const Point lower = point - span;
        const Point upper = point + span;
        const Bin first = index(lower);
        const Bin last = index(upper);
        for (int i = first[0]; i <= last[0]; ++i)
            for (int j = first[1]; j <= last[1]; ++j)
                for (int k = first[2]; k <= last[2]; ++k)
                {
                    const Bin bin = {i, j, k};
                    const Buckets::const_iterator it = buckets.find(bin);
                    if (it == buckets.end()) continue;
                    for (size_t id : it->second)
                        if (match(id)) return true;
                }
        return false;
    }

    std::vector<size_t> within(const Points& sites, const Point& point, double radius) const
    {
        std::vector<size_t> images;
        any(point, radius, [&](size_t id) {
            if ((sites[id] - point).norm() <= radius) images.push_back(id);
            return false;
        });
        std::sort(images.begin(), images.end());
        return images;
    }
};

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

// Preserve the original image order for Voronoi ties, including across bin faces.
struct CloserImage
{
    const Points& images;
    size_t atom;
    Point p;
    double d;

    bool operator()(size_t i) const
    {
        const double delta = (p - images[i]).norm2() - d;
        return delta < -1.e-12 || (std::abs(delta) <= 1.e-12 && i < atom);
    }
};

// Limit the search to the tie-inclusive sphere in the local fit.
inline bool owns_point(const Points& images, const ImageCells* cells, size_t atom, Point p)
{
    const double d = (p - images[atom]).norm2();
    const CloserImage closer{images, atom, p, d};
    if (cells)
    {
        const double radius = std::sqrt(d + 1.e-12) + 1.e-12;
        return !cells->any(p, radius, closer);
    }
    for (size_t i = 0; i < images.size(); ++i)
        if (closer(i)) return false;
    return true;
}

// Pivot on the full pool, including images outside the owner's Voronoi cell.
// Only owned pivots can enter the grid. An empty selection requests refinement.
template<class Evaluate>
Points select(const Points& images, const ImageCells* cells, size_t atom, const Points& points,
              size_t count, Evaluate evaluate)
{
    const Point a = images.at(atom);
    std::vector<bool> owned(points.size());
    size_t available = 0;
    for (size_t i = 0; i < points.size(); ++i)
    {
        owned[i] = owns_point(images, cells, atom, points[i]);
        if (owned[i]) ++available;
    }
    if (available < count) return {};

    double nearest = std::numeric_limits<double>::infinity();
    for (const Point& b : images)
    {
        const double length = (a - b).norm();
        if (length > 0.) nearest = std::min(nearest, length);
    }
    std::vector<size_t> cluster;
    if (cells)
    {
        const double reach = std::isfinite(nearest) ? 1.4 * nearest : 0.;
        cluster = cells->within(images, a, reach);
    }
    else
        for (size_t i = 0; i < images.size(); ++i)
            if ((images[i] - a).norm() <= 1.4 * nearest) cluster.push_back(i);

    std::vector<Row> phi(points.size());
    Row residual(points.size());
    for (size_t i = 0; i < points.size(); ++i)
    {
        phi[i] = evaluate(points[i], cluster);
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
        if (owned[k]) take(k);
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
} // namespace rirs
#endif
