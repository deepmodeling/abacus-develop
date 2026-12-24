#ifndef ABACUS_RIRS_GRID_H
#define ABACUS_RIRS_GRID_H
#include "matrix_extent.h"
#include "source_base/math_lebedev_laikov.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace rirs
{
using Point = ModuleBase::Vector3<double>;
using Points = std::vector<Point>;
using Row = std::vector<double>;
using Image = std::pair<int,std::array<int,3>>;

inline Points candidates(Point center, int nao, int alpha, int la, int lp, double cutoff)
{
    const int degree = 2 * la + lp + 2;
    constexpr int sizes[] = {6,14,26,38,50,74,86,110,146,170,194,230,266,302,350};
    if (degree > 31 || nao <= 0 || alpha <= 0 || cutoff <= 0)
        throw std::invalid_argument("invalid atomic grid");
    int n = sizes[std::max(0, (degree - 2) / 2)];
    ModuleBase::Lebedev_laikov_grid sphere(n);
    sphere.generate_grid_points();
    const size_t per_orbital = std::max<size_t>(30, size_t(2) * alpha);
    const size_t needed = (nao * per_orbital + n - 1) / n;
    const int shells = std::max(8, dimension(needed));
    Points points;
    for (size_t i = 1; i <= size_t(shells); ++i)
    {
        double r = -cutoff * std::log1p(-double(i)/(shells+1.)) / std::log(shells+1.);
        for (int j = 0; j < n; ++j)
            points.push_back(center + r * sphere.get_grid_coor()[j]);
    }
    return points;
}

inline bool owns_point(const Points& images,size_t atom,Point p)
{
    const double d=(p-images[atom]).norm2();
    for(size_t i=0;i<images.size();++i)
    {
        double delta=(p-images[i]).norm2()-d;
        if(delta < -1e-12 || (std::abs(delta)<=1e-12 && i<atom)) return false;
    }
    return true;
}

// Images include the target and every competitor within twice the grid radius.
template<class Evaluate>
Points select(const Points& images, size_t atom, const Points& points, size_t count, Evaluate evaluate)
{
    const Point a = images.at(atom);
    double nearest = std::numeric_limits<double>::infinity();
    for (const Point& b : images)
        if ((a-b).norm2() > 0) nearest = std::min(nearest, (a-b).norm());
    std::vector<size_t> cluster;
    for (size_t i = 0; i < images.size(); ++i)
        if ((images[i]-a).norm() <= 1.4 * nearest) cluster.push_back(i);

    std::vector<Row> phi;
    std::vector<bool> owned;
    Row residual;
    for (const Point& p : points)
    {
        owned.push_back(owns_point(images,atom,p));
        phi.push_back(evaluate(p, cluster));
        const Row& x = phi.back();
        if (x.size() != phi.front().size()) throw std::invalid_argument("AO width");
        double norm = std::inner_product(x.begin(), x.end(), x.begin(), 0.);
        residual.push_back(norm*norm);
    }
    if (size_t(std::count(owned.begin(), owned.end(), true)) < count)
        throw std::runtime_error("insufficient Voronoi candidates");

    Points result;
    std::vector<Row> columns;
    Row distance(points.size(), std::numeric_limits<double>::infinity());
    const std::function<void(size_t)> take = [&](size_t k) {
        result.push_back(points[k]);
        owned[k] = false;
        for (size_t i = 0; i < points.size(); ++i)
            distance[i] = std::min(distance[i], (points[i]-points[k]).norm2());
    };
    // Pivot the product Gram matrix without materializing AO pairs.
    for (size_t j = 0; j < count; ++j)
    {
        size_t k = std::max_element(residual.begin(), residual.end()) - residual.begin();
        if (residual[k] <= 1e-14) break;
        if (owned[k]) take(k);
        Row col(points.size());
        double scale = std::sqrt(residual[k]);
        for (size_t i = 0; i < points.size(); ++i)
        {
            double dot = std::inner_product(phi[i].begin(), phi[i].end(), phi[k].begin(), 0.);
            double v = dot*dot;
            for (const Row& prev : columns) v -= prev[i]*prev[k];
            col[i] = v / scale;
            residual[i] -= col[i]*col[i];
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
