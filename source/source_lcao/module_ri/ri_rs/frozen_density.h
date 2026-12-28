#ifndef ABACUS_RIRS_FROZEN_DENSITY_H
#define ABACUS_RIRS_FROZEN_DENSITY_H

#include "bloch.h"
#include "source_base/module_external/lapack_connector.h"
#include <istream>
#include <set>
#include <sstream>

namespace rirs
{
namespace bands
{
/// Recover the integration mesh independently of the NSCF path from ABACUS KPT.info.
inline Mesh ground_mesh(std::istream& input)
{
    std::string line;
    std::getline(input, line);
    const size_t equal = line.find('=');
    int count = 0;
    if (equal == std::string::npos || !(std::istringstream(line.substr(equal + 1)) >> count) || count <= 0)
        throw std::invalid_argument("missing SCF mesh size in KPT.info");
    std::getline(input, line);
    if (line.find("DIRECT COORDINATES") == std::string::npos)
        throw std::invalid_argument("missing direct coordinates in SCF KPT.info");
    std::getline(input, line);
    Points points;
    double weight = 0.;
    for (int k = 0; k < count; ++k)
    {
        int index = 0;
        Point p;
        double w = 0.;
        if (!(input >> index >> p.x >> p.y >> p.z >> w) || index != k + 1 || !std::isfinite(w))
            throw std::invalid_argument("invalid k point in SCF KPT.info");
        if (k && w != weight) throw std::invalid_argument("RI-RS requires a uniform SCF mesh");
        weight = w;
        points.push_back(p);
    }
    const CellIndex period = explicit_period(points, count, count);
    // KPT.info rounds direct coordinates to eight decimal places. Restore exact half shifts.
    constexpr double precision = 1.e-8;
    Point origin;
    for (int axis = 0; axis < 3; ++axis)
    {
        const double turns = points.front()[axis] * period[axis];
        origin[axis] = .5 * std::round(2 * turns) / period[axis];
    }
    const Mesh mesh(period, origin);
    std::set<int> seen;
    for (const Point& p : points)
    {
        CellIndex cell;
        for (int j = 0; j < 3; ++j)
        {
            const double q = p[j] - mesh.origin[j];
            cell[j] = std::lround(q * period[j]);
            if (std::abs(q - double(cell[j]) / period[j]) > precision)
                throw std::invalid_argument("SCF D(R) requires a time-reversal paired uniform k mesh");
        }
        if (!seen.insert(mesh.index(cell)).second) throw std::invalid_argument("duplicate SCF k point");
    }
    return mesh;
}

/// Take one representative per Born-von Karman cell. DMR contains repeated images at the AO cutoff.
template<class Spin>
Matrix density_at(const Spin& spin, const std::vector<int>& ao, const Mesh& mesh, const Point& k)
{
    const int m = ao.back();
    Matrix d(size_t(m)*m);
    for (const typename Spin::value_type& left : spin)
    {
        const int a = left.first;
        std::set<std::pair<int, int>> seen;
        for (const typename Spin::mapped_type::value_type& right : left.second)
        {
            const int b = right.first.first;
            const CellIndex& r = right.first.second;
            const int cell = mesh.index(r);
            if (!seen.emplace(b, cell).second) continue;
            const Complex phase = Mesh::phase(k, r);
            for (int j = 0; j < ao[b+1]-ao[b]; ++j)
                for (int i = 0; i < ao[a+1]-ao[a]; ++i)
                    d[ao[a]+i + size_t(m)*(ao[b]+j)] += phase*right.second(i,j);
        }
    }
    return d;
}

/// Factor D = C C^H in the AO basis. Columns of C already include fractional occupations.
inline Matrix occupied_factor(Matrix d, int m, double entry_error)
{
    Row occupations(m);
    constexpr int block = 32; // LAPACK blocked Hermitian tridiagonalization.
    const int length = (block+1)*m;
    Matrix work(length);
    Row scratch(3*m);
    int info = 0;
    zheev_("V", "U", &m, d.data(), &m, occupations.data(), work.data(), &length, scratch.data(), &info);
    if (info || !std::isfinite(occupations.back())) throw std::runtime_error("RI-RS frozen density eigensolve failed");
    // Bound the spectral perturbation by the maximum absolute row sum of the CSR error.
    const double floor = m * entry_error;
    if (occupations.front() < -floor) throw std::invalid_argument("indefinite SCF D(R), check out_dmr precision and mesh");
    Matrix c;
    for (int i = 0; i < m; ++i)
    {
        if (occupations[i] <= floor) continue;
        const double scale = std::sqrt(occupations[i]);
        for (int j = 0; j < m; ++j) c.push_back(scale*d[j+size_t(m)*i]);
    }
    return c;
}
} // namespace bands
} // namespace rirs
#endif
