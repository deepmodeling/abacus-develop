#ifndef ABACUS_RIRS_SHARED_SUPPORT_H
#define ABACUS_RIRS_SHARED_SUPPORT_H
#include "static_quadrature.h"
#include <set>

namespace rirs
{
namespace sparse
{
using Site = std::pair<int, int>;
/// Contiguous range in the domain and its original point-owner row labels.
struct Selection
{
    int begin;
    std::vector<int> rows;
};

/// A domain is attached to an integration centre. Its point owners may be
/// translated neighbours. The reverse map is in the point owner's frame.
struct SharedSupport
{
    struct Boundary
    {
        int row;
        int atom;
        Window window;
    };
    using Owners = std::map<Site, Selection>;
    std::vector<Owners> domain;
    std::vector<std::vector<Site>> source;
    std::vector<Row> scales;
    std::vector<std::vector<Boundary>> boundary;

    SharedSupport(const Geometry& g, const Mesh& mesh, const ImageCells& images, const Points& points,
                  int alpha, const StaticOptions& options)
    {
        const int nat = dimension(g.type.size());
        domain.resize(nat);
        source.resize(nat);
        scales.resize(nat);
        boundary.resize(nat);
        for (int a = 0; a < nat; ++a)
        {
            const Point origin = g.centers[g.origins[a]];
            const double r0 = g.ao_radius[g.type[a]];
            const double cut = options.share_fraction*r0;
            const int ta = g.type[a];
            const double radius = options.pair_cutoff(r0,g.grid_radius,g.orders[ta]);
            std::map<Site,std::map<int,Window>> candidates;
            for (size_t id : images.within(g.centers, origin, radius))
            {
                const int b = g.images[id].first;
                const int tb = g.type[b];
                const int extra = std::min(g.orders[ta],g.orders[tb]);
                const double reach = options.pair_cutoff(r0,g.ao_radius[tb],extra);
                const Point bond = g.centers[id]-origin;
                const double distance = bond.norm();
                const Switch pair = options.pair_window(distance,reach);
                if (!pair.value) continue;
                const int t = mesh.index(g.images[id].second);
                std::map<int,Window>& rows = candidates[{b,t}];
                for (int j = 0; j < alpha*g.width(b); ++j)
                {
                    if (id == g.origins[a])
                    {
                        rows[j].merge(1.,Point(),bond);
                        continue;
                    }
                    const Point offset = points[alpha*g.ao[b]+j]-g.centers[g.origins[b]];
                    if (offset.norm() >= g.ao_radius[g.type[b]]) continue;
                    const Point delta = bond+offset;
                    const double r = delta.norm();
                    const Switch point = support_window(r,cut);
                    if (!point.value) continue;
                    Point force;
                    if (point.slope) force -= delta*(pair.value*point.slope/r);
                    if (pair.slope) force -= bond*(point.value*pair.slope/distance);
                    const double value = pair.value*point.value;
                    rows[j].merge(value,force,bond);
                }
            }
            for (const std::pair<const Site,std::map<int,Window>>& owner : candidates)
            {
                if (owner.second.empty()) continue;
                Selection& subset = domain[a][owner.first];
                subset.begin = dimension(scales[a].size());
                for (const std::pair<const int,Window>& row : owner.second)
                {
                    subset.rows.push_back(row.first);
                    if (row.second.weight != 1.)
                    {
                        const int i = dimension(scales[a].size());
                        boundary[a].push_back({i,owner.first.first,row.second});
                    }
                    scales[a].push_back(row.second.weight);
                }
                const int r = mesh.opposite(owner.first.second);
                source[owner.first.first].push_back({a,r});
            }
        }
    }

    // The support and the partition use the same rotating point frame.
    void pullback(int a, const Row& z, const Row& dy, double ridge, Row& forces) const
    {
        const int n = dimension(scales[a].size());
        const int nat = dimension(domain.size());
        for (const Boundary& b : boundary[a])
        {
            const double ds = scale_adjoint(z,dy,b.row,n,b.window.weight,ridge);
            b.window.pullback(nat,a,b.atom,ds,forces);
        }
    }

    /// Gather translated owner samples using a single column per cyclic AO.
    template<class Device>
    Samples samples(int a, const SparseGrid<Device>& sites, const Period& bvk) const
    {
        Samples basis;
        basis.rows = dimension(scales[a].size());
        std::unordered_map<int,int> slots;
        for (const Owners::value_type& entry : domain[a])
        {
            const Samples& s = sites.site(entry.first.first);
            for (int v : s.columns)
            {
                const int col = bvk.shift(v, entry.first.second);
                if (slots.count(col)) continue;
                slots[col] = basis.columns.size();
                basis.columns.push_back(col);
            }
        }
        basis.phi.resize(basis.rows * basis.columns.size());
        for (const Owners::value_type& entry : domain[a])
        {
            const Samples& s = sites.site(entry.first.first);
            const Selection& subset = entry.second;
            for (size_t j = 0; j < s.columns.size(); ++j)
            {
                const int col = bvk.shift(s.columns[j], entry.first.second);
                const double* values = s.phi.data() + j * s.rows;
                double* target = basis.phi.data() + subset.begin + size_t(slots.at(col)) * basis.rows;
                for (int i : subset.rows) *target++ = values[i];
            }
        }
        return basis;
    }

    /// Pull the shared sample adjoint back into the translated owner rows.
    template<class Device>
    void unshare(int c, const SparseGrid<Device>& sites, const Period& bvk, const Samples& fit, const Row& bar,
                 std::vector<Row>& adjoints) const
    {
        std::unordered_map<int,int> slots;
        for (size_t j = 0; j < fit.columns.size(); ++j) slots[fit.columns[j]] = j;
        for (const Owners::value_type& entry : domain[c])
        {
            const int a = entry.first.first;
            const Samples& s = sites.site(a);
            const Selection& subset = entry.second;
            Row& adjoint = adjoints[a];
            adjoint.resize(s.phi.size());
            for (size_t j = 0; j < s.columns.size(); ++j)
            {
                const int col = bvk.shift(s.columns[j], entry.first.second);
                const double* src = bar.data() + subset.begin + size_t(slots.at(col))*fit.rows;
                for (int i : subset.rows) adjoint[i+s.rows*j] += *src++;
            }
        }
    }

    /// The forward and reverse passes use identical periodic masks and slot indices.
    template<class Device>
    Row project(int a, const std::vector<Pair>& neighbors, const Mesh& mesh, const SparseGrid<Device>& sites,
                AtomicGrid<Device>& grid, const Row* seed) const
    {
        const int n = sites.site(a).rows;
        std::deque<Panel<Device>> left;
        for (const Site& src : source[a])
        {
            const int c = src.first;
            const int r = mesh.opposite(src.second);
            const Selection& subset = domain[c].at({a,r});
            left.emplace_back();
            Panel<Device>& panel = left.back();
            panel.atom = c;
            panel.shift = src.second;
            panel.first = subset.begin;
            panel.count = dimension(subset.rows.size());
            panel.rows.load(subset.rows);
        }
        std::map<Site, int> locations;
        std::set<Site> targets;
        int width = 0;
        for (const Pair& pair : neighbors)
        {
            locations[{pair.atom,pair.cell}] = width;
            width += sites.site(pair.atom).rows;
            for (const Site& src : source[pair.atom])
            {
                const int t = mesh.difference(mesh.cells[pair.cell],mesh.cells[mesh.opposite(src.second)]);
                targets.insert({src.first,t});
            }
        }
        grid.green.begin(n,width,seed);
        for (Panel<Device>& panel : left) grid.green.stage(panel);
        for (const Site& dst : targets)
        {
            const int d = dst.first;
            std::vector<int> columns(scales[d].size(), -1);
            for (const Owners::value_type& entry : domain[d])
            {
                const int t = mesh.difference(mesh.cells[dst.second],mesh.cells[mesh.opposite(entry.first.second)]);
                const std::map<Site,int>::const_iterator pos = locations.find({entry.first.first,t});
                if (pos == locations.end()) continue;
                int j = entry.second.begin;
                for (int i : entry.second.rows) columns[j++] = pos->second + i;
            }
            for (bool far : {false,true})
            {
                bool started = false;
                for (const Panel<Device>& panel : left)
                {
                    const int r = mesh.difference(mesh.cells[dst.second],mesh.cells[panel.shift]);
                    const std::vector<Separation> images = grid.images(panel.atom,d,r,far);
                    if (images.empty()) continue;
                    if (!started) grid.green.start(d,far,columns);
                    started = true;
                    grid.green.interact(panel,d,far,images);
                }
                if (started) grid.green.finish(columns);
            }
        }
        if (!seed) return grid.green.read();
        for (const Panel<Device>& panel : left) grid.green.deposit(panel);
        return {};
    }
};
}
}
#endif
