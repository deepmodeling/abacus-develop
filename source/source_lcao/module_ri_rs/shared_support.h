#ifndef ABACUS_RIRS_SHARED_SUPPORT_H
#define ABACUS_RIRS_SHARED_SUPPORT_H
#include "static_quadrature.h"
#include <set>

namespace rirs
{
namespace sparse
{
using ImageSite = std::pair<int, int>;
/// Contiguous range in the domain and its original point-owner row labels.
struct Selection
{
    int begin;
    std::vector<int> rows;
};

/// A domain is attached to an integration centre. Its point owners may be
/// translated neighbours. The reverse map is in the point owner's frame.
struct FitDomains
{
    struct WindowEdge
    {
        int row;
        int atom;
        PairWindow window;
    };
    using Owners = std::map<ImageSite, Selection>;
    std::vector<Owners> domain;
    std::vector<std::vector<ImageSite>> row_origins;
    std::vector<RealArray> scales;
    std::vector<std::vector<WindowEdge>> boundary;

    FitDomains(const AtomGeometry& geom, const BvkMesh& mesh, const ImageBins& images, const Vec3List& points,
                  int alpha, const FitOptions& options)
    {
        const int nat = dimension(geom.type.size());
        domain.resize(nat);
        row_origins.resize(nat);
        scales.resize(nat);
        boundary.resize(nat);
        for (int iat = 0; iat < nat; ++iat)
        {
            const Vec3d origin = geom.centers[geom.origins[iat]];
            const double r0 = geom.ao_radius[geom.type[iat]];
            const double cut = options.share_fraction*r0;
            const int ta = geom.type[iat];
            const double radius = options.pair_cutoff(r0,geom.grid_radius,geom.orders[ta]);
            std::map<ImageSite,std::map<int,PairWindow>> candidates;
            for (size_t id : images.within(geom.centers, origin, radius))
            {
                const int jat = geom.images[id].first;
                const int tb = geom.type[jat];
                const int extra = std::min(geom.orders[ta],geom.orders[tb]);
                const double reach = options.pair_cutoff(r0,geom.ao_radius[tb],extra);
                const Vec3d bond = geom.centers[id]-origin;
                const double distance = bond.norm();
                const Switch pair = options.pair_window(distance,reach);
                if (!pair.value) continue;
                const int t = mesh.index(geom.images[id].second);
                std::map<int,PairWindow>& rows = candidates[{jat,t}];
                for (int j = 0; j < alpha*geom.width(jat); ++j)
                {
                    if (id == geom.origins[iat])
                    {
                        rows[j].merge(1.,Vec3d(),bond);
                        continue;
                    }
                    const Vec3d offset = points[alpha*geom.ao[jat]+j]-geom.centers[geom.origins[jat]];
                    if (offset.norm() >= geom.ao_radius[geom.type[jat]]) continue;
                    const Vec3d delta = bond+offset;
                    const double r = delta.norm();
                    const Switch point = support_window(r,cut);
                    if (!point.value) continue;
                    Vec3d force;
                    if (point.slope) force -= delta*(pair.value*point.slope/r);
                    if (pair.slope) force -= bond*(point.value*pair.slope/distance);
                    const double value = pair.value*point.value;
                    rows[j].merge(value,force,bond);
                }
            }
            for (const std::pair<const ImageSite,std::map<int,PairWindow>>& owner : candidates)
            {
                if (owner.second.empty()) continue;
                Selection& subset = domain[iat][owner.first];
                subset.begin = dimension(scales[iat].size());
                for (const std::pair<const int,PairWindow>& row : owner.second)
                {
                    subset.rows.push_back(row.first);
                    if (row.second.weight != 1.)
                    {
                        const int i = dimension(scales[iat].size());
                        boundary[iat].push_back({i,owner.first.first,row.second});
                    }
                    scales[iat].push_back(row.second.weight);
                }
                const int r = mesh.opposite(owner.first.second);
                row_origins[owner.first.first].push_back({iat,r});
            }
        }
    }

    // The support and the partition use the same rotating point frame.
    void pullback(int iat, const RealArray& z, const RealArray& dy, double ridge, RealArray& forces) const
    {
        const int n = dimension(scales[iat].size());
        const int nat = dimension(domain.size());
        for (const WindowEdge& jat : boundary[iat])
        {
            const double ds = scale_adjoint(z,dy,jat.row,n,jat.window.weight,ridge);
            jat.window.pullback(nat,iat,jat.atom,ds,forces);
        }
    }

    /// Gather translated owner samples using a single column per cyclic AO.
    template<class Device>
    AoSamples samples(int iat, const FockGrid<Device>& sites, const BvkPeriod& bvk) const
    {
        AoSamples basis;
        basis.rows = dimension(scales[iat].size());
        std::unordered_map<int,int> slots;
        for (const Owners::value_type& entry : domain[iat])
        {
            const AoSamples& s = sites.site(entry.first.first);
            for (int v : s.columns)
            {
                const int col = bvk.shift(v, entry.first.second);
                if (slots.count(col)) continue;
                slots[col] = basis.columns.size();
                basis.columns.push_back(col);
            }
        }
        basis.phi.resize(basis.rows * basis.columns.size());
        for (const Owners::value_type& entry : domain[iat])
        {
            const AoSamples& s = sites.site(entry.first.first);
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
    void scatter_dphi(int c, const FockGrid<Device>& sites, const BvkPeriod& bvk, const AoSamples& fit, const RealArray& bar,
                 std::vector<RealArray>& adjoints) const
    {
        std::unordered_map<int,int> slots;
        for (size_t j = 0; j < fit.columns.size(); ++j) slots[fit.columns[j]] = j;
        for (const Owners::value_type& entry : domain[c])
        {
            const int iat = entry.first.first;
            const AoSamples& s = sites.site(iat);
            const Selection& subset = entry.second;
            RealArray& adjoint = adjoints[iat];
            adjoint.resize(s.phi.size());
            for (size_t j = 0; j < s.columns.size(); ++j)
            {
                const int col = bvk.shift(s.columns[j], entry.first.second);
                const double* dphi_col = bar.data() + subset.begin + size_t(slots.at(col))*fit.rows;
                for (int i : subset.rows) adjoint[i+s.rows*j] += *dphi_col++;
            }
        }
    }

    /// The forward and reverse passes use identical periodic masks and slot indices.
    template<class Device>
    RealArray project(int iat, const std::vector<ImagePair>& neighbors, const BvkMesh& mesh, const FockGrid<Device>& sites,
                AtomQuadrature<Device>& atom_quad, const RealArray* seed) const
    {
        const int n = sites.site(iat).rows;
        std::deque<ChargePanel<Device>> left;
        for (const ImageSite& left_owner : row_origins[iat])
        {
            const int c = left_owner.first;
            const int r = mesh.opposite(left_owner.second);
            const Selection& subset = domain[c].at({iat,r});
            left.emplace_back();
            ChargePanel<Device>& panel = left.back();
            panel.atom = c;
            panel.shift = left_owner.second;
            panel.first = subset.begin;
            panel.count = dimension(subset.rows.size());
            panel.rows.load(subset.rows);
        }
        std::map<ImageSite, int> locations;
        std::set<ImageSite> targets;
        int width = 0;
        for (const ImagePair& pair : neighbors)
        {
            locations[{pair.atom,pair.cell}] = width;
            width += sites.site(pair.atom).rows;
            for (const ImageSite& left_owner : row_origins[pair.atom])
            {
                const int t = mesh.difference(mesh.cells[pair.cell],mesh.cells[mesh.opposite(left_owner.second)]);
                targets.insert({left_owner.first,t});
            }
        }
        atom_quad.green.begin(n,width,seed);
        for (ChargePanel<Device>& panel : left) atom_quad.green.stage(panel);
        for (const ImageSite& right_owner : targets)
        {
            const int d = right_owner.first;
            std::vector<int> columns(scales[d].size(), -1);
            for (const Owners::value_type& entry : domain[d])
            {
                const int t = mesh.difference(mesh.cells[right_owner.second],mesh.cells[mesh.opposite(entry.first.second)]);
                const std::map<ImageSite,int>::const_iterator pos = locations.find({entry.first.first,t});
                if (pos == locations.end()) continue;
                int j = entry.second.begin;
                for (int i : entry.second.rows) columns[j++] = pos->second + i;
            }
            for (bool far : {false,true})
            {
                bool started = false;
                for (const ChargePanel<Device>& panel : left)
                {
                    const int r = mesh.difference(mesh.cells[right_owner.second],mesh.cells[panel.shift]);
                    const std::vector<Separation> images = atom_quad.images(panel.atom,d,r,far);
                    if (images.empty()) continue;
                    if (!started) atom_quad.green.begin_pair(d,far,columns);
                    started = true;
                    atom_quad.green.interact(panel,d,far,images);
                }
                if (started) atom_quad.green.finish(columns);
            }
        }
        if (!seed) return atom_quad.green.read();
        for (const ChargePanel<Device>& panel : left) atom_quad.green.deposit(panel);
        return {};
    }
};
}
}
#endif
