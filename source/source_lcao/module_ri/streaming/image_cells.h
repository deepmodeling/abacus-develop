#ifndef ABACUS_RIRS_IMAGE_CELLS_H
#define ABACUS_RIRS_IMAGE_CELLS_H

#include "grid.h"
#include <climits>
#include <cmath>
#include <stdexcept>
#include <unordered_map>

namespace rirs
{
// Bin explicit lattice images in Cartesian space. Sorting the short query
// result preserves the tie breaking of orbital selection at cell faces.
class ImageCells
{
    typedef std::array<int, 3> Bin;
    struct Hash
    {
        size_t operator()(const Bin& bin) const
        {
            return size_t(bin[0])*73856093u ^ size_t(bin[1])*19349663u ^ size_t(bin[2])*83492791u;
        }
    };
    typedef std::unordered_map<Bin, std::vector<size_t>, Hash> Buckets;
    Buckets buckets;
    double width;

    Bin index(const Point& point) const
    {
        Bin bin;
        for (int axis=0; axis<3; ++axis)
        {
            const double x=std::floor(point[axis]/width);
            if (!(x>INT_MIN && x<INT_MAX)) throw std::out_of_range("RI-RS image bin");
            bin[axis]=int(x);
        }
        return bin;
    }

  public:
    ImageCells(const Points& sites, double spacing):width(spacing)
    {
        if (!(width>0.) || !std::isfinite(width)) throw std::invalid_argument("RI-RS bin width");
        for (size_t i=0; i<sites.size(); ++i)
        {
            const Bin bin=index(sites[i]);
            buckets[bin].push_back(i);
        }
    }

    std::vector<size_t> within(const Points& sites, const Point& point, double radius) const
    {
        if (!(radius>=0.)) throw std::invalid_argument("RI-RS image radius");
        const Point span(radius,radius,radius);
        const Point lower=point-span;
        const Point upper=point+span;
        const Bin first=index(lower);
        const Bin last=index(upper);
        std::vector<size_t> images;
        for (int i=first[0]; i<=last[0]; ++i)
            for (int j=first[1]; j<=last[1]; ++j)
                for (int k=first[2]; k<=last[2]; ++k)
                {
                    const Bin bin={i,j,k};
                    const Buckets::const_iterator it=buckets.find(bin);
                    if (it==buckets.end()) continue;
                    for (size_t id:it->second)
                        if ((sites[id]-point).norm()<=radius) images.push_back(id);
                }
        std::sort(images.begin(),images.end());
        return images;
    }
};
}
#endif
