#pragma once
#include "fit.h"
#include <array>
#include <map>
#include <string>

namespace rirs
{
using Image = std::pair<int,std::array<int,3>>;

// neighbors is the local sphere in image coordinates, including the origin.
// AO offsets can identify different images for Gamma-folded samples.
template<class CV, class Cell, class Offset, class Consumer>
void stream(CV& cv, const Cell& cell, int atom, const std::vector<Image>& neighbors,
            Offset offset, Consumer consume)
{
    const std::map<std::string,bool> flags{{"cal_dC",false},{"writable_Cws",false},
        {"writable_dCws",false},{"writable_Vws",false},{"writable_dVws",false}};
    constexpr size_t batch = 8;
    for (size_t i=0; i<neighbors.size(); i+=batch)
    {
        const std::vector<Image> chunk(neighbors.begin()+i,
            neighbors.begin()+std::min(neighbors.size(),i+batch));
        auto blocks = cv.cal_Cs_dCs(cell, {atom}, chunk, flags);
        for (const auto& item : blocks.first[atom])
        {
            const auto& c = item.second;
            consume(offset(Image{atom,{0,0,0}}), int(c.shape[1]),
                    offset(item.first), int(c.shape[2]), c.ptr(), int(c.shape[0]));
        }
    }
}
} // namespace rirs
