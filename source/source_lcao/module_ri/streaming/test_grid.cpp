#include "grid.h"
#include <cassert>
using namespace rirs;
int main()
{
    auto run = [](Point p) {
        Points images{p,p+Point(2,0,0),p+Point(3,0,0)};
        auto grid = candidates(p, 27, 10, 3, 6, 4);
        assert(grid.size() >= 810 && grid.size()%86 == 0);
        auto result = select(images, 0, grid, 270, [](Point, const auto& cluster) {
            assert(cluster.size()==2);
            return Row{1};
        });
        assert(result.size()==270);
        for (auto q : result) assert(q.x <= p.x+1+1e-12);
        return grid;
    };
    Point shift(3,1,-1);
    auto x = run(Point(0,0,0));
    auto y = run(shift);
    for (size_t i=0; i<x.size(); ++i) assert((x[i]+shift-y[i]).norm()<1e-12);
}
