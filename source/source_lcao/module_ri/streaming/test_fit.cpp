#include "fit.h"
#include <cassert>

int main()
{
    rirs::Fit fit(2, 2, {2,0,0,0.1});
    const double c[] = {2,3,4,5, -4,1,0,2};
    fit.add(0,2,0,2,c);
    auto z = std::move(fit).solve();
    rirs::Fit folded(2,2,{2,0,0,0.1});
    folded.project(0,2,{8,0.6,16,1,-16,0.2,0,0.4});
    auto projected = std::move(folded).solve();
    for (int i=0; i<4; ++i) assert(std::abs(projected[i]-z[i]) < 1e-10);
    const double expected[] = {1,1000,-2,400};
    for (int i=0; i<4; ++i)
        assert(std::abs(z[i]*(1+1e-8)-expected[i]) < 1e-10);

    rirs::Fit duplicate(2,1,{1,1,2,2});
    const double cross[] = {5};
    duplicate.add(0,1,1,1,cross);
    auto y = std::move(duplicate).solve();
    assert(std::abs(y[0]+y[1]-0.8)<1e-8);
}
