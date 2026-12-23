#include "source_lcao/module_ri/streaming/sphere_fit.h"
#include <cassert>
#include <cmath>

namespace
{
constexpr double lambda=1e-8;

double loss(rirs::SphereFit& fit,double t)
{
    const rirs::Row z=fit.solve_full({1,t,t,2},{2,3},2,1,lambda);
    return 4*z[0]+z[1];
}
}

int main()
{
    rirs::GPU gpu;
    assert(rirs::owns_point({{0,0,0},{2,0,0}},0,{1,0,0}));
    assert(!rirs::owns_point({{0,0,0},{2,0,0}},1,{1,0,0}));

    const rirs::Row a{1,2,3,4,5,6};
    assert(gpu.multiply(2,1,3,a,{1,2,3})==rirs::Row({22,28}));
    assert(gpu.multiply(2,2,3,a,a,true)==rirs::Row({35,44,44,56}));
    assert(gpu.multiply(3,1,2,a,{2,3},false,true)==rirs::Row({8,18,28}));

    gpu.accumulate_outer(2,2,{1,2,3,4},true);
    gpu.accumulate_outer(2,1,{5,6},false);
    rirs::Row metric(4);
    gpu.download(metric);
    assert(metric==rirs::Row({35,44,44,56}));
    gpu.load_left(metric);
    assert(gpu.apply_left(2,1,{2,3})==rirs::Row({202,256}));

    rirs::SphereFit fit;
    const rirs::Row scaled=fit.solve_full({4,0,0,0.01},{16,0.1},2,1,lambda);
    assert(std::abs(scaled[0]*(1+lambda)-1)<1e-10);
    assert(std::abs(scaled[1]*(1+lambda)-1000)<1e-10);

    // The two right-hand sides give the primal and adjoint solutions.
    // The off-diagonal entry of the product Gram matrix is t squared.
    const double t=0.5;
    const double step=1e-5;
    const rirs::Row zu=fit.solve_full({1,t,t,2},{2,3,4,1},2,2,lambda);
    const double derivative=-2*t*(zu[2]*zu[1]+zu[3]*zu[0]);
    const double difference=(loss(fit,t+step)-loss(fit,t-step))/(2*step);
    assert(std::abs(difference-derivative)<1e-7);
}
