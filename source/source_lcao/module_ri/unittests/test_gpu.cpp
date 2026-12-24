#include "source_lcao/module_ri/streaming/gpu.h"
#include <cassert>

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

}
