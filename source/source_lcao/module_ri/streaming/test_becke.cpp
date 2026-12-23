#include "becke_response.h"
#include <cassert>
#include <cmath>
int main()
{
    std::vector<double> d{1.4,2.3,2.1,3.9,6.2};
    std::vector<double> g;
    double total=0;
    for(size_t a=0;a<d.size();++a)
    {
        std::swap(d[a],d[0]);
        total+=rirs::compact_partition(d,&g);
        double sum=0;
        for(size_t b=0;b<d.size();++b)
        {
            std::vector<double> p=d;
            std::vector<double> m=d;
            p[b]+=1e-5;
            m[b]-=1e-5;
            double fd=(rirs::compact_partition(p)-rirs::compact_partition(m))/2e-5;
            assert(std::abs(fd-g[b])<1e-8);
            sum+=g[b];
        }
        assert(std::abs(sum)<1e-14);
        std::swap(d[a],d[0]);
    }
    assert(std::abs(total-1)<1e-14);
}
