#include "source_lcao/module_ri/streaming/becke_response.h"
#include "source_lcao/module_ri/streaming/sample.h"
#include <cassert>
#include <cmath>

namespace
{
using rirs::Point;
using rirs::Row;

// A Cartesian quadrature offset remains attached to its host atom.
void check_image_strain()
{
    const Point offset(1.2,0.7,-0.3);
    const Point image(2.6,-0.4,0.1);
    const Point delta = offset - image;
    const Row distances{offset.norm(),delta.norm()};
    Row slopes;
    rirs::compact_partition(distances,&slopes);
    const Point grad = delta * (slopes[1]/distances[1]);
    Row forces(3);
    Row with_strain(12);
    // A periodic image of the host has zero net force but a finite virial.
    rirs::add_image_force(forces,1,0,0,image,grad);
    rirs::add_image_force(with_strain,1,0,0,image,grad);
    const double h = 1e-5;
    for (int i = 0; i < 3; ++i)
    {
        assert(forces[i] == 0 && with_strain[i] == 0);
        for (int j = 0; j < 3; ++j)
        {
            Point plus = image;
            Point minus = image;
            plus[i] += h * image[j];
            minus[i] -= h * image[j];
            const Row rp{offset.norm(),(offset-plus).norm()};
            const Row rm{offset.norm(),(offset-minus).norm()};
            const double fd = (rirs::compact_partition(rm)-rirs::compact_partition(rp))/(2*h);
            assert(std::abs(with_strain[3+3*i+j]-fd) < 1e-8);
        }
    }
}

// For F = I + h e_i e_j^T use its exact inverse transpose and determinant.
double reciprocal_energy(Point q, const Point& slope, int i, int j, double h)
{
    const double det = i == j ? 1+h : 1.;
    q[j] -= h*q[i]/det;
    const double column = 1 + slope*q;
    return column * column / det;
}

void check_reciprocal_strain(const Point& q)
{
    const Point slope(0.4,-0.3,0.5);
    const double column = 1 + slope*q;
    const Point dq = column*slope;
    const double volume_term = column*column;
    double response[9]={};
    rirs::add_reciprocal_strain(response,q,dq,volume_term);
    const double h = 1e-5;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
        {
            const double plus = reciprocal_energy(q,slope,i,j,h);
            const double minus = reciprocal_energy(q,slope,i,j,-h);
            assert(std::abs((plus-minus)/(2*h)-response[3*i+j]) < 1e-8);
        }
}
}

int main()
{
    check_image_strain();
    check_reciprocal_strain(Point(0.72,0.15,-0.31));
    check_reciprocal_strain(Point());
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
