#include "test_backend.h"
#include "test_orbitals.h"
#include "../orbital_grid.h"
#include "source_base/module_math/math_ylmreal.h"
#include <gtest/gtest.h>
#include <numeric>

namespace
{
using namespace rirs;
using namespace rirs::sparse;

// Contract either values or their Cartesian derivatives with the AO columns.
template<class Basis>
void evaluate(const Basis& basis, Point delta, double* out, int stride, Point* gradient)
{
    const double r = delta.norm();
    const int nl = basis.size();
    const int harmonics = nl * nl;
    ModuleBase::matrix y(harmonics, 1);
    ModuleBase::matrix dx;
    ModuleBase::matrix dy;
    ModuleBase::matrix dz;
    if (gradient)
    {
        dx.create(harmonics, 1);
        dy.create(harmonics, 1);
        dz.create(harmonics, 1);
        ModuleBase::YlmReal::grad_Ylm_Real(harmonics, 1, &delta, y, dx, dy, dz);
    }
    else ModuleBase::YlmReal::Ylm_Real(harmonics, 1, &delta, y);

    for (int l = 0; l < nl; ++l)
        for (const Radial* orbital : basis[l])
        {
            double f = 0.;
            double df = 0.;
            if (r < orbital->getRcut())
            {
                const double h = orbital->getDruniform();
                const int j = r / h;
                const double t = r / h - j;
                const double* a = orbital->getPsiuniform() + j;
                const double* d = orbital->getDpsiuniform() + j;
                f = (1-t)*(1-t)*((1+2*t)*a[0]+h*t*d[0]) + t*t*((3-2*t)*a[1]+h*(t-1)*d[1]);
                df = 6*t*(1-t)*(a[1]-a[0])/h + (1-t)*(1-3*t)*d[0] + t*(3*t-2)*d[1];
            }
            for (int k = 0; k < 2*l+1; ++k)
            {
                const int j = l*l + k;
                if (gradient)
                {
                    const Point angular(dx(j, 0), dy(j, 0), dz(j, 0));
                    const double radial = r > 0. ? df * y(j, 0) / r : 0.;
                    *gradient += (f * angular + radial * delta) * (*out);
                }
                else *out += f * y(j, 0);
                out += stride;
            }
        }
}


TEST(OrbitalGrid, RadialGradientsSetLocalOrder)
{
    const Radial smooth;
    Radial steep = smooth;
    for (double& slope : steep.slopes) slope *= 4.;
    using Species = std::vector<std::vector<const Radial*>>;
    const Species first{{&smooth},{&smooth},{&smooth},{&smooth}};
    const Species second{{&steep},{&steep},{&steep},{&steep}};
    const std::vector<Species> basis{first,second};
    const Cell cell;
    const Geometry g(cell,basis);
    EXPECT_EQ(g.ao_radius[0],g.ao_radius[1]);
    EXPECT_EQ(g.orders[0],0);
    EXPECT_GT(g.orders[1],g.orders[0]);
}

TEST(OrbitalGrid, ThroughGAndCartesianPullback)
{
    const Radial f;
    const std::vector<std::vector<std::vector<const Radial*>>> basis(1,{{&f},{&f},{&f},{&f},{&f}});
    const OrbitalBasis<TestDevice> device(basis);
    const Cell cell;
    const Geometry g(cell,basis);
    const ImageCells bins(g.centers,g.grid_radius);
    const Mesh mesh({1,1,1});
    for (const Point& x : Points{{.2,.3,-.75},{.8,0.,-.15},{1.7,.25,.55},{2.2,.1,.4}})
    {
        const FinePoints points{{x.x,x.y,x.z,1.,0}};
        const OrbitalGrid<TestDevice> grid(device,points,g,mesh,bins,0);
        const Row phi = grid.values();
        ASSERT_EQ(50u,phi.size());
        Row bar(50);
        for (int i = 0; i < 25; ++i)
        {
            Row expected(50);
            const Point delta = x-g.centers[g.origins[1]];
            evaluate(basis[0],delta,expected.data()+25,1,nullptr);
            EXPECT_LT(std::abs(expected[25+i]-phi[25+i]),1.e-13);
            bar[25+i] = 1.;
            Point grad;
            evaluate(basis[0],delta,bar.data()+25,1,&grad);
            Row force(15);
            Row moment(9);
            grid.forces(bar,force,moment,2,false);
            for (int d = 0; d < 3; ++d)
            {
                EXPECT_LT(std::abs(force[3+d]-grad[d]),1.e-13);
                EXPECT_LT(std::abs(force[d]+grad[d]),1.e-13);
                EXPECT_LT(std::abs(force[6+3*d]-1.5*grad[d]),1.e-13);
                for (int j = 0; j < 3; ++j)
                    EXPECT_LT(std::abs(moment[3*d+j]+x[j]*grad[d]),1.e-13);
            }
            bar[25+i] = 0.;
        }
    }
}

TEST(OrbitalGrid, AngularProjectionAdjoint)
{
    const Radial f;
    const std::vector<std::vector<std::vector<const Radial*>>> basis(1,{{&f},{&f},{&f},{&f},{&f}});
    const OrbitalBasis<TestDevice> device(basis);
    const Cell cell;
    const Geometry g(cell,basis);
    const ImageCells bins(g.centers,g.grid_radius);
    const Mesh mesh({1,1,1});
    const FinePoints points{{.5,0.,0.,.3,0},{0.,.5,0.,.7,0},{0.,0.,1.,.6,1}};
    const std::vector<ShellNode> offsets{{0.,.5,0.,0,1},{-.5,0.,0.,0,1},{0.,0.,1.,1,2}};
    const Row angles{.25,.75,1.};
    const Row seed{.1,.2,-.5,.3,.4,-.2};
    const OrbitalGrid<TestDevice> grid(device,points,g,mesh,bins,0);
    Row x(2*grid.columns.size());
    Row direction(x.size());
    for (size_t i = 0; i < x.size(); ++i)
    {
        x[i] = std::sin(.2*i);
        direction[i] = std::cos(.1*i);
    }
    Row gradient(15);
    Row rotation(9);
    TestDevice::Buffer weights;
    weights.zero(points.size());
    const Row dx = grid.project(x,2,offsets,angles,&seed,gradient,rotation,weights.data,2);
    ASSERT_EQ(dx.size(),x.size());
    const double derivative = std::inner_product(dx.begin(),dx.end(),direction.begin(),0.);
    // A centred difference is exact for a quadratic projected density.
    const double step = .125;
    double difference = 0.;
    for (double sign : {-1.,1.})
    {
        Row shifted = x;
        for (size_t i = 0; i < x.size(); ++i) shifted[i] += sign*step*direction[i];
        const Row projected = grid.project(shifted,2,offsets,angles,nullptr,gradient,rotation,nullptr,2);
        ASSERT_EQ(projected.size(),seed.size());
        difference += sign*std::inner_product(projected.begin(),projected.end(),seed.begin(),0.);
    }
    const double expected = difference/(2.*step);
    EXPECT_NEAR(expected,derivative,1.e-12);
}
}
