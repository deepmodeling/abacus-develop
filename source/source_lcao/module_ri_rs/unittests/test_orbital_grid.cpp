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

// Contract either orbital values or their Cartesian derivatives with the AO columns.
template<class NaoShells>
void ref_nao(const NaoShells& basis, Vec3d delta, double* out, int stride, Vec3d* gradient)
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
        for (const TestRadialNao* orbital : basis[l])
        {
            double f = 0.;
            double df = 0.;
            if (r < orbital->getRcut())
            {
                const double h = orbital->getDruniform();
                const int j = r / h;
                const double t = r / h - j;
                const double* psi = orbital->getPsiuniform() + j;
                const double* dpsi = orbital->getDpsiuniform() + j;
                f = (1-t)*(1-t)*((1+2*t)*psi[0]+h*t*dpsi[0]) + t*t*((3-2*t)*psi[1]+h*(t-1)*dpsi[1]);
                df = 6*t*(1-t)*(psi[1]-psi[0])/h + (1-t)*(1-3*t)*dpsi[0] + t*(3*t-2)*dpsi[1];
            }
            for (int k = 0; k < 2*l+1; ++k)
            {
                const int j = l*l + k;
                if (gradient)
                {
                    const Vec3d angular(dx(j, 0), dy(j, 0), dz(j, 0));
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
    const TestRadialNao smooth;
    TestRadialNao steep = smooth;
    for (double& slope : steep.dpsi_dr) slope *= 4.;
    using TestSpecies = std::vector<std::vector<const TestRadialNao*>>;
    const TestSpecies first{{&smooth},{&smooth},{&smooth},{&smooth}};
    const TestSpecies second{{&steep},{&steep},{&steep},{&steep}};
    const std::vector<TestSpecies> basis{first,second};
    const TestCell cell;
    const AtomGeometry geom(cell,basis);
    EXPECT_EQ(geom.ao_radius[0],geom.ao_radius[1]);
    EXPECT_EQ(geom.orders[0],0);
    EXPECT_GT(geom.orders[1],geom.orders[0]);
}

TEST(OrbitalGrid, ThroughGAndCartesianPullback)
{
    const TestRadialNao f;
    const std::vector<std::vector<std::vector<const TestRadialNao*>>> basis(1,{{&f},{&f},{&f},{&f},{&f}});
    const NaoTable<TestDevice> nao_table(basis);
    const TestCell cell;
    const AtomGeometry geom(cell,basis);
    const ImageBins bins(geom.centers,geom.grid_radius);
    const BvkMesh mesh({1,1,1});
    constexpr double nao_tol = 1.e-13;
    constexpr int nao_per_atom = 25;
    constexpr int stride = 1;
    const int nao = cell.nat*nao_per_atom;
    for (const Vec3d& x : Vec3List{{.2,.3,-.75},{.8,0.,-.15},{1.7,.25,.55},{2.2,.1,.4}})
    {
        const QuadPoints points{{x.x,x.y,x.z,1.,0}};
        const NaoGrid<TestDevice> nao_grid(nao_table,points,geom,mesh,bins,0);
        const RealArray phi = nao_grid.nao_values();
        ASSERT_EQ(size_t(nao),phi.size());
        RealArray bar(nao);
        for (int i = 0; i < nao_per_atom; ++i)
        {
            RealArray expected(nao);
            const Vec3d delta = x-geom.centers[geom.origins[1]];
            double* ref_column = expected.data()+nao_per_atom;
            ref_nao(basis[0],delta,ref_column,stride,nullptr);
            EXPECT_LT(std::abs(expected[nao_per_atom+i]-phi[nao_per_atom+i]),nao_tol);
            bar[nao_per_atom+i] = 1.;
            Vec3d grad;
            double* seed_column = bar.data()+nao_per_atom;
            ref_nao(basis[0],delta,seed_column,stride,&grad);
            RealArray force(15);
            RealArray moment(9);
            nao_grid.nao_forces(bar,force,moment,cell.nat,fixed_grid);
            for (int axis = 0; axis < 3; ++axis)
            {
                EXPECT_LT(std::abs(force[3+axis]-grad[axis]),nao_tol);
                EXPECT_LT(std::abs(force[axis]+grad[axis]),nao_tol);
                EXPECT_LT(std::abs(force[6+3*axis]-1.5*grad[axis]),nao_tol);
                for (int j = 0; j < 3; ++j)
                    EXPECT_LT(std::abs(moment[3*axis+j]+x[j]*grad[axis]),nao_tol);
            }
            bar[nao_per_atom+i] = 0.;
        }
    }
}

TEST(OrbitalGrid, AngularProjectionAdjoint)
{
    const TestRadialNao f;
    const std::vector<std::vector<std::vector<const TestRadialNao*>>> basis(1,{{&f},{&f},{&f},{&f},{&f}});
    const NaoTable<TestDevice> nao_table(basis);
    const TestCell cell;
    const AtomGeometry geom(cell,basis);
    const ImageBins bins(geom.centers,geom.grid_radius);
    const BvkMesh mesh({1,1,1});
    const QuadPoints points{{.5,0.,0.,.3,0},{0.,.5,0.,.7,0},{0.,0.,1.,.6,1}};
    const std::vector<ShellNode> offsets{{0.,.5,0.,0,1},{-.5,0.,0.,0,1},{0.,0.,1.,1,2}};
    const RealArray angles{.25,.75,1.};
    const RealArray seed{.1,.2,-.5,.3,.4,-.2};
    const NaoGrid<TestDevice> nao_grid(nao_table,points,geom,mesh,bins,0);
    constexpr int nfit = 2;
    const size_t nx = nfit*nao_grid.columns.size();
    RealArray x(nx);
    RealArray direction(x.size());
    for (size_t i = 0; i < x.size(); ++i)
    {
        x[i] = std::sin(.2*i);
        direction[i] = std::cos(.1*i);
    }
    RealArray gradient(15);
    RealArray rotation(9);
    TestDevice::Buffer weights;
    weights.zero(points.size());
    const RealArray dx = nao_grid.project_nao(x,nfit,offsets,angles,&seed,gradient,rotation,weights.ptr,cell.nat);
    ASSERT_EQ(dx.size(),x.size());
    const double derivative = std::inner_product(dx.begin(),dx.end(),direction.begin(),0.);
    // A centred difference is exact for a quadratic projected density.
    const double step = .125;
    double difference = 0.;
    for (double sign : {-1.,1.})
    {
        RealArray shifted = x;
        for (size_t i = 0; i < x.size(); ++i) shifted[i] += sign*step*direction[i];
        const RealArray projected = nao_grid.project_nao(shifted,nfit,offsets,angles,nullptr,gradient,rotation,nullptr,cell.nat);
        ASSERT_EQ(projected.size(),seed.size());
        difference += sign*std::inner_product(projected.begin(),projected.end(),seed.begin(),0.);
    }
    const double expected = difference/(2.*step);
    constexpr double proj_tol = 1.e-12;
    EXPECT_NEAR(expected,derivative,proj_tol);
}
}
