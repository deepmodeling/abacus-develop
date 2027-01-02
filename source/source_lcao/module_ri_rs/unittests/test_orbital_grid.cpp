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
    constexpr int owner = 0;
    const int nao = cell.nat*nao_per_atom;
    const int stress = 3*cell.nat;
    const int dofs = stress+rot_components;
    const Vec3d site = geom.centers[geom.origins[1]];
    const Vec3List samples{{.2,.3,-.75},{.8,0.,-.15},{1.7,.25,.55},{2.2,.1,.4}};
    const size_t sample_count = samples.size();
    const int npts = dimension(sample_count);
    const size_t entries = size_t(nao)*npts;
    QuadPoints batch;
    RealArray weights(entries);
    RealArray values(entries);
    RealArray torque(rot_components);
    Vec3d total;
    for (int point = 0; point < npts; ++point)
    {
        const Vec3d& x = samples[point];
        const QuadPoint sample{x.x,x.y,x.z,1.,0};
        const QuadPoints points{sample};
        batch.push_back(sample);
        const NaoGrid<TestDevice> nao_grid(nao_table,points,geom,mesh,bins,owner);
        const RealArray phi = nao_grid.nao_values();
        ASSERT_EQ(size_t(nao),phi.size());
        RealArray bar(nao);
        RealArray expected(nao);
        const Vec3d delta = x-site;
        double* ref_column = expected.data()+nao_per_atom;
        ref_nao(basis[0],delta,ref_column,stride,nullptr);
        for (int i = 0; i < nao_per_atom; ++i)
        {
            EXPECT_LT(std::abs(expected[nao_per_atom+i]-phi[nao_per_atom+i]),nao_tol);
            bar[nao_per_atom+i] = 1.;
            Vec3d grad;
            double* seed_column = bar.data()+nao_per_atom;
            ref_nao(basis[0],delta,seed_column,stride,&grad);
            const int index = (nao_per_atom+i)*npts+point;
            const double seed = (point+1.)/(i+1.);
            values[index] = expected[nao_per_atom+i];
            weights[index] = seed;
            total += seed*grad;
            RealArray force(dofs);
            RealArray moment(rot_components);
            nao_grid.nao_forces(bar,force,moment,cell.nat,fixed_grid);
            for (int axis = 0; axis < 3; ++axis)
            {
                EXPECT_LT(std::abs(force[3+axis]-grad[axis]),nao_tol);
                EXPECT_LT(std::abs(force[axis]+grad[axis]),nao_tol);
                const double stress_delta = force[stress+3*axis]-site.x*grad[axis];
                const double stress_error = std::abs(stress_delta);
                EXPECT_LT(stress_error,nao_tol);
                for (int j = 0; j < 3; ++j)
                {
                    EXPECT_LT(std::abs(moment[3*axis+j]+x[j]*grad[axis]),nao_tol);
                    torque[3*axis+j] -= seed*x[j]*grad[axis];
                }
            }
            bar[nao_per_atom+i] = 0.;
        }
    }
    const NaoGrid<TestDevice> grid(nao_table,batch,geom,mesh,bins,owner);
    const RealArray phi = grid.nao_values();
    const size_t value_count = phi.size();
    ASSERT_EQ(entries,value_count);
    const size_t second = size_t(nao_per_atom)*npts;
    for (size_t i = second; i < entries; ++i) EXPECT_NEAR(values[i],phi[i],nao_tol);
    RealArray force(dofs);
    RealArray moment(rot_components);
    grid.nao_forces(weights,force,moment,cell.nat,fixed_grid);
    for (int axis = 0; axis < 3; ++axis)
    {
        const double site_force = force[3+axis];
        const double reaction = -total[axis];
        EXPECT_NEAR(total[axis],site_force,nao_tol);
        EXPECT_NEAR(reaction,force[axis],nao_tol);
        for (int j = 0; j < 3; ++j)
        {
            const int index = 3*axis+j;
            const double virial = site[j]*total[axis];
            const double stress_component = force[stress+index];
            EXPECT_NEAR(virial,stress_component,nao_tol);
            EXPECT_NEAR(torque[index],moment[index],nao_tol);
        }
    }
}

TEST(OrbitalGrid, PeriodicRotatingProjection)
{
    constexpr int owner = 0;
    constexpr int nao = 4;
    constexpr int columns = 2*nao;
    constexpr int nfit = 2;
    constexpr int count = 257;
    constexpr int stress = 6;
    constexpr int dofs = stress+rot_components;
    constexpr int stride = 1;
    constexpr double radius = .4;
    constexpr double tol = 1.e-12;
    const TestRadialNao f;
    const std::vector<std::vector<std::vector<const TestRadialNao*>>> basis(1,{{&f},{&f}});
    const NaoTable<TestDevice> table(basis);
    TestCell cell;
    cell.lat0 = 3.3;
    cell.atoms[0].nw = nao;
    cell.atoms[0].tau[1] = Vec3d(.4,.04,.02);
    const AtomGeometry geom(cell,basis);
    const ImageBins bins(geom.centers,geom.grid_radius);
    const BvkMesh mesh({1,1,1});
    // The two images of atom 1 contribute to the same four AO columns.
    const Vec3d site = cell.lat0*cell.atoms[0].tau[1];
    const Vec3d image = site-Vec3d(cell.lat0,0.,0.);
    const Vec3List sites{Vec3d(),site,image};
    const RealArray xb{.2,-.1,.3,.5,-.4,.1,.2,-.2,.7,.1,-.5,.2,.4,-.3,.6,.3};
    const RealArray seed{.5,-.3,.1,.7};
    const RealArray angles{.25,.75};
    const std::vector<ShellNode> nodes{{radius,0.,0.,0,1},{0.,radius,0.,0,1}};
    QuadPoints points;
    RealArray weights(count);
    RealArray expected(dofs);
    for (int i = 0; i < count; ++i)
    {
        const double angle = ModuleBase::TWO_PI*i/count;
        const double x = radius*std::cos(angle);
        const double y = radius*std::sin(angle);
        const double w = (1.+i%5)/count;
        const Vec3d point(x,y,0.);
        points.push_back({x,y,0.,w,0});
        RealArray phi(columns);
        for (size_t j = 0; j < sites.size(); ++j)
        {
            const Vec3d delta = point-sites[j];
            const int offset = j == 0 ? 0 : nao;
            double* values = phi.data()+offset;
            ref_nao(basis[0],delta,values,stride,nullptr);
        }
        RealArray bar(columns);
        for (int k = 0; k < nfit; ++k)
        {
            double v = 0.;
            for (int j = 0; j < columns; ++j) v += xb[nfit*j+k]*phi[j];
            const double response = angles[0]*(1.+3.*x/radius)*seed[k]
                                  + angles[1]*(1.+3.*y/radius)*seed[nfit+k];
            weights[i] += w*v*v*response;
            for (int j = 0; j < columns; ++j) bar[j] += 2.*w*v*response*xb[nfit*j+k];
        }
        // The owner moves with its grid. Only the other atom has a nonzero arm.
        for (const Vec3d& arm : {site,image})
        {
            const Vec3d delta = point-arm;
            Vec3d grad;
            double* values = bar.data()+nao;
            ref_nao(basis[0],delta,values,stride,&grad);
            for (int a = 0; a < 3; ++a)
            {
                expected[a] -= grad[a];
                expected[3+a] += grad[a];
                for (int b = 0; b < 3; ++b) expected[stress+3*a+b] += arm[b]*grad[a];
            }
        }
    }
    const NaoGrid<TestDevice> grid(table,points,geom,mesh,bins,owner);
    const size_t column_count = grid.columns.size();
    ASSERT_EQ(columns,column_count);
    TestDevice::Buffer dw;
    dw.zero(count);
    RealArray force(dofs);
    RealArray moment(rot_components);
    grid.project_nao(xb,nfit,nodes,angles,&seed,force,moment,dw.ptr,cell.nat);
#ifdef __CUDA
    RealArray actual(count);
    double* host = actual.data();
    distributed::download(host,dw.ptr,count);
#else
    const RealArray& actual = dw.storage;
#endif
    for (int i = 0; i < count; ++i) EXPECT_NEAR(weights[i],actual[i],tol);
    for (int i = 0; i < dofs; ++i) EXPECT_NEAR(expected[i],force[i],tol);
    for (int i = 0; i < rot_components; ++i)
    {
        const double torque = -expected[stress+i];
        EXPECT_NEAR(torque,moment[i],tol);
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
    // An uneven shell crossing multiple point blocks plus a one-point shell.
    constexpr int directions = 257;
    constexpr double radius = .5;
    constexpr double weight = 1./directions;
    QuadPoints points;
    for (int i = 0; i < directions; ++i)
    {
        const double angle = ModuleBase::TWO_PI*i/directions;
        const double x = radius*std::cos(angle);
        const double y = radius*std::sin(angle);
        points.push_back({x,y,0.,weight,0});
    }
    points.push_back({0.,0.,1.,.6,1});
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
