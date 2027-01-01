#include "test_backend.h"
#include "../shell_green.h"
#include <gtest/gtest.h>

namespace
{
using rirs::RealArray;
using namespace rirs::sparse;
constexpr bool near_field = false;
constexpr bool far_field = true;
constexpr bool with_stress = true;
constexpr double kernel_tol = 1.e-13;
constexpr double force_tol = 1.e-12;

TEST(ShellGreen, MixedShellOrdersAcrossBands)
{
    // Constant l=0 and l=1 coefficients, with no smooth erfc difference.
    const double two_inv_sqrtpi = erf_prefactor();
    const RadialGreen radial{2,1,4,.5,.5,.11,.11,two_inv_sqrtpi};
    RealArray table;
    for (int shell = 0; shell < 2; ++shell)
    {
        const double monopole = 1.+shell;
        for (int bin = 0; bin < radial.samples; ++bin)
            table.insert(table.end(),{monopole,0.,.25,0.});
    }
    std::vector<ShellNode> nodes;
    RealArray z;
    for (int i = 0; i < 103; ++i)
    {
        const int shell = i < 99 ? 0 : 1;
        const double radius = shell ? .75 : .25;
        const double x = i%2 ? -radius : radius;
        const int order = 1-shell;
        const double charge = 1.+i%3;
        nodes.push_back({x,0.,0.,shell,order});
        z.push_back(charge);
    }
    const std::vector<Separation> images{{.125,0.,0.,.5,0.},{-.125,0.,0.,.25,0.}};
    double expected = 0.;
    for (size_t j = 0; j < nodes.size(); ++j)
        for (size_t i = 0; i < nodes.size(); ++i)
        {
            const ShellNode& source_node = nodes[i];
            const ShellNode& target_node = nodes[j];
            const double dipole = source_node.x*target_node.x > 0. ? .25 : -.25;
            const double angular = (source_node.order+target_node.order)*dipole;
            expected += .75*z[i]*z[j]*(1.+.5*(source_node.shell+target_node.shell+angular));
        }
    ShellGreen<TestDevice> green;
    green.prepare(radial,table,1);
    const RealArray transform(nodes.size());
    const std::vector<ShellNode> far{{0.,0.,0.,-1,0}};
    green.load(0,1,z.data(),nodes,transform,far);
    ChargePanel<TestDevice> left;
    left.atom = 0;
    left.first = 0;
    left.count = 1;
    left.rows.load({0});
    const std::vector<int> slots{0};
    green.begin(1,1,nullptr);
    green.stage(left);
    green.begin_pair(0,near_field,slots);
    green.interact(left,0,near_field,images);
    green.finish(slots);
    const RealArray value = green.read();
    EXPECT_NEAR(expected,value[0],1.e-10);
}

TEST(ShellGreen, PairedProjectionAndImageVirial)
{
    ShellGreen<TestDevice> green;
    const double two_inv_sqrtpi = erf_prefactor();
    const RadialGreen radial{1,1,2,.5,.5,.11,.11,two_inv_sqrtpi};
    const RealArray constant{1.,0.,0.,0.,1.,0.,0.,0.};
    green.prepare(radial,constant,2);
    const std::vector<ShellNode> sample{{.25,0.,0.,0}};
    const std::vector<ShellNode> equivalent{{0.,0.,0.,-1}};
    const double left_z[] = {2.};
    const double right_z[] = {3.,10.};
    green.load(0,1,left_z,sample,{1.},equivalent);
    green.load(1,2,right_z,sample,{1.},equivalent);
    ChargePanel<TestDevice> left;
    left.atom = 0;
    left.first = 0;
    left.count = 1;
    left.rows.load({0});
    const std::vector<int> slots{0,-1};
    const std::vector<Separation> local{{0.,0.,0.,1.,0.}};
    const std::vector<Separation> image{{4.,0.,0.,1.,0.}};
    green.begin(1,1,nullptr);
    green.stage(left);
    green.begin_pair(1,near_field,slots);
    green.interact(left,1,near_field,local);
    green.finish(slots);
    green.begin_pair(1,far_field,slots);
    green.interact(left,1,far_field,image);
    green.finish(slots);
    const RealArray value = green.read();
    const double wr = radial.omega*4.;
    const double k = std::erfc(wr)/4.;
    const double projected = 6.*(1.+k);
    EXPECT_NEAR(projected,value[0],kernel_tol);
    green.seed_forces(with_stress);
    const RealArray seed{1.};
    green.begin(1,1,&seed);
    green.stage(left);
    green.begin_pair(1,near_field,slots);
    green.interact(left,1,near_field,local);
    green.finish(slots);
    green.begin_pair(1,far_field,slots);
    green.interact(left,1,far_field,image);
    green.finish(slots);
    RealArray forces(15);
    green.deposit(left);
    ChargePanel<TestDevice> right;
    right.atom = 1;
    right.first = 0;
    right.count = 2;
    right.rows.load({0,1});
    const RealArray transpose{1.,0.};
    const std::vector<int> column{0};
    const std::vector<Separation> opposite{{-4.,0.,0.,1.,0.}};
    green.begin(2,1,&transpose);
    green.stage(right);
    green.begin_pair(0,near_field,column);
    green.interact(right,0,near_field,local);
    green.finish(column);
    green.begin_pair(0,far_field,column);
    green.interact(right,0,far_field,opposite);
    green.finish(column);
    green.deposit(right);
    green.download_forces(forces);
    RealArray adj_left;
    RealArray adj_right;
    green.pullback(0,{1.},adj_left);
    green.pullback(1,{1.},adj_right);
    const double expected = 3.*(k+2.*radial.omega*std::exp(-wr*wr)/std::sqrt(ModuleBase::PI));
    EXPECT_NEAR(expected,forces[3],kernel_tol);
    EXPECT_DOUBLE_EQ(-forces[0],forces[3]);
    EXPECT_NEAR(4.*expected,forces[6],kernel_tol);
    EXPECT_NEAR(projected,adj_left[0],kernel_tol);
    EXPECT_NEAR(4.*(1.+k),adj_right[0],kernel_tol);
    EXPECT_DOUBLE_EQ(0.,adj_right[1]);
}

TEST(ShellGreen, SmoothCoincidenceAndImageDerivative)
{
    ShellGreen<TestDevice> green;
    const double two_inv_sqrtpi = erf_prefactor();
    const RadialGreen radial{1,1,12,.5,.5,.11,1.2,two_inv_sqrtpi};
    const RealArray zero(48);
    green.prepare(radial,zero,2);
    const std::vector<ShellNode> sample{{.25,0.,0.,0,1}};
    const std::vector<ShellNode> equivalent{{0.,0.,0.,-1,0}};
    const double z = 1.;
    for (int i = 0; i < 2; ++i) green.load(i,1,&z,sample,{1.},equivalent);
    ChargePanel<TestDevice> left;
    left.atom = 0;
    left.first = 0;
    left.count = 1;
    left.rows.load({0});
    const std::vector<int> slots{0};
    const double c = 2./std::sqrt(ModuleBase::PI);
    for (double r : {0.,1.e-8,.45,1.9,3.1})
    {
        const std::vector<Separation> shifts{{r,0.,0.,1.,0.}};
        green.begin(1,1,nullptr);
        green.stage(left);
        green.begin_pair(1,near_field,slots);
        green.interact(left,1,near_field,shifts);
        green.finish(slots);
        const RealArray value = green.read();
        const double omega = radial.omega;
        const double gamma = radial.gamma;
        const double exact = r ? (std::erf(gamma*r)-std::erf(omega*r))/r : c*(gamma-omega);
        EXPECT_NEAR(exact,value[0],kernel_tol);
        const RealArray seed{1.};
        green.seed_forces(with_stress);
        green.begin(1,1,&seed);
        green.stage(left);
        green.begin_pair(1,near_field,slots);
        green.interact(left,1,near_field,shifts);
        green.finish(slots);
        green.deposit(left);
        RealArray forces(15);
        green.download_forces(forces);
        const double series = 2.*c*(gamma*gamma*gamma-omega*omega*omega)*r/3.;
        const double slope = c*(gamma*std::exp(-gamma*gamma*r*r)-omega*std::exp(-omega*omega*r*r));
        const double force = r < 1.e-6 ? series : (exact-slope)/r;
        const double virial = r*force;
        EXPECT_NEAR(force,forces[3],force_tol);
        EXPECT_NEAR(virial,forces[6],force_tol);
    }
}

}
