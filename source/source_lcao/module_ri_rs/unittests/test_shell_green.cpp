#include "test_backend.h"
#include "../shell_green.h"
#include <gtest/gtest.h>

namespace
{
using rirs::Row;
using namespace rirs::sparse;

TEST(ShellGreen, PairedProjectionAndImageVirial)
{
    ShellGreen<TestDevice> green;
    const RadialGreen radial{1,1,2,.5,.5,.11,.11};
    const Row constant{1.,0.,0.,0.,1.,0.,0.,0.};
    green.prepare(radial,constant,2);
    const std::vector<ShellNode> sample{{.25,0.,0.,0}};
    const std::vector<ShellNode> equivalent{{0.,0.,0.,-1}};
    const double left_z[] = {2.};
    const double right_z[] = {3.,10.};
    green.load(0,1,left_z,sample,{1.},equivalent);
    green.load(1,2,right_z,sample,{1.},equivalent);
    Panel<TestDevice> left;
    left.atom = 0;
    left.first = 0;
    left.count = 1;
    left.rows.load({0});
    const std::vector<int> slots{0,-1};
    const std::vector<Separation> local{{0.,0.,0.,1.,0.}};
    const std::vector<Separation> image{{4.,0.,0.,1.,0.}};
    green.begin(1,1,nullptr);
    green.stage(left);
    green.start(1,false,slots);
    green.interact(left,1,false,local);
    green.finish(slots);
    green.start(1,true,slots);
    green.interact(left,1,true,image);
    green.finish(slots);
    const Row value = green.read();
    const double wr = radial.omega*4.;
    const double k = std::erfc(wr)/4.;
    const double projected = 6.*(1.+k);
    EXPECT_NEAR(projected,value[0],1.e-13);
    green.seed_forces(true);
    const Row seed{1.};
    green.begin(1,1,&seed);
    green.stage(left);
    green.start(1,false,slots);
    green.interact(left,1,false,local);
    green.finish(slots);
    green.start(1,true,slots);
    green.interact(left,1,true,image);
    green.finish(slots);
    Row forces(15);
    green.deposit(left);
    Panel<TestDevice> right;
    right.atom = 1;
    right.first = 0;
    right.count = 2;
    right.rows.load({0,1});
    const Row transpose{1.,0.};
    const std::vector<int> column{0};
    const std::vector<Separation> opposite{{-4.,0.,0.,1.,0.}};
    green.begin(2,1,&transpose);
    green.stage(right);
    green.start(0,false,column);
    green.interact(right,0,false,local);
    green.finish(column);
    green.start(0,true,column);
    green.interact(right,0,true,opposite);
    green.finish(column);
    green.deposit(right);
    green.download_forces(forces);
    Row a;
    Row b;
    green.pullback(0,{1.},a);
    green.pullback(1,{1.},b);
    const double expected = 3.*(k+2.*radial.omega*std::exp(-wr*wr)/std::sqrt(M_PI));
    EXPECT_NEAR(expected,forces[3],1.e-13);
    EXPECT_DOUBLE_EQ(-forces[0],forces[3]);
    EXPECT_NEAR(4.*expected,forces[6],1.e-13);
    EXPECT_NEAR(projected,a[0],1.e-13);
    EXPECT_NEAR(4.*(1.+k),b[0],1.e-13);
    EXPECT_DOUBLE_EQ(0.,b[1]);
}

TEST(ShellGreen, SmoothCoincidenceAndImageDerivative)
{
    ShellGreen<TestDevice> green;
    const RadialGreen radial{1,1,12,.5,.5,.11,1.2};
    const Row zero(48);
    green.prepare(radial,zero,2);
    const std::vector<ShellNode> sample{{.25,0.,0.,0,1}};
    const std::vector<ShellNode> equivalent{{0.,0.,0.,-1,0}};
    const double z = 1.;
    for (int i = 0; i < 2; ++i) green.load(i,1,&z,sample,{1.},equivalent);
    Panel<TestDevice> left;
    left.atom = 0;
    left.first = 0;
    left.count = 1;
    left.rows.load({0});
    const std::vector<int> slots{0};
    const double c = 2./std::sqrt(M_PI);
    for (double r : {0.,1.e-8,.45,1.9,3.1})
    {
        const std::vector<Separation> shifts{{r,0.,0.,1.,0.}};
        green.begin(1,1,nullptr);
        green.stage(left);
        green.start(1,false,slots);
        green.interact(left,1,false,shifts);
        green.finish(slots);
        const Row value = green.read();
        const double w = radial.omega;
        const double g = radial.gamma;
        const double exact = r ? (std::erf(g*r)-std::erf(w*r))/r : c*(g-w);
        EXPECT_NEAR(exact,value[0],1.e-13);
        const Row seed{1.};
        green.seed_forces(true);
        green.begin(1,1,&seed);
        green.stage(left);
        green.start(1,false,slots);
        green.interact(left,1,false,shifts);
        green.finish(slots);
        green.deposit(left);
        Row forces(15);
        green.download_forces(forces);
        const double series = 2.*c*(g*g*g-w*w*w)*r/3.;
        const double slope = c*(g*std::exp(-g*g*r*r)-w*std::exp(-w*w*r*r));
        const double force = r < 1.e-6 ? series : (exact-slope)/r;
        const double virial = r*force;
        EXPECT_NEAR(force,forces[3],1.e-12);
        EXPECT_NEAR(virial,forces[6],1.e-12);
    }
}

}
