#include "test_backend.h"
#include "../shell_green.h"
#include "../shell_kernel.h"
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

TEST(ShellGreen, RectangularTiledPotential)
{
    constexpr int atoms = 2;
    constexpr int src = 0;
    constexpr int dst = 1;
    constexpr int rows = 2;
    constexpr int cols = 3;
    constexpr int p = 109;
    constexpr int q = 263;
    constexpr int source_size = rows*p;
    constexpr int target_size = cols*q;
    constexpr int projected_size = rows*cols;
    constexpr int map_size = p*q;
    constexpr int identity_size = q*q;
    constexpr bool derivative = false;
    const double prefactor = erf_prefactor();
    const RadialGreen radial{2,4,24,.5,.25,.11,.7,prefactor};
    const RealArray table = radial_coeffs(radial);
    const double* coefficients = table.data();
    RealArray left(source_size);
    RealArray right(target_size);
    RealArray repeat(map_size);
    RealArray identity(identity_size);
    std::vector<ShellNode> target;
    for (int i = 0; i < q; ++i)
    {
        const int shell = i < p ? 0 : 1;
        const double r = (shell+.5)*radial.step;
        const double angle = i*ModuleBase::TWO_PI/q;
        const double x = r*std::cos(angle);
        const double y = r*std::sin(angle);
        const int order = radial.order-shell;
        target.push_back({x,y,0.,shell,order});
        repeat[i*p+i%p] = 1.;
        identity[i*q+i] = 1.;
    }
    const std::vector<ShellNode>::const_iterator first = target.begin();
    const std::vector<ShellNode>::const_iterator last = first+p;
    const std::vector<ShellNode> source(first,last);
    for (int i = 0; i < source_size; ++i) left[i] = .001*(i%7-2);
    for (int j = 0; j < target_size; ++j) right[j] = .001*(j%11-3);
    const double* lhs = left.data();
    const double* rhs = right.data();
    const std::vector<Separation> shifts{{2.,-.3,.4,.8,0.},{-1.8,.2,-.5,.2,0.}};
    const std::vector<int> row_map{1,0};
    const std::vector<int> slots{2,0,1};
    ShellGreen<TestDevice> green;
    green.prepare(radial,table,atoms);
    green.load(src,rows,lhs,source,repeat,target);
    green.load(dst,cols,rhs,target,identity,target);
    ChargePanel<TestDevice> panel;
    panel.atom = src;
    panel.first = 0;
    panel.count = rows;
    panel.rows.load(row_map);
    for (bool distant : {near_field,far_field})
    {
        green.begin(rows,cols,nullptr);
        green.stage(panel);
        green.begin_pair(dst,distant,slots);
        green.interact(panel,dst,distant,shifts);
        green.finish(slots);
        const RealArray actual = green.read();
        ASSERT_EQ(projected_size,actual.size());
        RealArray expected(projected_size);
        // The common far grid repeats the source charges every p points.
        const int count = distant ? q : p;
        for (const Separation& h : shifts)
            for (int j = 0; j < q; ++j)
                for (int i = 0; i < count; ++i)
                {
                    const shell_detail::PairField field
                        = shell_detail::screened_field<derivative>(radial,coefficients,target[i],target[j],h,distant);
                    for (int a = 0; a < rows; ++a)
                        for (int b = 0; b < cols; ++b)
                        {
                            const int out = row_map[a]+rows*slots[b];
                            expected[out] += h.scale*field.value*left[rows*(i%p)+a]*right[cols*j+b];
                        }
                }
        for (int i = 0; i < projected_size; ++i) EXPECT_NEAR(expected[i],actual[i],kernel_tol);
    }
}

TEST(ShellGreen, TiledShellGrad)
{
    // A scalar reference for shells straddling both source bands and target tiles.
    constexpr int atoms = 2;
    constexpr int src = 0;
    constexpr int dst = 1;
    constexpr int rows = 1;
    constexpr int count = 263;
    constexpr int inner = 109;
    constexpr int dofs = 3*atoms+9;
    constexpr int virial = 3*atoms;
    constexpr bool derivative = true;
    constexpr double charge = .003;
    constexpr double seed = -.4;
    const double prefactor = erf_prefactor();
    const RadialGreen radial{2,4,24,.5,.25,.11,.7,prefactor};
    const RealArray table = radial_coeffs(radial);
    std::vector<ShellNode> nodes;
    RealArray density(count,charge);
    constexpr int map_size = count*count;
    RealArray identity(map_size);
    for (int i = 0; i < count; ++i)
    {
        const int shell = i < inner ? 0 : 1;
        const double r = (shell+.5)*radial.step;
        const double angle = i*ModuleBase::TWO_PI/count;
        const double x = r*std::cos(angle);
        const double y = r*std::sin(angle);
        const int order = radial.order-shell;
        nodes.push_back({x,y,0.,shell,order});
        identity[i*count+i] = 1.;
    }
    const std::vector<Separation> images{{2.,-.3,.4,.8,-.1},{-1.8,.2,-.5,.2,.03}};
    const std::vector<int> slots{src};
    const RealArray adjoint{seed};
    const double* coefficients = table.data();
    const double* charges = density.data();
    for (bool distant : {near_field,far_field})
    {
        ShellGreen<TestDevice> green;
        green.prepare(radial,table,atoms);
        green.load(src,rows,charges,nodes,identity,nodes);
        green.load(dst,rows,charges,nodes,identity,nodes);
        ChargePanel<TestDevice> panel;
        panel.atom = src;
        panel.first = src;
        panel.count = rows;
        panel.rows.load(slots);
        green.seed_forces(with_stress);
        green.begin(rows,rows,&adjoint);
        green.stage(panel);
        green.begin_pair(dst,distant,slots);
        green.interact(panel,dst,distant,images);
        green.deposit(panel);
        RealArray force(dofs);
        RealArray dz;
        green.download_forces(force);
        RealArray far_bar;
        green.local_bars(src,dz,far_bar);
        green.pullback(src,identity,far_bar,dz);
        RealArray expected(dofs);
        RealArray dz_ref(count);
        for (const Separation& h : images)
        {
            const double bond[] = {h.x,h.y,h.z};
            for (const ShellNode& target : nodes)
                for (int i = 0; i < count; ++i)
                {
                    const shell_detail::PairField field
                        = shell_detail::screened_field<derivative>(radial,coefficients,nodes[i],target,h,distant);
                    dz_ref[i] += 2.*seed*charge*h.scale*field.value;
                    const double grad[] = {field.x,field.y,field.z};
                    for (int a = 0; a < 3; ++a)
                    {
                        const double slope = h.scale*grad[a]+field.value*h.slope*bond[a];
                        const double df = -seed*charge*charge*slope;
                        expected[a] -= df;
                        expected[3+a] += df;
                        for (int b = 0; b < 3; ++b) expected[virial+3*a+b] += df*bond[b];
                    }
                }
        }
        ASSERT_EQ(dz_ref.size(),dz.size());
        for (int i = 0; i < count; ++i) EXPECT_NEAR(dz_ref[i],dz[i],force_tol);
        for (int i = 0; i < dofs; ++i) EXPECT_NEAR(expected[i],force[i],force_tol);
    }
}

TEST(ShellGreen, OriginDipole)
{
    // Opposite shell directions place both observation points at r = 0.
    constexpr int atoms = 2;
    constexpr int src = 0;
    constexpr int dst = 1;
    constexpr int rows = 1;
    constexpr int dofs = 3*atoms+9;
    constexpr bool derivative = true;
    constexpr double radius = .25;
    constexpr double step = 1./1024.;
    constexpr double dipole = .125;
    const double prefactor = erf_prefactor();
    const RadialGreen radial{1,1,2,.5,.5,.11,.11,prefactor};
    const RealArray table{0.,0.,0.,dipole,0.,0.,dipole,dipole};
    const ShellNode source{radius,0.,0.,0,1};
    const ShellNode target{-radius,0.,0.,0,1};
    const std::vector<Separation> center{{radius,0.,0.,1.,0.}};
    const std::vector<int> slots{src};
    const RealArray seed{1.};
    const double charge = 1.;
    ShellGreen<TestDevice> green;
    green.prepare(radial,table,atoms);
    green.load(src,rows,&charge,{source},seed,{source});
    green.load(dst,rows,&charge,{target},seed,{source});
    ChargePanel<TestDevice> panel;
    panel.atom = src;
    panel.first = src;
    panel.count = rows;
    panel.rows.load(slots);
    double difference = 0.;
    for (double sign : {-1.,1.})
    {
        const double shift = radius+sign*step;
        const std::vector<Separation> images{{shift,0.,0.,1.,0.}};
        green.begin(rows,rows,nullptr);
        green.stage(panel);
        green.begin_pair(dst,near_field,slots);
        green.interact(panel,dst,near_field,images);
        green.finish(slots);
        const RealArray value = green.read();
        difference += sign*value[0];
    }
    const double slope = difference/(2.*step);
    const double exact = dipole/radial.spacing;
    EXPECT_NEAR(exact,slope,force_tol);
    const double* coeffs = table.data();
    const shell_detail::PairField field
        = shell_detail::screened_field<derivative>(radial,coeffs,source,target,center[0],near_field);
    EXPECT_NEAR(slope,field.x,force_tol);
    green.seed_forces(with_stress);
    green.begin(rows,rows,&seed);
    green.stage(panel);
    green.begin_pair(dst,near_field,slots);
    green.interact(panel,dst,near_field,center);
    RealArray force(dofs);
    green.download_forces(force);
    EXPECT_NEAR(slope,force[0],force_tol);
    EXPECT_NEAR(-slope,force[3],force_tol);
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
    RealArray far_bar;
    green.local_bars(left.atom,adj_left,far_bar);
    green.pullback(left.atom,{1.},far_bar,adj_left);
    green.local_bars(right.atom,adj_right,far_bar);
    green.pullback(right.atom,{1.},far_bar,adj_right);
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
