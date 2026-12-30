#include "../geometry.h"
#include <gtest/gtest.h>

namespace
{
/// Orthogonal factor of the row-vector deformation F = H Q.
inline ModuleBase::Matrix3 polar_frame(const ModuleBase::Matrix3& deformation)
{
    ModuleBase::Matrix3 q = deformation;
    constexpr int iterations = 20;
    constexpr double tolerance = 1.e-14;
    for (int iter = 0; iter < iterations; ++iter)
    {
        const ModuleBase::Matrix3 next = (q + q.Inverse().Transpose())*.5;
        const ModuleBase::Matrix3 delta = next-q;
        const ModuleBase::Matrix3 norm = delta*delta.Transpose();
        if (norm.e11+norm.e22+norm.e33 < tolerance*tolerance) return next;
        q = next;
    }
    throw std::invalid_argument("Singular lattice deformation in static HSE");
}



TEST(Geometry, PolarFrameRemovesStretch)
{
    const ModuleBase::Matrix3 rotation(0.,1.,0.,-1.,0.,0.,0.,0.,1.);
    const ModuleBase::Matrix3 stretch(2.,.5,0.,.5,1.,0.,0.,0.,3.);
    const ModuleBase::Matrix3 lattice = stretch*rotation;
    const ModuleBase::Matrix3 q = polar_frame(lattice);
    const ModuleBase::Matrix3 error = q-rotation;
    const ModuleBase::Matrix3 gram = error*error.Transpose();
    const double norm2 = gram.e11+gram.e22+gram.e33;
    EXPECT_LT(norm2,1.e-26);
}

TEST(Geometry, PolarShearDerivative)
{
    constexpr double h = 1.e-5;
    const ModuleBase::Matrix3 plus(1.,h,0.,0.,1.,0.,0.,0.,1.);
    const ModuleBase::Matrix3 minus(1.,-h,0.,0.,1.,0.,0.,0.,1.);
    const ModuleBase::Matrix3 dq = (polar_frame(plus)-polar_frame(minus))*(.5/h);
    const rirs::Row moment{0.,2.,0.,-3.,0.,0.,0.,0.,0.};
    const double xy = rirs::spin_derivative(moment,0,1);
    const double yx = rirs::spin_derivative(moment,1,0);
    EXPECT_NEAR(xy,2.*dq.e12-3.*dq.e21,1.e-9);
    EXPECT_DOUBLE_EQ(xy,-yx);
}

TEST(Geometry, ProductAngularBandwidth)
{
    struct Radial
    {
        double values[3] = {0.,1.,0.};
        double slopes[3] = {0.,1.,0.};
        double getRcut() const { return 2.; }
        double getDruniform() const { return 1.; }
        int getNruniform() const { return 3; }
        const double* getPsiuniform() const { return values; }
        const double* getDpsiuniform() const { return slopes; }
    };
    Radial orbital;
    std::vector<std::vector<const Radial*>> basis(1,{&orbital});
    double radius = 0.;
    EXPECT_EQ(0,rirs::angular_order(basis,radius));
    basis.resize(3,{&orbital});
    EXPECT_EQ(6,rirs::angular_order(basis,radius));
    basis.resize(4,{&orbital});
    EXPECT_EQ(9,rirs::angular_order(basis,radius));
    orbital.slopes[1] = 1.e12;
    EXPECT_EQ(11,rirs::angular_order(basis,radius));
    EXPECT_EQ(2.,radius);
}
}
