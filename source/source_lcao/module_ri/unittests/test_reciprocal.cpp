#include "source_lcao/module_ri/streaming/reciprocal.h"
#include <gtest/gtest.h>
#include <set>

TEST(ReciprocalSphere, TriclinicBoundsMatchAnOversizedIntegerBox)
{
    rirs::ReciprocalSphere sphere;
    sphere.reference=ModuleBase::Matrix3(4.,0.,0.,3.8,5.,0.,-1.1,0.2,12.);
    sphere.radius=4.1;
    const rirs::Point origin;
    const rirs::ReciprocalSphere::Waves half=sphere.enumerate(sphere.reference,origin,true);
    const rirs::ReciprocalSphere::Waves full=sphere.enumerate(sphere.reference,origin,false);
    const rirs::Point shift(.3,-.25,.5);
    const rirs::ReciprocalSphere::Waves shifted=sphere.enumerate(sphere.reference,shift,false);
    std::set<rirs::ReciprocalSphere::Index> expected;
    const ModuleBase::Matrix3 dual=2*M_PI*sphere.reference.Inverse().Transpose();
    size_t shifted_count=0;
    for (int i=-15;i<=15;++i)
        for (int j=-15;j<=15;++j)
            for (int k=-15;k<=15;++k)
            {
                const rirs::Point index(i,j,k);
                if (((index+shift)*dual).norm()<=sphere.radius) ++shifted_count;
                if (i<0 || (!i && (j<0 || (!j && k<0)))) continue;
                if ((index*dual).norm()<=sphere.radius) expected.insert({{i,j,k}});
            }
    const std::set<rirs::ReciprocalSphere::Index> actual(half.indices.begin(),half.indices.end());
    EXPECT_EQ(expected,actual);
    EXPECT_EQ(2*half.vectors.size()-1,full.vectors.size());
    EXPECT_EQ(shifted_count,shifted.vectors.size());
}

TEST(ReciprocalSphere, ShearKeepsBoundaryIndicesAndDifferentiatesTheDual)
{
    rirs::ReciprocalSphere sphere;
    sphere.reference=ModuleBase::Matrix3(6.,0.,0.,1.,5.,0.,0.,0.,7.);
    sphere.radius=2*M_PI;
    const double h=1.e-5;
    ModuleBase::Matrix3 plus=sphere.reference;
    ModuleBase::Matrix3 minus=sphere.reference;
    plus.e21+=h*plus.e22;
    minus.e21-=h*minus.e22;
    const rirs::Point origin;
    const rirs::ReciprocalSphere::Waves left=sphere.enumerate(minus,origin,true);
    const rirs::ReciprocalSphere::Waves right=sphere.enumerate(plus,origin,true);
    ASSERT_EQ(left.indices,right.indices);
    for (size_t i=0;i<left.vectors.size();++i)
    {
        const rirs::Point dq=(right.vectors[i]-left.vectors[i])/(2*h);
        EXPECT_NEAR(dq.x,0.,1.e-9);
        EXPECT_NEAR(dq.y,-left.vectors[i].x,1.e-9);
        EXPECT_NEAR(dq.z,0.,1.e-9);
    }
}

TEST(ReciprocalSphere, ResolvesNonmonotoneAuxiliaryTails)
{
    const rirs::Row psif={1.,2.,0.,1.e-3,0.,1.e-5};
    EXPECT_DOUBLE_EQ(rirs::radial_cutoff(psif,1.,.11,1.e-6),1.);
    EXPECT_DOUBLE_EQ(rirs::radial_cutoff(psif,1.,.11,1.e-9),3.);
    EXPECT_DOUBLE_EQ(rirs::radial_cutoff(psif,1.,.11,1.e-12),5.);
    EXPECT_THROW(rirs::radial_cutoff(psif,1.,.11,0.),std::invalid_argument);
}
