#include "source_lcao/module_ri/streaming/bloch.h"
#include "source_lcao/module_ri/streaming/becke_response.h"
#include <gtest/gtest.h>

TEST(BlochGrid, CompactPartitionDerivativeAndCutoff)
{
    rirs::Row distances={2.1,1.8,2.6,3.2,4.4};
    rirs::Row slopes;
    const double weight=rirs::partition_response<2>(distances,&slopes);
    EXPECT_GT(weight,0.);
    EXPECT_LT(weight,1.);
    const double h=1.e-5;
    double total=0.;
    for (size_t j=0;j<distances.size();++j)
    {
        rirs::Row shifted=distances;
        shifted[j]+=h;
        const double plus=rirs::partition_response<2>(shifted,nullptr);
        shifted[j]-=2*h;
        const double minus=rirs::partition_response<2>(shifted,nullptr);
        const double fd=(plus-minus)/(2*h);
        EXPECT_NEAR(slopes[j],fd,1.e-9);
        shifted=distances;
        std::swap(shifted[0],shifted[j]);
        total+=rirs::partition_response<2>(shifted,nullptr);
    }
    EXPECT_NEAR(total,1.,1.e-14);
    distances[0]=4.3;
    const double edge=rirs::partition_response<2>(distances,&slopes);
    EXPECT_EQ(edge,0.);
    EXPECT_EQ(slopes[0],0.);
}

TEST(BlochGrid, MatchesNativeCellsAndInverse)
{
    const rirs::Point origin;
    const rirs::CellIndex dims={2,3,4};
    const rirs::Mesh mesh(dims,origin);
    ASSERT_EQ(mesh.count,24);
    for (int r=0; r<mesh.count; ++r)
    {
        const int index=mesh.index(mesh.cells[r]);
        EXPECT_EQ(index,r);
        const int neg=mesh.opposite(r);
        const int twice=mesh.opposite(neg);
        EXPECT_EQ(twice,r);
        rirs::CellIndex image=mesh.cells[r];
        image[0]-=2;
        image[1]+=3;
        image[2]-=8;
        const int alias=mesh.index(image);
        EXPECT_EQ(alias,r);
    }
}

TEST(BlochGrid, DistinguishesTwistedAndUnpairedMeshes)
{
    const rirs::CellIndex dims={2,1,1};
    const rirs::Point first(-0.25,0,0);
    const rirs::Mesh mp(dims,first);
    const rirs::Complex boundary=rirs::Mesh::phase(mp.origin,dims);
    EXPECT_NEAR(boundary.real(),-1.,1.e-14);
    EXPECT_NEAR(boundary.imag(),0.,1.e-14);
    EXPECT_TRUE(mp.real_boundary());
    EXPECT_EQ(mp.components(true),2);
    EXPECT_EQ(mp.components(false),2);
    const rirs::Point gamma;
    const rirs::Mesh periodic(dims,gamma);
    EXPECT_EQ(periodic.components(true),1);
    EXPECT_EQ(periodic.components(false),2);
    const rirs::CellIndex one={1,1,1};
    const rirs::Mesh quarter(one,first);
    EXPECT_FALSE(quarter.real_boundary());
    EXPECT_EQ(quarter.components(false),2);
    const rirs::Complex twist=rirs::Mesh::phase(quarter.origin,one);
    EXPECT_NEAR(twist.imag(),-1.,1.e-14);
}

TEST(BlochGrid, InfersExplicitPeriodsAndChecksEveryBoundary)
{
    const rirs::Points quarter={{0.25,-0.25,0}};
    const rirs::CellIndex one={1,1,1};
    const rirs::CellIndex single=rirs::explicit_period(quarter,1,1);
    EXPECT_EQ(single,one);
    EXPECT_TRUE(rirs::direct_exchange(single,quarter[0],true));
    const rirs::Points mp={{0.25,0,0},{-0.25,0,0}};
    const rirs::CellIndex two={2,1,1};
    const rirs::CellIndex pair=rirs::explicit_period(mp,2,2);
    EXPECT_EQ(pair,two);
    EXPECT_TRUE(rirs::direct_exchange(pair,mp[0],true));
    const rirs::Point gamma;
    EXPECT_FALSE(rirs::direct_exchange(pair,gamma,true));
    EXPECT_TRUE(rirs::direct_exchange(pair,gamma,false));
    const rirs::Points incomplete={{0,0,0},{0.5,0.5,0}};
    EXPECT_THROW(rirs::explicit_period(incomplete,2,2),std::invalid_argument);
}

TEST(BlochGrid, ValidatesEachSpinAndRestoresTimeReversedStars)
{
    const rirs::CellIndex dims={3,1,1};
    const rirs::Point origin;
    const rirs::Mesh mesh(dims,origin);
    const rirs::Points k={{0,0,0},{1./3,0,0},{0,0,0},{-1./3,0,0}};
    const rirs::Row weights={1./3,2./3,1./3,2./3};
    const std::vector<int> spin={0,0,1,1};
    EXPECT_NO_THROW(mesh.check_stars(k,weights,spin,4,2));
    const std::vector<int> wrong={0,1,1,1};
    EXPECT_THROW(mesh.check_stars(k,weights,wrong,4,2),std::invalid_argument);
    const rirs::Point shifted(0.1,0,0);
    const rirs::Mesh twist(dims,shifted);
    EXPECT_THROW(twist.check_stars(k,weights,spin,4,2),std::invalid_argument);
}

TEST(BlochGrid, PreservesSupercellSitesAndTranslations)
{
    const rirs::CellIndex axes={4,6,2};
    for (int i=0; i<4; ++i)
        for (int j=0; j<6; ++j)
            for (int k=0; k<2; ++k)
            {
                const rirs::Point p(i/4.+0.01,j/6.-0.01,k/2.+0.02);
                const rirs::Point ideal=rirs::ideal_site(p,axes);
                EXPECT_DOUBLE_EQ(ideal.x,i/4.);
                EXPECT_DOUBLE_EQ(ideal.y,j/6.);
                EXPECT_DOUBLE_EQ(ideal.z,k/2.);
                const rirs::Point image(1+p.x,p.y-2,p.z+1);
                const rirs::Point ref=rirs::ideal_site(image,axes);
                EXPECT_NEAR(ref.x-ideal.x,1,1.e-14);
                EXPECT_NEAR(ref.y-ideal.y,-2,1.e-14);
                EXPECT_NEAR(ref.z-ideal.z,1,1.e-14);
            }
}

TEST(BlochGrid, ComplexLinearMapPreservesBothQuadratures)
{
    const rirs::Matrix a={{1,2},{3,4},{-2,1},{4,-5},{1,6},{2,3}};
    const rirs::Row real=rirs::real_map(a.data(),2,3);
    rirs::Matrix b(6);
    rirs::complex_map(real,2,3,b.data());
    EXPECT_EQ(a,b);
    const rirs::Matrix v={{-1,2},{5,4},{-1,0}};
    for (int i=0; i<2; ++i)
    {
        rirs::Complex expected;
        rirs::Complex actual;
        for (int j=0; j<3; ++j)
        {
            expected+=a[i+2*j]*v[j];
            const double re=real[i+4*j]*v[j].real()+real[i+4*(j+3)]*v[j].imag();
            const double im=real[i+2+4*j]*v[j].real()+real[i+2+4*(j+3)]*v[j].imag();
            actual+=rirs::Complex(re,im);
        }
        EXPECT_EQ(expected,actual);
    }
}
