#include "source_lcao/module_ri/ri_rs/bloch.h"
#include "source_lcao/module_ri/ri_rs/partition.h"
#include "source_lcao/module_ri/ri_rs/sampling.h"
#include <gtest/gtest.h>
#include <stdexcept>
#include <vector>

namespace rirs
{
// Complete the real representation of the conjugate Fourier column and
// its gradient with respect to G+q using exactly the same signs.
template<class T>
inline void conjugate_column(T* column,int width)
{
    column[width]=-1.*column[size_t(2)*width];
    column[size_t(3)*width]=column[0];
}

// With fractional centres fixed, q.r stays constant. The Fourier columns
// vary through q -> F^-T q and their inverse square root volume factor.
inline void add_reciprocal_strain(double* strain, const Point& q, const Point& dq, double volume_term)
{
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
            strain[3*i+j] -= 2 * q[i] * dq[j];
        strain[3*i+i] -= volume_term;
    }
}
}

TEST(BlochGrid, StrainSurvivesImageFolding)
{
    // The atom and its image share the same translation but not the same strain.
    const rirs::Point separation(0.,3.,0.);
    const rirs::Point grad(0.25,0.,0.);
    rirs::Row response(6+9);
    rirs::add_image_force(response,2,0,1,separation,grad);
    rirs::Row folded(3+9);
    rirs::fold_image_response(response,6,1,folded);
    EXPECT_EQ(folded[0],0.);
    EXPECT_EQ(folded[4],0.75);
    rirs::add_image_force(folded,1,0,0,separation,grad);
    EXPECT_EQ(folded[0],0.);
    EXPECT_EQ(folded[4],1.5);
    rirs::Row atomic(3);
    response.resize(6);
    rirs::fold_image_response(response,6,1,atomic);
    EXPECT_EQ(atomic[0],0.);
}

TEST(BlochGrid, ComplexMetricStrainIncludesBothColumnsAndVolume)
{
    // A single complex chi, contracted with an arbitrary real adjoint of
    // both columns. Only K_y and the volume vary under an x-row strain.
    const rirs::Point k(2.,3.,0.);
    double chi[4]={9.,0.,6.,0.};
    rirs::Point dq[4];
    dq[0].y=6.;
    dq[2].y=2.;
    rirs::conjugate_column(chi,1);
    rirs::conjugate_column(dq,1);
    const double back[4]={1.,2.,3.,4.};
    rirs::Point change;
    double volume=0.;
    for (int j=0; j<4; ++j)
    {
        change+=back[j]*dq[j];
        volume+=back[j]*chi[j];
    }
    double response[9]={};
    rirs::add_reciprocal_strain(response,k,change,volume);
    EXPECT_EQ(response[1],-128.);
    EXPECT_EQ(response[0],-51.);
    const rirs::Point zero;
    double gamma[9]={};
    rirs::add_reciprocal_strain(gamma,zero,zero,volume);
    EXPECT_EQ(gamma[1],0.);
    EXPECT_EQ(gamma[4],-51.);
}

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

TEST(BlochGrid, RealGammaNeedsAnUnshiftedSinglePoint)
{
    const rirs::CellIndex one={1,1,1};
    const rirs::CellIndex many={1,1,2};
    const rirs::Point origin;
    const rirs::Point shift(0.,0.5,0.);
    EXPECT_TRUE(rirs::gamma_real(one,origin,true));
    EXPECT_FALSE(rirs::gamma_real(one,origin,false));
    EXPECT_FALSE(rirs::gamma_real(one,shift,true));
    EXPECT_FALSE(rirs::gamma_real(many,origin,true));
}

TEST(BlochGrid, TimeReversalWithNonzeroImaginaryPart)
{
    for (int side : {2, 3})
    {
        const rirs::CellIndex period = {side, side, side};
        const rirs::Point origin;
        const rirs::Mesh mesh(period, origin);
        rirs::Row real(mesh.count);
        rirs::Matrix spectrum(mesh.count);
        for (int r = 0; r < mesh.count; ++r) real[r] = std::sin(0.375 * r) + 0.1 * r;
        int representatives = 0;
        int total = 0;
        for (int q = 0; q < mesh.count; ++q)
        {
            const int weight = mesh.multiplicity(q, true);
            if (weight) ++representatives;
            total += weight;
            if (mesh.opposite(q) == q) EXPECT_EQ(weight, 1);
            for (int r = 0; r < mesh.count; ++r)
                spectrum[q] += real[r] * mesh.phases[q * mesh.count + r];
        }
        EXPECT_EQ(total, mesh.count);
        const int expected = side == 2 ? 8 : 14;
        EXPECT_EQ(representatives, expected);
        for (bool paired : {true, false})
            for (int r = 0; r < mesh.count; ++r)
            {
                double reconstructed = 0.;
                for (int q = 0; q < mesh.count; ++q)
                    reconstructed += std::real(mesh.inverse_weight(q, r, paired) * spectrum[q]);
                EXPECT_NEAR(reconstructed, real[r], 2.e-14);
            }
    }
}

TEST(QGroup, PairedAndTwistedOwnership)
{
    const rirs::CellIndex period = {3, 3, 3};
    const rirs::Point origins[] = {rirs::Point(), rirs::Point(.1, 0., 0.)};
    for (const rirs::Point& origin : origins)
    {
        const rirs::Mesh mesh(period, origin);
        const bool paired = mesh.real_boundary();
        for (int groups : {1, 2, 4, 8, 16, 32})
        {
            std::vector<int> seen(mesh.count);
            int weight = 0;
            for (int group = 0; group < groups; ++group)
            {
                const std::vector<int> transfers = rirs::group_transfers(mesh, group, groups);
                for (int q : transfers)
                {
                    const int copies = mesh.multiplicity(q, paired);
                    ++seen[q];
                    if (copies == 2) ++seen[mesh.opposite(q)];
                    weight += copies;
                }
            }
            for (int count : seen) EXPECT_EQ(count, 1);
            EXPECT_EQ(weight, mesh.count);
        }
        EXPECT_THROW(rirs::group_transfers(mesh, 0, 0), std::invalid_argument);
        EXPECT_THROW(rirs::group_transfers(mesh, 2, 2), std::invalid_argument);
    }
}

TEST(QGroup, BudgetAndOverride)
{
    const size_t cache = size_t(1) << 30;
    rirs::TransferMemory estimate = {15066, 2511, 15201, 8, 8, 1, 1, true, true, cache};
    const double free = 15. * cache;
    EXPECT_EQ(estimate.width(8, free, "auto"), 1);
    estimate.parts = 2;
    EXPECT_GT(estimate.width(8, free, "auto"), 1);
    EXPECT_EQ(estimate.width(8, free, "all"), 8);
    EXPECT_EQ(estimate.width(8, free, "4"), 4);
    EXPECT_EQ(estimate.width(8, 0., "auto"), 8);
    EXPECT_THROW(estimate.width(0, free, "all"), std::invalid_argument);
    for (const char* invalid : {"", "0", "-1", " 2", "2 ", "2.0", "+2", "3", "9", "99999999999999999999"})
    {
        EXPECT_THROW(estimate.width(8, free, invalid), std::invalid_argument) << invalid;
    }
}

TEST(QGroup, SamplingAndPanelLimits)
{
    const size_t gibibyte = size_t(1) << 30;
    const size_t available = 16 * gibibyte;
    EXPECT_THROW(rirs::transfer_points(0), std::invalid_argument);
    EXPECT_EQ(rirs::transfer_points(1), 16384);
    EXPECT_EQ(rirs::transfer_points(8192), 8192);
    EXPECT_EQ(rirs::transfer_points(gibibyte), 1);
    EXPECT_EQ(rirs::transfer_batch_size(32, 4, 6, 3, true, 0, 8, 16, 1), 1);
    EXPECT_EQ(rirs::transfer_batch_size(32, 4, 6, 3, true, available, 8, 16, 2), 4);
    EXPECT_EQ(rirs::transfer_batch_size(32, 4, 6, 3, false, available, 2, 16, 2), 2);
    EXPECT_EQ(rirs::transfer_batch_size(624, 104, 500, 64, true, available, 9, 64, 1), 9);
    EXPECT_EQ(rirs::transfer_batch_size(624, 104, 500, 64, true, available, 9, 65, 1), 4);
    EXPECT_EQ(rirs::transfer_batch_size(624, 104, 500, 64, true, gibibyte, 9, 64, 1), 1);
}

TEST(TransferSupport, KeepPeriodicImagesOfOccupiedBlocks)
{
    const rirs::Point origin;
    const rirs::Mesh mesh({4, 1, 1}, origin);
    const std::vector<rirs::CellIndex> images = {{0, 0, 0}, {1, 0, 0}};
    const std::vector<int> blocks = {0, 1, 0, 0};
    const std::vector<int> expected = {0, 3};
    EXPECT_EQ(rirs::supported_shifts(mesh, images, blocks), expected);
    const std::vector<int> empty(mesh.count, 0);
    EXPECT_TRUE(rirs::supported_shifts(mesh, images, empty).empty());
}
