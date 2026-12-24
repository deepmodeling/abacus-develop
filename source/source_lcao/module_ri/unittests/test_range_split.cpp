#include "source_lcao/module_ri/streaming/range_split.h"
#include <gtest/gtest.h>

namespace
{
using ModuleBase::Matrix3;
using namespace rirs;

TEST(RangeSplit, ScreenedFourierIntegral)
{
    RangeSplit split;
    split.omega = .11;
    for (double gamma : {.35,.45,.55})
    {
        split.gamma = gamma;
        for (double q : {0.,1.e-12,.03,.8,3.})
        {
            const double q2 = q*q;
            const CoulombWave sr = short_range(q2,gamma);
            const CoulombWave lr = split.complement(q2);
            // Independent sine transform of the real-space erfc kernel.
            double radial = 0.;
            const double h = .0005;
            for (int i=1; i<50000; ++i)
            {
                const double r = h*i;
                const double sinc = q ? std::sin(q*r)/q : r;
                radial += (i%2 ? 4 : 2)*sinc*std::erfc(gamma*r);
            }
            EXPECT_NEAR(sr.value,4*M_PI*h*radial/3,1.e-10);
            const double a = 0.25/(split.omega*split.omega);
            const double full = q ? -4*M_PI*std::expm1(-q2*a)/q2 : 4*M_PI*a;
            EXPECT_NEAR(lr.value,full-sr.value,1.e-12);
            EXPECT_NEAR(sr.slope+lr.slope,short_range(q2,split.omega).slope,1.e-10);
        }
    }
    split.gamma = split.omega;
    EXPECT_EQ(0.,split.complement(0.).value);
    EXPECT_EQ(0.,split.complement(1.).slope);
    split.gamma = std::nextafter(split.omega,1.);
    EXPECT_GT(split.complement(1.e-24).value,0.);
}

TEST(RangeSplit, MadelungAndFinitePart)
{
    RangeSplit split;
    const Matrix3 cubic(8,0,0,0,8,0,0,0,8);
    split.zero.evaluate(cubic);
    EXPECT_NEAR(split.zero.value/64,2.837297479480619,1.e-13);
    for (double gamma : {.35,.45,.55})
    {
        split.gamma = gamma;
        for (double q2 : {0.,.125,3.})
        {
            const double total = q2 ? 4*M_PI/q2 : split.zero.value;
            EXPECT_NEAR(split.complement(q2).value+short_range(q2,gamma).value,total,1.e-12);
        }
    }
}

TEST(RangeSplit, ShearAndDilation)
{
    const Matrix3 cell(5,.4,.1,1,7,-.3,.9,.1,8);
    const double h = 0.0004;
    for (double omega : {0.,.11})
    {
        RangeSplit split;
        split.gamma = .45;
        split.omega = omega;
        if (!omega) split.zero.evaluate(cell);
        for (const Point& q : {Point(),Point(.3,.5,-.7)})
        {
            const double q2 = q.norm2();
            const CoulombWave wave = split.complement(q2);
            for (int axis=0; axis<9; ++axis)
            {
                double energy[5]={};
                for (int step=-2; step<=2; ++step)
                {
                    double f[9]={1,0,0,0,1,0,0,0,1};
                    f[axis] += step*h;
                    const Matrix3 strain(f[0],f[1],f[2],f[3],f[4],f[5],f[6],f[7],f[8]);
                    const Matrix3 deformed = cell*strain.Transpose();
                    const Point vector = q*strain.Inverse();
                    RangeSplit displaced = split;
                    if (!omega) displaced.zero.evaluate(deformed);
                    const double square = vector.norm2();
                    energy[step+2] = displaced.complement(square).value/deformed.Det();
                }
                const double numerical = (energy[0]-energy[4]+8*(energy[3]-energy[1]))/(12*h);
                const double correction = q2 ? 0. : split.zero.strain[axis];
                const double volume = axis%4 ? 0. : wave.value;
                const double exact = (correction-2*wave.slope*q[axis/3]*q[axis%3]-volume)/cell.Det();
                EXPECT_NEAR(exact,numerical,1.e-10);
            }
        }
    }
}
}
