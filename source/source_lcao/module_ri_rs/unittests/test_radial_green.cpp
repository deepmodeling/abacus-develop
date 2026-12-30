#include "../radial_green.h"
#include <gtest/gtest.h>

namespace
{
using rirs::Row;
using namespace rirs::sparse;

/// Minimum Lebedev rule for a single harmonic of the requested degree.
int angular_size_for_order(int order)
{
    constexpr int minimum[] = {6,6,6,6,14,14,26,26,38,38,50,50,74,74,86,86,110,110};
    if (order < 1 || order >= int(sizeof(minimum)/sizeof(int)))
        throw std::invalid_argument("Invalid HSE harmonic order");
    return minimum[order];
}

TEST(RadialGreen, ShortRangeGaussianAndDipole)
{
    // A unit spherical exp(-s^2) convolves to erf(r)/r - erf(beta*r)/r.
    // Translating its centre differentiates the density into 2s cos(theta).
    for (double gamma : {0.8,1.2,1.8})
    {
        const RadialGreen g{68,1,61,.09,.05,.11,gamma};
        const Row table = radial_coefficients(g);
        const double beta = gamma/std::sqrt(1.+gamma*gamma);
        const double c = 2./std::sqrt(M_PI);
        for (int j : {0,1,10,35,60})
        {
            const double r = j*g.spacing;
            const double t = beta*r;
            const double exact = j ? (std::erf(r)-std::erf(t))/r : c*(1.-beta);
            const double slope = j ? (c*(std::exp(-r*r)-beta*std::exp(-t*t))-exact)/r : 0.;
            double potential = 0.;
            double gradient = 0.;
            double dipole = 0.;
            for (int i = 0; i < g.shells; ++i)
            {
                const double s = (i+.5)*g.step;
                const double w = 2.*c*g.step*s*s*std::exp(-s*s);
                const int index = 4*(i*g.samples+j);
                potential += w*table[index];
                gradient += w*table[index+1]/g.spacing;
                dipole += w*table[index+2]*2.*s/3.;
            }
            EXPECT_NEAR(exact,potential,1.e-8);
            EXPECT_NEAR(slope,gradient,1.e-8);
            EXPECT_NEAR(-slope,dipole,1.e-8);
        }
    }
}

TEST(RadialGreen, InnerRuleIntegratesFirstMomentBeyondDegreeEleven)
{
    const int order = 12;
    const int size = angular_size_for_order(order);
    const int multipole = order / 2;
    ASSERT_EQ(size, lebedev_points_for_order(multipole));
    ModuleBase::Lebedev_laikov_grid sphere(size);
    sphere.generate_grid_points();
    double integral = 0.;
    for (int j = 0; j < size; ++j)
    {
        const double z = sphere.get_grid_coor()[j].z;
        integral += sphere.get_weight()[j]*std::pow(z,order);
    }
    const double exact = 4.*M_PI/(order+1);
    EXPECT_NEAR(exact,integral,1.e-13);
}

TEST(RadialGreen, EquivalentChargesPreserveMonopoleAndDipole)
{
    const EquivalentShells shells(5,7.);
    const ShellNode s{.2,-1.4,2.,0};
    const Row coefficients = shells.projection({s});
    double mass = 0.;
    double dipole = 0.;
    for (size_t i = 0; i < coefficients.size(); ++i)
    {
        mass += coefficients[i];
        dipole += coefficients[i]*shells.nodes[i].y;
    }
    EXPECT_NEAR(1.,mass,1.e-12);
    EXPECT_NEAR(s.y,dipole,1.e-12);
}
}
