#include "source_pw/module_pwdft/uspp_response.h"

#include "source_base/constants.h"

#include <cmath>
#include <complex>
#include <gtest/gtest.h>
#include <vector>

namespace
{
using Complex = std::complex<double>;
using Vector = ModuleBase::Vector3<double>;

class AugmentationResponseTest : public ::testing::Test
{
  protected:
    const double scale = 1.7;
    const double volume = 11.0;
    const Vector tau = {0.17, -0.24, 0.08};
    const Vector g[3] = {{0, 0, 0}, {1, -2, 0.5}, {-0.7, 0.9, 1.2}};
    ModuleBase::ComplexMatrix v{2, 3};
    ModuleBase::ComplexMatrix q{3, 3};
    ModuleBase::ComplexMatrix derivative{3, 3};
    std::vector<double> occupations;

    void SetUp() override
    {
        // Three atoms, largest species has three projectors. Atom 1 has
        // only two, so each spin row uses 3 of its 6 available entries.
        occupations.assign(36, 99.0);
        occupations[6] = 0.31;
        occupations[7] = -0.47;
        occupations[8] = 0.83;
        occupations[24] = -0.64;
        occupations[25] = 0.12;
        occupations[26] = 0.26;
        for (int k = 0; k < 3; ++k)
        {
            const double x = k + 0.5;
            v(0, k) = {0.3 * x, -0.9};
            v(1, k) = {0.74, 0.18 * x};
            q(0, k) = {0.2 * x, 0.0};
            q(1, k) = {0.0, -0.1 * x};
            q(2, k) = {0.45, 0.0};
            derivative(0, k) = {0.6, 0.0};
            derivative(1, k) = {0.0, 0.3 * x};
            derivative(2, k) = {-0.7 * x, 0.0};
        }
    }

    // Independent scalar energy. Translation varies the phase. For a
    // shear at fixed fractional coordinates, only the physical momentum
    // changes, by -strain*G_axis along the differentiated direction.
    double energy(const int axis, const double displacement, const double strain) const
    {
        double total = 0.0;
        for (int k = 0; k < 3; ++k)
        {
            const double component = scale * g[k][axis];
            const double angle = ModuleBase::TWO_PI * (tau * g[k]) + displacement * component;
            const Complex phase = {std::cos(angle), -std::sin(angle)};
            for (int pair = 0; pair < 3; ++pair)
            {
                const Complex shifted = q(pair, k) - strain * component * derivative(pair, k);
                for (int spin = 0; spin < 2; ++spin)
                {
                    const int index = (3 * spin + 1) * 6 + pair;
                    const Complex potential = v(spin, k);
                    const Complex term = phase * shifted * std::conj(potential);
                    total += volume * occupations[index] * term.real();
                }
            }
        }
        return total;
    }
};

TEST_F(AugmentationResponseTest, TranslationAndShearAgreeWithEnergyDifferences)
{
    pw::uspp::AugmentationResponse response(occupations, 3, 3, v);
    const pw::uspp::Moment force = response.moment(1, tau, g, q);
    const pw::uspp::Moment stress = response.moment(1, tau, g, derivative);
    const double h = 1e-5;
    const double negative = -h;
    for (int axis = 0; axis < 3; ++axis)
    {
        const double force_fd = (energy(axis, negative, 0.0) - energy(axis, h, 0.0)) / (2 * h);
        const double stress_fd = (energy(axis, 0.0, negative) - energy(axis, 0.0, h)) / (2 * h * volume);
        const double calculated_force = -volume * scale * force[axis].imag();
        const double calculated_stress = scale * stress[axis].real();
        EXPECT_NEAR(calculated_force, force_fd, 1e-8);
        EXPECT_NEAR(calculated_stress, stress_fd, 1e-9);
    }
}

TEST_F(AugmentationResponseTest, OriginHasNoForceOrStress)
{
    pw::uspp::AugmentationResponse response(occupations, 3, 3, v);
    for (int pair = 0; pair < 3; ++pair)
    {
        q(pair, 1) = 0.0;
        q(pair, 2) = 0.0;
    }
    const pw::uspp::Moment moment = response.moment(1, tau, g, q);
    for (const Complex &component : moment)
    {
        EXPECT_DOUBLE_EQ(component.real(), 0.0);
        EXPECT_DOUBLE_EQ(component.imag(), 0.0);
    }
}
} // namespace
