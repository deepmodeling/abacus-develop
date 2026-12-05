#include "gtest/gtest.h"
#include "source_estate/module_charge/chg_tau.h"

TEST(Tb09TauStep, SpinStepIsIdenticalInCollinearAndPauliRepresentations)
{
    double initial[2] = {3.0, 1.0};
    double residual[2] = {0.6, -0.2};
    double spin[2];
    auto step = module_charge::detail::tau_spin_step<double>(2, 1, 0.3, 0.05);
    step(spin, initial, residual);
    double initial_pauli[4] = {4.0, 0.0, 0.0, 2.0};
    double residual_pauli[4] = {0.4, 0.0, 0.0, 0.8};
    double pauli[4];
    auto vector_step = module_charge::detail::tau_spin_step<double>(4, 1, 0.3, 0.05);
    vector_step(pauli, initial_pauli, residual_pauli);
    EXPECT_NEAR(spin[0]+spin[1], pauli[0], 1.e-14);
    EXPECT_NEAR(spin[0]-spin[1], pauli[3], 1.e-14);
    EXPECT_NEAR(pauli[3], 2.04, 1.e-14);
}

TEST(Tb09TauStep, RotationPreservesMagneticDampingInReciprocalSpace)
{
    using Value = std::complex<double>;
    Value start[4] = {};
    Value residual[4] = {{1.,-2.}, {0.,0.}, {0.,0.}, {-2.,1.}};
    Value result[4];
    auto step = module_charge::detail::tau_spin_step<Value>(4, 1, 0.3, 0.05);
    step(result, start, residual);
    const Value axial = result[3];
    std::swap(residual[1], residual[3]);
    step(result, start, residual);
    EXPECT_EQ(result[1], axial);
    EXPECT_EQ(result[3], Value());
    EXPECT_EQ(result[0], 0.3 * residual[0]);
}
