#include "source_base/module_device/memory_op.h"

#include <complex>
#include <gtest/gtest.h>

TEST(CpuCastMemory, CopiesOnlyTheRequestedComplexElements)
{
    using Complex = std::complex<double>;
    using Cpu = base_device::DEVICE_CPU;
    base_device::memory::cast_memory_op<Complex, Complex, Cpu, Cpu> op{};
    const Complex input[] = {{1, -2}, {3, 4}};
    const Complex guard(-5, 6);
    Complex output[] = {guard, guard, guard, guard};

    op(output + 1, input, 0);
    EXPECT_EQ(output[1], guard);

    op(output + 1, input, 2);
    EXPECT_EQ(output[0], guard);
    EXPECT_EQ(output[1], input[0]);
    EXPECT_EQ(output[2], input[1]);
    EXPECT_EQ(output[3], guard);
}
