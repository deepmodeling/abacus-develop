#include "source_base/module_device/device.h"
#include "source_hsolver/diago_elpa_native.h"

#include <gtest/gtest.h>
#include <stdexcept>
#include <string>

TEST(DiagoElpaNative, RejectsUninitializedGpuBeforeMatrixAccess)
{
    if (base_device::DeviceContext::instance().get_device_id() >= 0)
    {
        GTEST_SKIP() << "A preceding GPU test already initialized the process-wide device context.";
    }

    ModuleBase::MatrixBlock<double> h{};
    ModuleBase::MatrixBlock<double> s{};
    psi::Psi<double> psi;
    double eigenvalue = 0.0;
    hsolver::DiagoElpaNative<double> solver(1, 1, true);
    try
    {
        solver.diag(h, s, psi, &eigenvalue);
        FAIL() << "An uninitialized GPU must not reach the ELPA solve";
    }
    catch (const std::runtime_error& error)
    {
        const std::string message = error.what();
        EXPECT_NE(message.find("DeviceContext"), std::string::npos);
    }
}
