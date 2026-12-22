#include "input_test_fixture.h"

TEST_F(InputTest, RejectsUnsupportedElpaGpuBeforeDeviceProbe)
{
    const std::string filename = testing::TempDir() + "elpa_gpu_compatibility_INPUT";
    const std::string parameters = "basis_type lcao\nks_solver elpa\ndevice gpu\nntype 1\n";
    const std::string reason = "device gpu with ks_solver elpa requires";
    expect_invalid_input(filename, parameters, reason);
}

TEST_F(InputTest, ElpaCpuSelectionIsUnchanged)
{
    const std::string filename = testing::TempDir() + "elpa_cpu_compatibility_INPUT";
    const std::string parameters = "basis_type lcao\nks_solver elpa\ndevice cpu\nntype 1\n";
#ifdef __ELPA
    Parameter param;
    read_parameters(filename, parameters, param);
    EXPECT_EQ(param.inp.device, "cpu");
    EXPECT_EQ(param.inp.ks_solver, "elpa");
#else
    const std::string reason = "Can not use elpa if abacus is not compiled with ELPA";
    expect_invalid_input(filename, parameters, reason);
#endif
}

TEST_F(InputTest, OtherCpuSolverIsUnchanged)
{
    const std::string filename = testing::TempDir() + "lapack_cpu_compatibility_INPUT";
    const std::string parameters = "basis_type lcao\nks_solver lapack\ndevice cpu\nntype 1\n";
    Parameter param;
    read_parameters(filename, parameters, param);
    EXPECT_EQ(param.inp.device, "cpu");
    EXPECT_EQ(param.inp.ks_solver, "lapack");
}
