#include "source_io/module_parameter/read_input.h"

#include <cstdio>
#include <fstream>
#include <gtest/gtest.h>
#include <string>
#include <unistd.h>
#include <utility>
#include <vector>

TEST(DavidsonInput, IterationLimitIncludesLcaoLinearResponse)
{
    ModuleIO::ReadInput schema(0);
    for (const std::pair<std::string, ModuleIO::Input_Item>& entry : schema.get_input_lists())
    {
        if (entry.first == "pw_diag_nmax")
        {
            const std::string availability = entry.second.get_availability();
            EXPECT_EQ(availability,
                      "(basis_type==pw and ks_solver in [cg, dav, dav_subspace, bpcg, ppcg, lobpcg]) or "
                      "(basis_type==lcao and esolver_type in [lr, ks-lr] and lr_solver==dav_subspace)");
            return;
        }
    }
    FAIL() << "pw_diag_nmax is missing from the INPUT schema";
}

TEST(LibxcDeviceInput, DefaultAndAllowedDevices)
{
    ModuleIO::ReadInput schema(0);
    for (const std::pair<std::string, ModuleIO::Input_Item>& entry : schema.get_input_lists())
    {
        if (entry.first == "device_xc")
        {
            const ModuleIO::InputDomain& domain = entry.second.domain;
            const Parameter defaults;
            EXPECT_EQ(domain.value(defaults).format(), "cpu");
            EXPECT_TRUE(domain.validate_explicit(entry.first, {"gpu"}).empty());
            EXPECT_FALSE(domain.validate_explicit(entry.first, {"auto"}).empty());

            const ModuleIO::InputValue gpu(std::string{"gpu"});
            const ModuleIO::InputValue cpu(std::string{"cpu"});
            ModuleIO::InputValues values = {{"device_xc", gpu}, {"device", cpu}};
            EXPECT_FALSE(domain.validate_requirements(entry.first, values).empty());
            values["device"] = gpu;
            EXPECT_TRUE(domain.validate_requirements(entry.first, values).empty());
            return;
        }
    }
    FAIL() << "device_xc is missing from the INPUT schema";
}

namespace
{
class PPCGInputTest : public testing::Test
{
  protected:
    std::string filename;

    void SetUp() override
    {
        const std::string pattern = testing::TempDir() + "ppcg-input-XXXXXX";
        std::vector<char> path(pattern.begin(), pattern.end());
        path.push_back('\0');
        const int descriptor = mkstemp(path.data());
        ASSERT_GE(descriptor, 0);
        close(descriptor);
        filename = path.data();
    }

    void TearDown() override { std::remove(filename.c_str()); }

    void write_input(const std::string &solver, const std::string &calculation)
    {
        std::ofstream out(filename);
        out << "INPUT_PARAMETERS\nbasis_type pw\nntype 1\necutwfc 20\n"
            << "ks_solver " << solver << "\ncalculation " << calculation << '\n';
        ASSERT_TRUE(out.good());
    }
};

TEST_F(PPCGInputTest, AcceptsScfAndNscf)
{
    for (const std::string calculation : {"scf", "nscf"})
    {
        for (const std::string solver : {"ppcg", "cg", "dav", "dav_subspace"})
        {
            SCOPED_TRACE(calculation);
            SCOPED_TRACE(solver);
            write_input(solver, calculation);
            ModuleIO::ReadInput reader(0);
            reader.check_ntype_flag = false;
            Parameter input;
            reader.read_parameters(input, filename);
            EXPECT_EQ(input.inp.ks_solver, solver);
            EXPECT_EQ(input.inp.calculation, calculation);
            EXPECT_EQ(input.inp.ppcg_rr_step, 1);
        }
    }
}

TEST_F(PPCGInputTest, ReadsPositiveRitzInterval)
{
    write_input("ppcg", "scf");
    std::ofstream out(filename, std::ios::app);
    out << "ppcg_rr_step 4\n";
    out.close();
    ModuleIO::ReadInput reader(0);
    reader.check_ntype_flag = false;
    Parameter input;
    reader.read_parameters(input, filename);
    EXPECT_EQ(input.inp.ppcg_rr_step, 4);
}

TEST_F(PPCGInputTest, RejectsGpuWithoutHostDeviceFallback)
{
    // Exercise the registered support rule without requiring a GPU runtime.
    // A CPU-only reader rejects GPU hardware before checking dependencies.
    ModuleIO::ReadInput reader(0);
    ModuleIO::InputValues values = {{"basis_type", ModuleIO::InputValue(std::string("pw"))},
        {"ks_solver", ModuleIO::InputValue(std::string("ppcg"))},
        {"esolver_type", ModuleIO::InputValue(std::string("ksdft"))},
        {"calculation", ModuleIO::InputValue(std::string("scf"))},
        {"device", ModuleIO::InputValue(std::string("gpu"))}};
    bool found_solver = false;
    for (const std::pair<std::string, ModuleIO::Input_Item> &entry : reader.get_input_lists())
    {
        if (entry.first == "ks_solver")
        {
            found_solver = true;
            const std::string rejected = entry.second.domain.validate_requirements(entry.first, values);
            EXPECT_NE(rejected.find("device==cpu"), std::string::npos);
            values["device"] = ModuleIO::InputValue(std::string("cpu"));
            EXPECT_TRUE(entry.second.domain.validate_requirements(entry.first, values).empty());
        }
    }
    EXPECT_TRUE(found_solver);
}

TEST_F(PPCGInputTest, RejectsNonpositiveRitzInterval)
{
    for (const int interval : {0, -1})
    {
        write_input("ppcg", "scf");
        std::ofstream out(filename, std::ios::app);
        out << "ppcg_rr_step " << interval << '\n';
        out.close();
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        Parameter input;
        testing::internal::CaptureStdout();
        EXPECT_EXIT(reader.read_parameters(input, filename), testing::ExitedWithCode(1), "");
        const std::string output = testing::internal::GetCapturedStdout();
        EXPECT_NE(output.find("ppcg_rr_step"), std::string::npos);
        EXPECT_NE(output.find("value>=1"), std::string::npos);
    }
}
} // namespace
