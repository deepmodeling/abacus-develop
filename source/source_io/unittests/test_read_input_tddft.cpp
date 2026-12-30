#include "source_io/module_parameter/read_input.h"

#include <gtest/gtest.h>
#include <cstdio>
#include <fstream>

namespace
{
class ReadInputTddft : public testing::Test
{
  protected:
    const std::string filename = testing::TempDir() + "abacus_rt_orth_INPUT";

    void TearDown() override
    {
        std::remove(filename.c_str());
    }

    void read(const std::string& basis, const std::string& options, Parameter& param)
    {
        std::ofstream out(filename);
        out << "INPUT_PARAMETERS\nbasis_type " << basis << "\nntype 1\necutwfc 20\n"
               "esolver_type tddft\ncalculation md\nmd_nstep 1\nsymmetry -1\n" << options;
        out.close();
        ASSERT_TRUE(out.good());
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        reader.read_parameters(param, filename);
    }
};

TEST_F(ReadInputTddft, KeepsBasisDefaults)
{
    Parameter pw;
    read("pw", "", pw);
    EXPECT_EQ(pw.inp.td_orthonormal, "cholesky");
    Parameter pw_lowdin;
    read("pw", "td_orthonormal lowdin\n", pw_lowdin);
    EXPECT_EQ(pw_lowdin.inp.td_orthonormal, "lowdin");
    Parameter lcao;
    read("lcao", "", lcao);
    EXPECT_EQ(lcao.inp.td_orthonormal, "normalize");
    Parameter weighted;
    read("lcao", "td_orthonormal lowdin\n", weighted);
    EXPECT_EQ(weighted.inp.td_orthonormal, "lowdin");
    EXPECT_DOUBLE_EQ(weighted.inp.td_occ_thr, 1e-12);
    Parameter strict;
    read("lcao", "td_orthonormal lowdin\ntd_occ_thr 0\n", strict);
    EXPECT_DOUBLE_EQ(strict.inp.td_occ_thr, 0.0);
}

TEST_F(ReadInputTddft, RejectsInvalidMethodsAndCutoffs)
{
    Parameter param;
    EXPECT_EXIT(read("pw", "td_orthonormal normalize\n", param), testing::ExitedWithCode(1), "");
    EXPECT_EXIT(read("lcao", "td_orthonormal cholesky\n", param), testing::ExitedWithCode(1), "");
    EXPECT_EXIT(read("lcao", "td_occ_thr 1e-8\n", param), testing::ExitedWithCode(1), "");
    for (const std::string cutoff : {"-1e-12", "1", "nan"})
    {
        const std::string options = "td_orthonormal lowdin\ntd_occ_thr " + cutoff + "\n";
        EXPECT_EXIT(read("lcao", options, param), testing::ExitedWithCode(1), "");
    }
}
} // namespace
