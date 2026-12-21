#include "source_base/module_out/filename.h"

#include "gtest/gtest.h"

#include <string>
#include <vector>

#ifdef __MPI
#include "mpi.h"
#endif

TEST(GenWfcLcaoFnameTest, OutType1GammaOnlyOutAppFlagTrue)
{
    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int ik = 0;
    const std::vector<int> ik2iktot = {0};
    const int nspin = 1;
    const int nkstot = 1;
    const int out_type = 1;
    const int out_app_flag = 1;
    const bool gamma_only = true;
    // if out_app_flag = 1 (append), then the 'g' label will not show up
    const int istep = 0;

    // A plain LCAO wavefunction file carries none of the optional blocks.
    const int band = 0;
    const std::string component = "";
    const int band_group = 0;
    const std::string variant = "";
    const int spin = 0;
    std::string result = ModuleIO::filename_output(directory, property, basis, ik, ik2iktot,
        nspin, nkstot, out_type, out_app_flag, gamma_only, istep, -1,
        band, component, band_group, variant, spin);

    // output .txt file when out_type=1
    std::string expected_output = "wf_nao.txt";

    EXPECT_EQ(result, expected_output);
}

TEST(GenWfcLcaoFnameTest, OutType2GammaOnlyOutAppFlagFalse)
{
    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int ik = 1;
    const std::vector<int> ik2iktot = {0,1};
    const int nspin = 2;
    const int nkstot = 2;
    const int out_type = 2;
    const int out_app_flag = 0;
    const bool gamma_only = true;
    // if out_app_flag = 0 (overwrite a fixed file), the 'g' label never appears
    const int istep = 2;

    // A plain LCAO wavefunction file carries none of the optional blocks.
    const int band = 0;
    const std::string component = "";
    const int band_group = 0;
    const std::string variant = "";
    const int spin = 0;
    std::string result = ModuleIO::filename_output(directory, property, basis, ik, ik2iktot,
        nspin, nkstot, out_type, out_app_flag, gamma_only, istep, -1,
        band, component, band_group, variant, spin);

    // output .dat file when out_type=2
    std::string expected_output = "wfs2_nao.dat";
    EXPECT_EQ(result, expected_output);
}

TEST(GenWfcLcaoFnameTest, OutType3Cube)
{
    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int ik = 2;
    const std::vector<int> ik2iktot = {0,1,2};
    const int nspin = 1;
    const int nkstot = 3;
    const int out_type = 3;
    const int out_app_flag = 1;
    const bool gamma_only = false;
    const int istep = 3;

    // A plain LCAO wavefunction file carries none of the optional blocks.
    const int band = 0;
    const std::string component = "";
    const int band_group = 0;
    const std::string variant = "";
    const int spin = 0;
    std::string result = ModuleIO::filename_output(directory, property, basis, ik, ik2iktot,
        nspin, nkstot, out_type, out_app_flag, gamma_only, istep, -1,
        band, component, band_group, variant, spin);

    std::string expected_output = "wfk3_nao.cube";
    EXPECT_EQ(result, expected_output);
}

TEST(GenWfcLcaoFnameTest, OutTypeInvalid)
{
    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int ik = 2;
    const std::vector<int> ik2iktot = {0,1,2};
    const int nspin = 1;
    const int nkstot = 3;
    const int out_type = 4;
    const int out_app_flag = 1;
    const bool gamma_only = false;
    const int istep = 3;

#ifdef __MPI
    int my_rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    if (my_rank != 0)
    {
        return;
    }
#endif

    // An unsupported out_type must abort instead of falling back to .txt.
    // A plain LCAO wavefunction file carries none of the optional blocks.
    const int band = 0;
    const std::string component = "";
    const int band_group = 0;
    const std::string variant = "";
    const int spin = 0;
    EXPECT_EXIT(ModuleIO::filename_output(directory, property, basis, ik, ik2iktot,
                nspin, nkstot, out_type, out_app_flag, gamma_only, istep, -1,
                band, component, band_group, variant, spin),
                ::testing::ExitedWithCode(1),
                "");
}

// ---------------------------------------------------------------------------
// out_app_flag = 2 (write to a per-step subdirectory) is the only mode that
// embeds the g{N} suffix in the filename; directory routing is handled by the
// caller.
// ---------------------------------------------------------------------------
TEST(GenWfcLcaoFnameTest, OutAppFlagMode2EmbedsStep)
{
    const std::string directory = "";
    const std::string property = "wf";
    const std::string basis = "nao";
    const int ik = 1;
    const std::vector<int> ik2iktot = {0, 1};
    const int nspin = 2;
    const int nkstot = 2;
    const int out_type = 2;
    const int out_app_flag = 2;
    const bool gamma_only = true;
    const int istep = 2;

    // A plain LCAO wavefunction file carries none of the optional blocks.
    const int band = 0;
    const std::string component = "";
    const int band_group = 0;
    const std::string variant = "";
    const int spin = 0;
    std::string result = ModuleIO::filename_output(
        directory, property, basis, ik, ik2iktot, nspin, nkstot,
        out_type, out_app_flag, gamma_only, istep, -1,
        band, component, band_group, variant, spin);

    // Same g-suffixed naming as mode 0.
    std::string expected_output = "wfs2g3_nao.dat";
    EXPECT_EQ(result, expected_output);
}
