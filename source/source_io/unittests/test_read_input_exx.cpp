#include "source_io/module_parameter/parameter.h"
#include "source_io/module_parameter/read_input.h"
#include "source_hamilt/module_xc/general_exx_info.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Match the existing serial INPUT target's friend helper definition.
class TestParameters
{
  public:
    static Input_para &input(Parameter &param) { return param.input; }
    static System_para &sys(Parameter &param) { return param.sys; }
};

static void expect_rejected(const ModuleIO::Input_Item &item, const Parameter &param, const std::string &message)
{
    // WARNING_QUIT writes to stdout. Capture it in the death-test child, including after exec.
    EXPECT_EXIT(
        {
            std::streambuf* diagnostic = std::cerr.rdbuf();
            std::cout.rdbuf(diagnostic);
            item.check_value(item, param);
        },
        ::testing::ExitedWithCode(1),
        ::testing::HasSubstr(message));
}

TEST(DeviceExxInput, SelectionAndValidation)
{
    ModuleIO::ReadInput readinput(0);
    Parameter param;
    using InputList = std::vector<std::pair<std::string, ModuleIO::Input_Item>>;
    InputList input_lists = readinput.get_input_lists();
    InputList::iterator it = std::find_if(
        input_lists.begin(), input_lists.end(),
        [](const std::pair<std::string, ModuleIO::Input_Item> &item) { return item.first == "device_exx"; });
    ASSERT_NE(it, input_lists.end());
    EXPECT_EQ(param.inp.device_exx, "cpu");
    EXPECT_EQ(it->second.default_value, "cpu");

    Input_para &input = TestParameters::input(param);
    input.basis_type = "lcao";
    input.device = "gpu";
    input.symmetry = "1";
    input.exx_symmetry_realspace = true;
    it->second.check_value(it->second, param);
    it->second.get_final_value(it->second, param);
    EXPECT_EQ(it->second.final_value.str(), "cpu");

    it->second.str_values = {"gpu"};
    it->second.read_value(it->second, param);
    EXPECT_EQ(param.inp.device_exx, "gpu");
    input.basis_type = "pw";
    expect_rejected(it->second, param, "device_exx=gpu requires basis_type=lcao and device=gpu");
    input.basis_type = "lcao";
    input.device = "cpu";
    expect_rejected(it->second, param, "device_exx=gpu requires basis_type=lcao and device=gpu");
    input.device = "gpu";

#ifdef __GPU_RI
    for (const std::string symmetry : {"1", "0", "-1"})
    {
        for (const bool realspace : {false, true})
        {
            input.symmetry = symmetry;
            input.exx_symmetry_realspace = realspace;
            EXPECT_NO_THROW(it->second.check_value(it->second, param));
            EXPECT_EQ(input.device_exx, "gpu");
            EXPECT_EQ(input.symmetry, symmetry);
            EXPECT_EQ(input.exx_symmetry_realspace, realspace);
        }
    }
#else
    expect_rejected(it->second, param, "device_exx=gpu requires a build with ENABLE_LIBRI_GPU=ON");
#endif

    it->second.str_values = {"cpu"};
    it->second.read_value(it->second, param);
    EXPECT_EQ(param.inp.device_exx, "cpu");
    input.symmetry = "1";
    input.exx_symmetry_realspace = true;
    it->second.check_value(it->second, param);
}

namespace
{
ModuleIO::Input_Item item_named(const ModuleIO::ReadInput& reader, const std::string& name)
{
    for (const std::pair<std::string, ModuleIO::Input_Item>& entry : reader.get_input_lists())
    {
        if (entry.first == name) return entry.second;
    }
    throw std::runtime_error("Missing INPUT registration: " + name);
}
} // namespace

TEST(ReadInputExx, HybridDefaults)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameter;
    Input_para &input = TestParameters::input(parameter);
    EXPECT_FALSE(xc_uses_exact_exchange("pbe"));
    EXPECT_TRUE(xc_uses_exact_exchange("pbe0"));
    EXPECT_TRUE(xc_uses_exact_exchange("hse"));
    EXPECT_TRUE(xc_uses_exact_exchange("cam_pbeh"));
    const std::vector<std::string> items = {
        "exx_fock_alpha", "exx_erfc_alpha", "exx_erfc_omega", "exx_ccp_rmesh_times", "exx_singularity_correction"};
    for (const std::string &basis_type : {"lcao", "pw"})
    {
        input.basis_type = basis_type;
        const std::string full_range_correction = basis_type == "pw" ? "gygi" : "spencer";
        for (const std::string &functional : {"PBE", "PBE0", "HSE", "CAM_PBEH"})
        {
            input.dft_functional = functional;
            input.exx_fock_alpha = {"default"};
            input.exx_erfc_alpha = {"default"};
            input.exx_erfc_omega = {"default"};
            input.exx_ccp_rmesh_times = "default";
            input.exx_singularity_correction = "default";
            for (const std::string &name : items)
            {
                ModuleIO::Input_Item item = item_named(reader, name);
                item.reset_value(item, parameter);
            }
            if (functional == "PBE")
            {
                EXPECT_TRUE(input.exx_fock_alpha.empty());
                EXPECT_TRUE(input.exx_erfc_alpha.empty());
                EXPECT_TRUE(input.exx_erfc_omega.empty());
                EXPECT_EQ(input.exx_ccp_rmesh_times, "1");
                EXPECT_EQ(input.exx_singularity_correction, "default");
            }
            else if (functional == "PBE0")
            {
                EXPECT_EQ(input.exx_fock_alpha, std::vector<std::string>{"0.25"});
                EXPECT_TRUE(input.exx_erfc_alpha.empty());
                EXPECT_EQ(input.exx_ccp_rmesh_times, "5");
                EXPECT_EQ(input.exx_singularity_correction, full_range_correction);
            }
            else if (functional == "HSE")
            {
                EXPECT_TRUE(input.exx_fock_alpha.empty());
                EXPECT_EQ(input.exx_erfc_alpha, std::vector<std::string>{"0.25"});
                EXPECT_EQ(input.exx_erfc_omega, std::vector<std::string>{"0.11"});
                EXPECT_EQ(input.exx_ccp_rmesh_times, "1.5");
                EXPECT_EQ(input.exx_singularity_correction, "limits");
            }
            else
            {
                EXPECT_EQ(input.exx_fock_alpha, std::vector<std::string>{"0.2"});
                EXPECT_EQ(input.exx_erfc_alpha, std::vector<std::string>{"0.8"});
                EXPECT_EQ(input.exx_erfc_omega, std::vector<std::string>{"0.7"});
                EXPECT_EQ(input.exx_singularity_correction, full_range_correction);
            }
        }
    }
}

TEST(ReadInputExx, RirsSymmetry)
{
    const int root = 0;
    ModuleIO::ReadInput reader(root);
    ModuleIO::Input_Item symmetry = item_named(reader, "symmetry");
    Parameter param;
    Input_para& inp = TestParameters::input(param);
    inp.basis_type = "lcao";
    symmetry.reset_value(symmetry, param);
    EXPECT_EQ(inp.symmetry, "1");
    inp.exx_method = "rirs";
    symmetry.reset_value(symmetry, param);
    EXPECT_EQ(inp.symmetry, "1");
    inp.symmetry = "default";
    symmetry.reset_value(symmetry, param);
    EXPECT_EQ(inp.symmetry, "0");
    inp.symmetry = "default";
    inp.lspinorb = true;
    symmetry.reset_value(symmetry, param);
    EXPECT_EQ(inp.symmetry, "-1");
}

TEST(ReadInputExx, RirsScreening)
{
    const int root = 0;
    ModuleIO::ReadInput reader(root);
    const ModuleIO::Input_Item method = item_named(reader, "exx_method");
    Parameter param;
    Input_para& inp = TestParameters::input(param);
    inp.basis_type = "lcao";
    inp.exx_method = "rirs";
    for (const std::string& xc : {"default", "HSE", "HYB_GGA_XC_HSE06", "xc_hyb_gga_xc_hse06", "cwp22"})
    {
        inp.dft_functional = xc;
        inp.exx_fock_alpha = {"default"};
        inp.exx_erfc_alpha = {"default"};
        inp.exx_erfc_omega = {"default"};
        for (const std::string& key : {"exx_fock_alpha", "exx_erfc_alpha", "exx_erfc_omega"})
        {
            ModuleIO::Input_Item term = item_named(reader, key);
            term.reset_value(term, param);
        }
        const std::string fraction = xc == "cwp22" ? "1" : "0.25";
        EXPECT_TRUE(inp.exx_fock_alpha.empty());
        EXPECT_EQ(inp.exx_erfc_alpha, std::vector<std::string>{fraction});
        EXPECT_EQ(inp.exx_erfc_omega, std::vector<std::string>{"0.11"});
        // This target deliberately compiles the INPUT reader without MPI.
        expect_rejected(method, param, "requires an MPI build");
    }
    inp.dft_functional = "pbe";
    inp.exx_erfc_alpha = {"0.25"};
    expect_rejected(method, param, "requires a screened hybrid");
    inp.dft_functional = "hse";
    inp.exx_fock_alpha = {"0.1"};
    expect_rejected(method, param, "zero unscreened exchange");
    inp.exx_fock_alpha.clear();
    inp.exx_erfc_alpha = {"0.35"};
    inp.exx_erfc_omega = {"0.12"};
    expect_rejected(method, param, "requires an MPI build");
    inp.exx_erfc_omega = {"0.12x"};
    expect_rejected(method, param, "numeric exchange parameters");
    inp.exx_erfc_omega = {"0"};
    expect_rejected(method, param, "positive exx_erfc_omega");
    inp.exx_erfc_omega.clear();
    expect_rejected(method, param, "one screened exchange term");
}

TEST(ReadInputExx, RirsPoolsAndIO)
{
    const int root = 0;
    ModuleIO::ReadInput reader(root);
    const ModuleIO::Input_Item method = item_named(reader, "exx_method");
    ModuleIO::Input_Item kpar = item_named(reader, "kpar");
    Parameter param;
    Input_para& inp = TestParameters::input(param);
    inp.basis_type = "lcao";
    inp.exx_method = "rirs";
    inp.kpar = 2;
    kpar.reset_value(kpar, param);
#ifdef __LCAO
    EXPECT_EQ(inp.kpar, 1);
    EXPECT_EQ(param.globalv.kpar_lcao, 2);
#endif
    expect_rejected(method, param, "kpar=1");
    inp.kpar = 1;
    kpar.reset_value(kpar, param);
    inp.bndpar = 2;
    expect_rejected(method, param, "bndpar=1");
    inp.bndpar = 1;
    inp.out_hsr[0] = 1;
    expect_rejected(method, param, "out_hsr");
    inp.out_hsr[0] = 0;
    inp.out_mat_xc[0] = 1;
    expect_rejected(method, param, "out_mat_xc");
    inp.out_mat_xc[0] = 0;
    inp.out_mat_xc2[0] = 1;
    expect_rejected(method, param, "out_mat_xc2");
    inp.out_mat_xc2[0] = 0;
    inp.out_eband = true;
    expect_rejected(method, param, "out_eband");
    inp.out_eband = false;
    inp.init_exx = "file";
    expect_rejected(method, param, "init_exx file");
    inp.init_exx = "none";
    inp.out_mat_exx[0] = 1;
    expect_rejected(method, param, "out_mat_exx");
    inp.out_mat_exx[0] = 0;
    inp.out_mat_exxk[0] = 1;
    expect_rejected(method, param, "out_mat_exxk");
    inp.out_mat_exxk[0] = 0;
    inp.out_ri_cv = true;
    expect_rejected(method, param, "out_ri_cv");
    inp.out_ri_cv = false;
    inp.out_unshrinked_v = true;
    expect_rejected(method, param, "out_unshrinked_v");
}
