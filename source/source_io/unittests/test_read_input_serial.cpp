#include "source_io/module_parameter/read_input.h"

#include "source_base/module_device/device.h"
#include "source_base/tool_quit.h"
#include "source_io/module_parameter/parameter.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <cstdio>
#include <fstream>
#include <functional>
#include <stdexcept>
#if defined(__ELPA) && defined(_OPENMP)
#include <omp.h>
#endif

// mock
namespace GlobalV
{
int NPROC = 1;
int MY_RANK = 0;
std::ofstream ofs_running;
std::ofstream ofs_warning;
} // namespace GlobalV
namespace ModuleBase
{
void TITLE(const std::string& class_name, const std::string& function_name, const bool disable)
{
}
namespace GlobalFunc
{
bool SCAN_BEGIN(std::ifstream& ifs, const std::string& TargetName, const bool restart, const bool ifwarn)
{
    return false;
}
} // namespace GlobalFunc
namespace Global_File
{
void make_dir_out(const std::string& suffix,
                  const std::string& calculation,
                  const bool& out_dir,
                  const bool& out_wfc_dir,
                  const int rank,
                  const bool& restart,
                  const bool out_alllog,
                  const std::string& global_out_dir,
                  const std::string& global_matrix_dir,
                  const std::string& global_wfc_dir,
                  const std::string& global_mlkedf_descriptor_dir,
                  const std::string& global_deepks_label_elec_dir,
                  const std::string& log_file,
                  const bool of_ml_gene_data,
                  const bool deepks_out_freq_elec)
{
}
} // namespace Global_File
} // namespace ModuleBase

/************************************************
 *  unit test of read_input_test.cpp
 ***********************************************/

/**
 * - Tested Functions:
 *   - Selfconsistent_Read:
 *     - read empty INPUT file and write INPUT.ref back
 *     - read INPUT.ref file again and write INPUT
 *   - Check:
 *     - check_mode = true
 */

class InputTest : public testing::Test
{
  protected:
    void TearDown() override
    {
        set_nproc(1);
    }

    void set_nproc(const int nproc)
    {
        GlobalV::NPROC = nproc;
    }

    void write_input(const std::string& filename, const std::string& parameters)
    {
        std::ofstream input(filename.c_str());
        input << "INPUT_PARAMETERS\n" << parameters;
    }

    void read_parameters(const std::string& filename, const std::string& parameters, Parameter& param)
    {
        param.set_pal_param(0, GlobalV::NPROC, 1);
        write_input(filename, parameters);
        ModuleIO::ReadInput readinput(0);
        readinput.check_ntype_flag = false;
        try
        {
            readinput.read_parameters(param, filename);
        }
        catch (...)
        {
            std::remove(filename.c_str());
            throw;
        }
        EXPECT_EQ(std::remove(filename.c_str()), 0);
    }

    void expect_invalid_input(const std::string& filename,
                              const std::string& parameters,
                              const std::string& reason)
    {
        Parameter param;
        testing::internal::CaptureStdout();
        EXPECT_THROW(read_parameters(filename, parameters, param), std::runtime_error);
        const std::string output = testing::internal::GetCapturedStdout();
        EXPECT_THAT(output, testing::HasSubstr(reason));
    }

    bool compare_two_files(const std::string& filename1, const std::string& filename2)
    {
        std::ifstream file1(filename1.c_str());
        std::ifstream file2(filename2.c_str());
        EXPECT_TRUE(file1.is_open());
        EXPECT_TRUE(file2.is_open());

        std::string line1, line2;
        int lineNumber = 1;
        bool allpass = true;
        while (std::getline(file1, line1) && std::getline(file2, line2))
        {
            std::istringstream iss1(line1);
            std::istringstream iss2(line2);

            std::string col1_file1, col2_file1;
            std::string col1_file2, col2_file2;

            // read two columns from each file
            iss1 >> col1_file1 >> col2_file1;
            iss2 >> col1_file2 >> col2_file2;

            // compare two columns
            // compare two columns
            if (col1_file1 != col1_file2 || col2_file1 != col2_file2)
            {
                std::cout << "Mismatch found at line " << lineNumber << " in files " << filename1 << " and "
                          << filename2 << std::endl;
                std::cout << "File1: " << col1_file1 << " " << col2_file1 << std::endl;
                std::cout << "File2: " << col1_file2 << " " << col2_file2 << std::endl;
                allpass = false;
            }

            lineNumber++;
        }

        file1.close();
        file2.close();
        return allpass;
    }
};

TEST_F(InputTest, Selfconsistent_Read)
{
    ModuleIO::ReadInput readinput(0);
    readinput.check_ntype_flag = false;
    { // PW
        std::ofstream emptyfile("empty_INPUT");
        emptyfile << "INPUT_PARAMETERS";
        emptyfile.close();
        Parameter param;
        // readinput.read_parameters(param, "./empty_INPUT");
        EXPECT_NO_THROW(readinput.read_parameters(param, "./empty_INPUT"));
        EXPECT_EQ(param.inp.device, "cpu");
        readinput.write_parameters(param, "./my_INPUT1");
        readinput.clear();
        // readinput.read_parameters(param, "./my_INPUT1");
        EXPECT_NO_THROW(readinput.read_parameters(param, "./my_INPUT1"));
        readinput.write_parameters(param, "./my_INPUT2");
        EXPECT_TRUE(compare_two_files("./my_INPUT1", "./my_INPUT2"));
        EXPECT_TRUE(std::remove("./empty_INPUT") == 0);
        EXPECT_TRUE(std::remove("./my_INPUT1") == 0);
        EXPECT_TRUE(std::remove("./my_INPUT2") == 0);
        readinput.clear();
    }
    { // LCAO
        std::ofstream emptyfile("empty_INPUT");
        emptyfile << "INPUT_PARAMETERS\n";
        emptyfile << "basis_type           lcao";
        emptyfile.close();
        Parameter param;
        // readinput.read_parameters(param, "./empty_INPUT");
        EXPECT_NO_THROW(readinput.read_parameters(param, "./empty_INPUT"));
        readinput.write_parameters(param, "./my_INPUT1");
        readinput.clear();
        // readinput.read_parameters(param, "./my_INPUT1");
        EXPECT_NO_THROW(readinput.read_parameters(param, "./my_INPUT1"));
        readinput.write_parameters(param, "./my_INPUT2");
        EXPECT_TRUE(compare_two_files("./my_INPUT1", "./my_INPUT2"));
        EXPECT_TRUE(std::remove("./empty_INPUT") == 0);
        EXPECT_TRUE(std::remove("./my_INPUT1") == 0);
        EXPECT_TRUE(std::remove("./my_INPUT2") == 0);
        readinput.clear();
    }
}

TEST_F(InputTest, EnvironmentFailureDoesNotCommitDefaults)
{
    const ModuleIO::InputContext context = ModuleIO::InputContext::detect(1);
    const std::string expected = ModuleIO::validate_input_device_capability("gpu", context);
    if (expected.empty()) { GTEST_SKIP() << "Requires an unavailable GPU."; }
    const std::string filename = testing::TempDir() + "environment_gate_INPUT";
    write_input(filename, "device gpu\ncalculation md\nmd_type npt\nmd_pfirst -2.5\n");
    ModuleIO::ReadInput reader(0);
    reader.check_ntype_flag = false;
    Parameter param;
    testing::internal::CaptureStdout();
    EXPECT_THROW(reader.read_parameters(param, filename), std::runtime_error);
    const std::string output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr(expected));
    // Explicit parsing may populate requests; no omitted staged default or
    // resolution record may be committed after the environment gate fails.
    EXPECT_EQ(param.inp.device, "gpu");
    EXPECT_DOUBLE_EQ(param.mdp.md_pfirst, -2.5);
    EXPECT_FALSE(param.inp.cal_force);
    EXPECT_FALSE(param.inp.cal_stress);
    EXPECT_EQ(param.inp.diago_proc, 0);
    EXPECT_EQ(param.mdp.md_pcouple, "none");
    EXPECT_DOUBLE_EQ(param.mdp.md_plast, -1.0);
    EXPECT_TRUE(reader.resolutions().empty());
    EXPECT_EQ(std::remove(filename.c_str()), 0);
}

TEST_F(InputTest, InvalidProcessCountDoesNotCommitDefaults)
{
    for (const std::string& count : {std::string("-1"), std::string("5")})
    {
        const std::string filename = testing::TempDir() + "process_bounds_INPUT";
        const std::string fields = "basis_type pw\ncalculation md\nmd_type npt\nmd_pfirst -2.5\ndiago_proc " + count + "\n";
        write_input(filename, fields);
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        Parameter param;
        param.set_pal_param(0, 4, 1);
        testing::internal::CaptureStdout();
        EXPECT_THROW(reader.read_parameters(param, filename), std::runtime_error);
        const std::string output = testing::internal::GetCapturedStdout();
        EXPECT_THAT(output, testing::HasSubstr("diago_proc"));
        EXPECT_FALSE(param.inp.cal_force);
        EXPECT_FALSE(param.inp.cal_stress);
        EXPECT_EQ(param.mdp.md_pcouple, "none");
        EXPECT_DOUBLE_EQ(param.mdp.md_plast, -1.0);
        EXPECT_DOUBLE_EQ(param.mdp.md_pfirst, -2.5);
        EXPECT_TRUE(reader.resolutions().empty());
        EXPECT_EQ(std::remove(filename.c_str()), 0);
    }
}

TEST_F(InputTest, RejectAutoDevice)
{
    std::ofstream input("auto_device_INPUT");
    input << "INPUT_PARAMETERS\n"
          << "device auto\n";
    input.close();

    ModuleIO::ReadInput readinput(0);
    readinput.check_ntype_flag = false;
    Parameter param;
    EXPECT_THROW(readinput.read_parameters(param, "./auto_device_INPUT"), std::runtime_error);
    EXPECT_TRUE(std::remove("./auto_device_INPUT") == 0);
}

TEST_F(InputTest, DeviceExxCpuSymmetry)
{
    const std::string filename = testing::TempDir() + "device_exx_cpu_INPUT";
    const std::string input = "basis_type lcao\ndft_functional hse\nks_solver lapack\ndevice_exx cpu\n";
    for (const std::string symmetry : {"", "symmetry 1\n"})
    {
        SCOPED_TRACE(symmetry);
        Parameter param;
        const std::string parameters = input + symmetry;
        ASSERT_NO_THROW(read_parameters(filename, parameters, param));
        EXPECT_EQ(param.inp.device_exx, "cpu");
        EXPECT_EQ(param.inp.symmetry, "1");
        EXPECT_TRUE(param.inp.exx_symmetry_realspace);
    }
}

#ifdef __GPU_RI
TEST_F(InputTest, DeviceExxGpuScfSymmetry)
{
    if (!base_device::information::probe_gpu_availability())
    {
        GTEST_SKIP() << "GPU EXX reader validation requires a visible GPU";
    }
    const std::string filename = testing::TempDir() + "device_exx_gpu_scf_INPUT";
    // The serial reader needs an explicit LAPACK solver; its default GPU
    // eigensolver requires MPI, independently of the EXX device selection.
    const std::string input = "basis_type lcao\ndft_functional hse\nks_solver lapack\ndevice gpu\ndevice_exx gpu\n";
    for (const std::string symmetry :
        {"", "symmetry 1\n", "symmetry 1\nexx_symmetry_realspace 0\n", "symmetry 1\nexx_symmetry_realspace 1\n"})
    {
        SCOPED_TRACE(symmetry);
        Parameter param;
        const std::string parameters = input + symmetry;
        ASSERT_NO_THROW(read_parameters(filename, parameters, param));
        EXPECT_EQ(param.inp.calculation, "scf");
        EXPECT_EQ(param.inp.device_exx, "gpu");
        EXPECT_EQ(param.inp.symmetry, "1");
        const bool realspace = symmetry.find("exx_symmetry_realspace 0") == std::string::npos;
        EXPECT_EQ(param.inp.exx_symmetry_realspace, realspace);
    }
    for (const std::string symmetry : {"0", "-1"})
    {
        SCOPED_TRACE(symmetry);
        Parameter param;
        const std::string parameters = input + "symmetry " + symmetry + "\n";
        ASSERT_NO_THROW(read_parameters(filename, parameters, param));
        EXPECT_EQ(param.inp.device_exx, "gpu");
        EXPECT_EQ(param.inp.symmetry, symmetry);
        EXPECT_FALSE(param.inp.exx_symmetry_realspace);
    }
}

TEST_F(InputTest, DeviceExxGpuMdEffectiveSymmetry)
{
    if (!base_device::information::probe_gpu_availability())
    {
        GTEST_SKIP() << "GPU EXX reader validation requires a visible GPU";
    }
    const std::string filename = testing::TempDir() + "device_exx_gpu_md_INPUT";
    const std::string input = "basis_type lcao\ndft_functional hse\nks_solver lapack\ndevice gpu\ndevice_exx gpu\n"
                              "calculation md\nmd_type nve\nmd_tfirst 300\nsymmetry 1\n";
    Parameter param;
    ASSERT_NO_THROW(read_parameters(filename, input, param));
    EXPECT_EQ(param.inp.calculation, "md");
    EXPECT_EQ(param.inp.device, "gpu");
    EXPECT_EQ(param.inp.device_exx, "gpu");
    EXPECT_EQ(param.inp.symmetry, "0");
    EXPECT_FALSE(param.inp.exx_symmetry_realspace);
}
#endif

TEST_F(InputTest, ValidateRelaxMethodScalar)
{
    for (const std::string method : {"cg", "cg_trad", "bfgs", "bfgs_trad", "sd", "cg_bfgs", "lbfgs"})
    {
        Parameter param;
        EXPECT_NO_THROW(read_parameters("relax_scalar_INPUT", "relax_method " + method + " # comment\n", param));
        EXPECT_EQ(param.inp.relax_method, method);
        EXPECT_EQ(param.inp.uses_simultaneous_relaxation(), method == "cg");

        const std::string output = testing::TempDir() + "relax_scalar_roundtrip_INPUT";
        ModuleIO::ReadInput writer(0);
        writer.write_parameters(param, output);
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        Parameter restored;
        EXPECT_NO_THROW(reader.read_parameters(restored, output));
        EXPECT_EQ(restored.inp.relax_method, method);
        EXPECT_EQ(std::remove(output.c_str()), 0);
    }
    const std::string invalid_method_message
        = "Expected one String from {cg, cg_trad, bfgs, bfgs_trad, sd, cg_bfgs, lbfgs}.";
    for (const std::string invalid : {"", "none", "cg 1", "cg 2", "bfgs 1", "bfgs 2", "sd 1", "cg_trad 1", "cg 2 extra"})
    {
        expect_invalid_input("relax_invalid_INPUT", "relax_method " + invalid + "\n",
                             invalid_method_message);
    }
    expect_invalid_input("relax_new_removed_INPUT", "relax_new 1\n", "Unknown INPUT parameter 'relax_new'");
}

TEST_F(InputTest, ValidateNoncollinearSpin)
{
    Parameter valid_param;
    EXPECT_NO_THROW(read_parameters("noncolin_valid_INPUT", "noncolin 1\nnspin 4\n", valid_param));

    expect_invalid_input("noncolin_missing_nspin_INPUT",
                         "noncolin 1\n",
                         "Requires nspin==4");
    expect_invalid_input("noncolin_invalid_nspin_INPUT",
                         "noncolin 1\nnspin 2\n",
                         "Requires nspin==4");
    expect_invalid_input("soc_missing_nspin_INPUT",
                         "lspinorb 1\n",
                         "Requires nspin==4");
}

TEST_F(InputTest, ValidateSdftStochasticBands)
{
    Parameter all_param;
    EXPECT_NO_THROW(read_parameters("sdft_all_INPUT", "esolver_type sdft\nnbands_sto all\n", all_param));
    EXPECT_EQ(all_param.inp.esolver_type, "sdft");

    Parameter relaxed_limit_param;
    EXPECT_NO_THROW(read_parameters("sdft_relaxed_limit_INPUT",
                                    "esolver_type sdft\nnbands_sto 100001\n",
                                    relaxed_limit_param));
    EXPECT_EQ(relaxed_limit_param.inp.nbands_sto, 100001);

    expect_invalid_input("sdft_zero_INPUT",
                         "esolver_type sdft\nnbands_sto 00\n",
                         "nbands_sto should be in the range of 1 to 1000000 or be all");
    expect_invalid_input("ksdft_zero_INPUT",
                         "esolver_type ksdft\nnbands_sto 0\n",
                         "nbands_sto should be in the range of 1 to 1000000 or be all");
    expect_invalid_input("sdft_fractional_INPUT",
                         "esolver_type sdft\nnbands_sto 1.5\n",
                         "nbands_sto should be in the range of 1 to 1000000 or be all");
}

TEST_F(InputTest, ValidateBandParallelization)
{
    set_nproc(4);
    Parameter valid_param;
    EXPECT_NO_THROW(read_parameters("bndpar_valid_INPUT",
                                    "esolver_type sdft\nnbands_sto all\nkpar 2\nbndpar 2\n",
                                    valid_param));
    EXPECT_EQ(valid_param.inp.bndpar, 2);

    Parameter bpcg_param;
    EXPECT_NO_THROW(read_parameters("bndpar_bpcg_INPUT", "ks_solver bpcg\nbndpar 2\n", bpcg_param));
    EXPECT_EQ(bpcg_param.inp.bndpar, 2);

    expect_invalid_input("bndpar_zero_INPUT", "bndpar 0\n", "bndpar must be greater than 0");
    expect_invalid_input("bndpar_wrong_solver_INPUT",
                         "bndpar 2\n",
                         "bndpar > 1 requires esolver_type=sdft or ks_solver=bpcg");
    expect_invalid_input("bndpar_kpar_not_divisible_INPUT",
                         "esolver_type sdft\nnbands_sto all\nkpar 2\nbndpar 4\n",
                         "The number of processors can not be divided by kpar * bndpar");

    set_nproc(3);
    expect_invalid_input("bndpar_not_divisible_INPUT",
                         "esolver_type sdft\nnbands_sto all\nbndpar 2\n",
                         "The number of processors can not be divided by bndpar");

    set_nproc(1);
    expect_invalid_input("bndpar_too_large_INPUT",
                         "esolver_type sdft\nnbands_sto all\nbndpar 2\n",
                         "bndpar can not exceed the number of MPI processes");
}

TEST_F(InputTest, ValidateLrRequiresNscf)
{
    // esolver_type=lr reads the ground state wave function from a separate SCF run,
    // so it cannot be combined with a self-consistent calculation.
    expect_invalid_input("lr_scf_INPUT",
                         "esolver_type lr\n",
                         "esolver_type=lr requires calculation=nscf");
    expect_invalid_input("lr_explicit_scf_INPUT",
                         "esolver_type lr\ncalculation scf\n",
                         "esolver_type=lr requires calculation=nscf");

    Parameter valid_param;
    EXPECT_NO_THROW(read_parameters("lr_nscf_INPUT",
                                    "esolver_type lr\ncalculation nscf\n",
                                    valid_param));
    EXPECT_EQ(valid_param.inp.esolver_type, "lr");
    EXPECT_EQ(valid_param.inp.calculation, "nscf");
}

TEST_F(InputTest, RejectComplexLrForcesBeforeSCF)
{
    const std::string base = "basis_type lcao\nesolver_type ks-lr\ngamma_only 0\n";
    const std::string reason = "currently require gamma_only=1";
    const std::string cg = base + "cal_force 1\nlr_grad_solver cg\n";
    const std::string lapack = base + "cal_force 1\nlr_grad_solver lapack\n";
    const std::string relax = base + "calculation relax\n";
    expect_invalid_input("complex_force_cg_INPUT", cg, reason);
    expect_invalid_input("complex_force_lapack_INPUT", lapack, reason);
    expect_invalid_input("complex_relax_INPUT", relax, reason);

    Parameter valid;
    const std::string spectra = base + "cal_force 0\n";
    EXPECT_NO_THROW(read_parameters("complex_spectra_INPUT", spectra, valid));
    EXPECT_FALSE(valid.inp.gamma_only);
    EXPECT_FALSE(valid.inp.cal_force);
}

TEST_F(InputTest, ValidateDeepksOutputFrequency)
{
    Parameter default_param;
    EXPECT_NO_THROW(read_parameters("deepks_freq_default_INPUT", "", default_param));
    EXPECT_EQ(default_param.inp.deepks_out_freq_elec, 0);
    EXPECT_EQ(default_param.inp.deepks_out_freq_exx, 0);

    Parameter disabled_param;
    EXPECT_NO_THROW(read_parameters(
        "deepks_freq_disabled_INPUT", "deepks_out_freq_elec 0\ndeepks_out_freq_exx 0\n", disabled_param));
    EXPECT_EQ(disabled_param.inp.deepks_out_freq_elec, 0);
    EXPECT_EQ(disabled_param.inp.deepks_out_freq_exx, 0);

    expect_invalid_input(
        "deepks_freq_negative_INPUT", "deepks_out_freq_elec -1\n",
        "Invalid INPUT parameter 'deepks_out_freq_elec': supplied '-1'. Expected one Integer satisfying value>=0.");
    expect_invalid_input(
        "deepks_freq_without_labels_INPUT", "deepks_out_freq_elec 2\ndeepks_out_labels 0\n",
        "Requires deepks_out_labels>0");

    expect_invalid_input(
        "deepks_exx_freq_negative_INPUT", "deepks_out_freq_exx -1\n",
        "Invalid INPUT parameter 'deepks_out_freq_exx': supplied '-1'. Expected one Integer satisfying value>=0.");
    expect_invalid_input(
        "deepks_exx_freq_without_labels_INPUT", "deepks_out_freq_exx 2\ndeepks_out_labels 0\n",
        "Requires deepks_out_labels>0");

    Parameter enabled_param;
    testing::internal::CaptureStdout();
    EXPECT_THROW(
        read_parameters(
            "deepks_freq_enabled_INPUT",
            "deepks_out_freq_elec 2\n"
            "deepks_out_freq_exx 3\n"
            "deepks_out_labels 1\n",
            enabled_param),
        std::runtime_error);
    const std::string output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("please compile with DeePKS"));
    EXPECT_EQ(enabled_param.inp.deepks_out_freq_elec, 2);
    EXPECT_EQ(enabled_param.inp.deepks_out_freq_exx, 3);

    Parameter exx_only_param;
    testing::internal::CaptureStdout();
    EXPECT_THROW(
        read_parameters(
            "deepks_exx_freq_enabled_INPUT", "deepks_out_freq_exx 1\ndeepks_out_labels 1\n", exx_only_param),
        std::runtime_error);
    EXPECT_THAT(testing::internal::GetCapturedStdout(), testing::HasSubstr("please compile with DeePKS"));
    EXPECT_EQ(exx_only_param.inp.deepks_out_freq_elec, 0);
    EXPECT_EQ(exx_only_param.inp.deepks_out_freq_exx, 1);
}

TEST_F(InputTest, DeepksPairRequiresCompiledSupport)
{
    const std::string pair_input = "basis_type lcao\ndeepks_pair 1\ndeepks_out_labels 1\n"
                                   "deepks_out_freq_elec 2\ndft_functional pbe\n";
    Parameter enabled_param;
    testing::internal::CaptureStdout();
    EXPECT_THROW(
        read_parameters(
            "deepks_pair_enabled_INPUT", pair_input + "deepks_pair_base pbe\ndeepks_pair_target lda\n", enabled_param),
        std::runtime_error);
    EXPECT_THAT(testing::internal::GetCapturedStdout(), testing::HasSubstr("please compile with DeePKS"));
    EXPECT_EQ(enabled_param.inp.deepks_out_freq_elec, 2);
}

TEST_F(InputTest, RejectRetiredDeepksBaseParameter)
{
    expect_invalid_input("deepks_old_base_INPUT", "deepks_out_base pbe\n", "Unknown INPUT parameter 'deepks_out_base'");
}

TEST_F(InputTest, ValidateDeepksPairSelection)
{
    ModuleIO::ReadInput reader(0);
    Parameter param;
    const std::function<void(const std::string &, const std::string &)> assign =
        [&](const std::string &key, const std::string &value)
    {
        for (const std::pair<std::string, ModuleIO::Input_Item> &entry : reader.get_input_lists())
        {
            if (entry.first == key)
            {
                ModuleIO::Input_Item supplied(key);
                supplied.str_values = {value};
                entry.second.read_value(supplied, param);
                return;
            }
        }
        FAIL() << "Unregistered parameter: " << key;
    };
    EXPECT_FALSE(param.inp.deepks_pair_fixed_dm);
    EXPECT_FALSE(param.inp.deepks_pair);
    assign("deepks_pair", "1");
    assign("deepks_out_labels", "1");
    assign("dft_functional", "PBE");
    assign("deepks_pair_base", "LDA");
    assign("deepks_pair_target", "pBe");
    for (const std::pair<std::string, ModuleIO::Input_Item> &entry : reader.get_input_lists())
    {
        if (entry.first != "deepks_pair_fixed_dm")
        {
            continue;
        }
        const ModuleIO::Input_Item &fixed = entry.second;
        assign("deepks_pair_fixed_dm", "1");
        assign("basis_type", "lcao");
        assign("symmetry", "0");
        EXPECT_THROW(fixed.check_value(fixed, param), std::runtime_error);
        assign("init_chg", "dmr");
        EXPECT_THROW(fixed.check_value(fixed, param), std::runtime_error);
        assign("init_chg", "dmk");
        param.set_pal_param(0, 4, 1);
        EXPECT_NO_THROW(fixed.check_value(fixed, param));
        assign("diago_proc", "2");
        EXPECT_THROW(fixed.check_value(fixed, param), std::runtime_error);
        assign("diago_proc", "4");
        EXPECT_NO_THROW(fixed.check_value(fixed, param));
        assign("diago_proc", "0");
        for (const std::string key : {"cal_force", "cal_stress", "deepks_out_freq_elec", "deepks_out_freq_exx"})
        {
            assign(key, "1");
            EXPECT_THROW(fixed.check_value(fixed, param), std::runtime_error);
            assign(key, "0");
        }
        assign("deepks_pair", "0");
        EXPECT_THROW(fixed.check_value(fixed, param), std::runtime_error);
        assign("deepks_pair", "1");
        assign("deepks_pair_fixed_dm", "0");
        assign("init_chg", "atomic");
    }
    for (const std::pair<std::string, ModuleIO::Input_Item> &entry : reader.get_input_lists())
    {
        if (entry.first != "deepks_pair")
        {
            continue;
        }
        const ModuleIO::Input_Item &item = entry.second;
        item.reset_value(item, param);
        EXPECT_EQ(param.inp.deepks_pair_base, "lda");
        EXPECT_EQ(param.inp.deepks_pair_target, "pbe");
        EXPECT_NO_THROW(item.check_value(item, param));
        assign("dft_functional", "lda");
        EXPECT_NO_THROW(item.check_value(item, param));
        assign("dft_functional", "blyp");
        EXPECT_THROW(item.check_value(item, param), std::runtime_error);
        assign("dft_functional", "pbe");
        assign("nspin", "2");
        EXPECT_THROW(item.check_value(item, param), std::runtime_error);
        assign("nspin", "1");
        assign("deepks_bandgap", "1");
        EXPECT_THROW(item.check_value(item, param), std::runtime_error);
        assign("deepks_bandgap", "0");
        assign("deepks_equiv", "1");
        EXPECT_THROW(item.check_value(item, param), std::runtime_error);
        assign("deepks_equiv", "0");
        assign("deepks_scf", "1");
        EXPECT_NO_THROW(item.check_value(item, param));
        assign("deepks_scf", "0");
        for (const std::string &labels : {"0", "2"})
        {
            assign("deepks_out_labels", labels);
            EXPECT_THROW(item.check_value(item, param), std::runtime_error);
        }
        assign("deepks_out_labels", "1");
        assign("deepks_pair_base", "none");
        assign("deepks_pair_target", "none");
        item.reset_value(item, param);
        EXPECT_THROW(item.check_value(item, param), std::runtime_error);
        assign("deepks_scf", "1");
        EXPECT_THROW(item.check_value(item, param), std::runtime_error);
        assign("deepks_scf", "0");

        assign("deepks_pair_target", "LDA");
        item.reset_value(item, param);
        EXPECT_EQ(param.inp.deepks_pair_base, "pbe");
        EXPECT_EQ(param.inp.deepks_pair_target, "lda");
        EXPECT_NO_THROW(item.check_value(item, param));
        assign("deepks_pair_base", "LDA");
        assign("deepks_pair_target", "NONE");
        item.reset_value(item, param);
        EXPECT_EQ(param.inp.deepks_pair_base, "lda");
        EXPECT_EQ(param.inp.deepks_pair_target, "pbe");
        EXPECT_NO_THROW(item.check_value(item, param));

        assign("deepks_pair_base", "none");
        item.reset_value(item, param);
        EXPECT_THROW(item.check_value(item, param), std::runtime_error);
        assign("deepks_pair_base", "PbE");
        EXPECT_THROW(item.check_value(item, param), std::runtime_error);
        assign("deepks_pair_base", "lda");
        assign("dft_functional", "default");
        EXPECT_THROW(item.check_value(item, param), std::runtime_error);
        assign("dft_functional", "pbe");
        assign("deepks_pair_base", "default");
        EXPECT_THROW(item.check_value(item, param), std::runtime_error);
        assign("deepks_pair_base", "lda");
        for (const std::string &hybrid : {"HSE", "pbe0", "HYB_GGA_XC_B3LYP"})
        {
            assign("deepks_pair_target", hybrid);
            assign("dft_functional", hybrid);
#ifdef __EXX
            if (hybrid == "HYB_GGA_XC_B3LYP")
            {
                EXPECT_THROW(item.check_value(item, param), std::runtime_error);
            }
            else
            {
                EXPECT_NO_THROW(item.check_value(item, param));
            }
#else
            EXPECT_THROW(item.check_value(item, param), std::runtime_error);
#endif
        }
#ifdef __EXX
        assign("dft_functional", "pbe");
        assign("deepks_pair_base", "pbe");
        assign("deepks_pair_target", "hse");
        EXPECT_NO_THROW(item.check_value(item, param));
        assign("kpar", "2");
        EXPECT_THROW(item.check_value(item, param), std::runtime_error);
        assign("kpar", "1");
#endif
        assign("deepks_pair", "0");
        assign("deepks_out_labels", "0");
        EXPECT_NO_THROW(item.check_value(item, param));
        return;
    }
    FAIL() << "Unregistered deepks_pair";
}

TEST_F(InputTest, ValidateGradientLabelSelection)
{
    ModuleIO::ReadInput reader(0);
    Parameter param;
    EXPECT_FALSE(param.inp.deepks_grad);
    const std::function<const ModuleIO::Input_Item &(const std::string &)> find_item =
        [&](const std::string &key) -> const ModuleIO::Input_Item &
    {
        for (const std::pair<std::string, ModuleIO::Input_Item> &entry : reader.get_input_lists())
        {
            if (entry.first == key)
            {
                return entry.second;
            }
        }
        throw std::runtime_error("Unregistered parameter: " + key);
    };
    const std::function<void(const std::string &, const std::string &)> assign =
        [&](const std::string &key, const std::string &value)
    {
        ModuleIO::Input_Item supplied(key);
        supplied.str_values = {value};
        const ModuleIO::Input_Item &item = find_item(key);
        item.read_value(supplied, param);
    };
    const ModuleIO::Input_Item &grad = find_item("deepks_grad");
    const ModuleIO::Input_Item &v_delta = find_item("deepks_v_delta");
    assign("deepks_grad", "1");
    assign("deepks_out_labels", "1");
    EXPECT_NO_THROW(grad.check_value(grad, param));
    for (const std::string &value : {"-2", "-1", "0"})
    {
        assign("deepks_v_delta", value);
        EXPECT_NO_THROW(v_delta.check_value(v_delta, param));
    }
    for (const std::string &value : {"1", "2"})
    {
        assign("deepks_v_delta", value);
        EXPECT_THROW(v_delta.check_value(v_delta, param), std::runtime_error);
    }
    assign("gamma_only", "1");
    testing::internal::CaptureStdout();
    EXPECT_THROW(grad.check_value(grad, param), std::runtime_error);
    EXPECT_THAT(testing::internal::GetCapturedStdout(), testing::HasSubstr("deepks_grad requires gamma_only=0"));

    assign("deepks_pair", "1");
    EXPECT_THROW(grad.check_value(grad, param), std::runtime_error);
    assign("gamma_only", "0");
    EXPECT_NO_THROW(grad.check_value(grad, param));
    for (const std::string &value : {"-2", "-1", "0", "1", "2"})
    {
        assign("deepks_v_delta", value);
        EXPECT_NO_THROW(v_delta.check_value(v_delta, param));
    }
    assign("deepks_pair", "0");
    assign("deepks_v_delta", "0");
    const struct InvalidInput
    {
        const char *key;
        const char *value;
        const char *reset_value;
    } invalid_inputs[] = {
        {"deepks_bandgap", "1", "0"}, {"deepks_equiv", "1", "0"}, {"deepks_out_labels", "2", "1"}, {"nspin", "2", "1"}};
    for (const InvalidInput &invalid : invalid_inputs)
    {
        assign(invalid.key, invalid.value);
        EXPECT_THROW(grad.check_value(grad, param), std::runtime_error) << invalid.key;
        assign(invalid.key, invalid.reset_value);
    }
    assign("deepks_grad", "0");
    assign("gamma_only", "1");
    EXPECT_NO_THROW(grad.check_value(grad, param));
    for (const std::string &pair : {"0", "1"})
    {
        assign("deepks_pair", pair);
        for (const std::string &value : {"-2", "-1"})
        {
            assign("deepks_v_delta", value);
            EXPECT_THROW(v_delta.check_value(v_delta, param), std::runtime_error);
        }
        for (const std::string &value : {"0", "1", "2"})
        {
            assign("deepks_v_delta", value);
            EXPECT_NO_THROW(v_delta.check_value(v_delta, param));
        }
    }
    assign("deepks_pair", "0");
    assign("deepks_v_delta", "-1");
    assign("deepks_out_labels", "0");
    EXPECT_NO_THROW(v_delta.check_value(v_delta, param));
    assign("deepks_grad", "1");
    EXPECT_THROW(grad.check_value(grad, param), std::runtime_error);
    assign("gamma_only", "0");
    assign("nspin", "2");
    EXPECT_NO_THROW(grad.check_value(grad, param));
    EXPECT_NO_THROW(v_delta.check_value(v_delta, param));
}

TEST_F(InputTest, ValidateDiagoProc)
{
    set_nproc(4);

    Parameter full_param;
    EXPECT_NO_THROW(read_parameters("diago_proc_full_INPUT", "diago_proc 0\n", full_param));
    EXPECT_EQ(full_param.inp.diago_proc, 4);

    Parameter subset_param;
    EXPECT_NO_THROW(read_parameters("diago_proc_subset_INPUT", "diago_proc 2\n", subset_param));
    EXPECT_EQ(subset_param.inp.diago_proc, 2);

    expect_invalid_input("diago_proc_negative_INPUT", "diago_proc -1\n", "diago_proc must not be negative");
    expect_invalid_input("diago_proc_oversized_INPUT",
                         "diago_proc 5\n",
                         "diago_proc cannot exceed the number of MPI processes");
}

TEST_F(InputTest, Check)
{
    ModuleIO::ReadInput readinput(0);
    readinput.check_ntype_flag = false;
    {
        std::ofstream emptyfile("empty_INPUT");
        emptyfile << "INPUT_PARAMETERS";
        emptyfile.close();

        Parameter param;
        readinput.read_parameters(param, "./empty_INPUT");
        readinput.write_parameters(param, "./INPUT.ref");
        EXPECT_TRUE(std::remove("./empty_INPUT") == 0);
        readinput.clear();
    }

    Parameter param;
    testing::internal::CaptureStdout();
    EXPECT_EXIT(
        {
            ModuleIO::ReadInput::check_mode = true;
            readinput.read_parameters(param, "./INPUT.ref");
        },
        ::testing::ExitedWithCode(0),
        "");
    std::string output = testing::internal::GetCapturedStdout();
    EXPECT_THAT(output, testing::HasSubstr("INPUT parameters have been successfully checked!"));
    EXPECT_TRUE(std::remove("./INPUT.ref") == 0);
}

TEST_F(InputTest, InitChgLcaoRestart)
{
    const std::string filename = testing::TempDir() + "init_chg_lcao_INPUT";
    for (const std::string mode : {"dmk", "dmr", "hr"})
    {
        const std::string input = "basis_type lcao\ninit_chg " + mode + "\n";
        for (const std::string settings :
            {"calculation scf\ndft_functional HSE\n", "calculation nscf\ndft_functional pbe\n"})
        {
            Parameter param;
            const std::string allowed = input + settings;
            ASSERT_NO_THROW(read_parameters(filename, allowed, param));
            EXPECT_EQ(param.inp.init_chg, mode);
        }
        const std::string pw = "basis_type pw\ninit_chg " + mode + "\n";
        expect_invalid_input(filename, pw, "basis_type");
        const std::string omitted_basis = "init_chg " + mode + "\n";
        expect_invalid_input(filename, omitted_basis, "basis_type");
    }

    const std::string hybrid = "basis_type lcao\ncalculation nscf\ndft_functional HSE\n";
    const std::string dmr = hybrid + "init_chg dmr\n";
    Parameter restart;
    ASSERT_NO_THROW(read_parameters(filename, dmr, restart));
    EXPECT_EQ(restart.inp.init_chg, "dmr");
    const std::string dmk = hybrid + "init_chg dmk\n";
    expect_invalid_input(filename, dmk, "EXX NSCF cannot use init_chg=dmk");

    expect_invalid_input(filename, "basis_type lcao\ninit_chg dm\n", "init_chg");
    expect_invalid_input(filename, "basis_type lcao\ncalculation nscf\ninit_chg dm_no_renormalize\n", "init_chg");
    expect_invalid_input(filename, "basis_type lcao\ninit_dm_type dmk\n", "init_dm_type");
}

TEST_F(InputTest, OutAppFlagParsing)
{
    // numeric modes 0/1/2 are parsed as integers
    {
        Parameter param;
        read_parameters("app_flag_numeric_INPUT", "basis_type lcao\nout_app_flag 2\n", param);
        EXPECT_EQ(param.inp.out_app_flag, 2);
    }
    {
        Parameter param;
        read_parameters("app_flag_zero_INPUT", "basis_type lcao\nout_app_flag 0\n", param);
        EXPECT_EQ(param.inp.out_app_flag, 0);
    }
    // the legacy Boolean spellings remain valid: true-like maps to mode 1,
    // false-like maps to mode 0
    const std::vector<std::pair<std::string, int>> spellings
        = {{"true", 1},
           {"TRUE", 1},
           {"Yes", 1},
           {"ON", 1},
           {".true.", 1},
           {"t", 1},
           {"false", 0},
           {"False", 0},
           {"NO", 0},
           {"off", 0},
           {".false.", 0},
           {"F", 0}};
    for (const std::pair<std::string, int>& spelling : spellings)
    {
        Parameter param;
        read_parameters("app_flag_bool_INPUT", "basis_type lcao\nout_app_flag " + spelling.first + "\n", param);
        EXPECT_EQ(param.inp.out_app_flag, spelling.second) << "spelling: " << spelling.first;
    }
    // values outside 0/1/2 are rejected
    expect_invalid_input("app_flag_oob_INPUT",
                         "basis_type lcao\nout_app_flag 3\n",
                         "out_app_flag should be 0, 1, or 2");
}

TEST_F(InputTest, ExplicitNoccSurvivesUnresolvedElectronNumber)
{
    Parameter parameters;
    read_parameters("nocc_window_INPUT", "basis_type lcao\nesolver_type ks-lr\nnocc 4\n", parameters);
    EXPECT_EQ(parameters.inp.nelec, 0.0);
    EXPECT_EQ(parameters.inp.nbands, 0);
    EXPECT_EQ(parameters.inp.nocc, 4);
}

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

#if defined(__ELPA) && defined(_OPENMP)
TEST_F(InputTest, CpuElpa2OpenmpVersionAdvisory)
{
    const int original_threads = omp_get_max_threads();
    const std::string filename = testing::TempDir() + "elpa_openmp_advisory_INPUT";
    const std::string configurations[] = {
        "basis_type lcao\nks_solver genelpa\ndevice cpu\nntype 1\n",
        "basis_type lcao\nks_solver elpa\ndevice cpu\nntype 1\n",
        "basis_type lcao\nks_solver lapack\ndevice cpu\nntype 1\n",
        "basis_type pw\nks_solver dav_subspace\ndiag_subspace 1\ndevice cpu\nntype 1\n",
        "basis_type pw\nks_solver dav_subspace\ndiag_subspace 0\ndevice cpu\nntype 1\n"};
    for (int threads = 1; threads <= 2; ++threads)
    {
        omp_set_num_threads(threads);
        for (int backend = 0; backend < 5; ++backend)
        {
            Parameter param;
            const std::string& parameters = configurations[backend];
            testing::internal::CaptureStdout();
            EXPECT_NO_THROW(read_parameters(filename, parameters, param));
            const std::string output = testing::internal::GetCapturedStdout();
            const bool should_warn = threads > 1 && (backend == 0 || backend == 3);
            const bool warned = output.find("CPU ELPA2 OpenMP advisory") != std::string::npos;
            EXPECT_EQ(warned, should_warn) << output;
            if (should_warn)
            {
                EXPECT_THAT(output, testing::HasSubstr("avoid ELPA 2026.02.001"));
                EXPECT_THAT(output, testing::HasSubstr("fixed in 2026.02.002"));
            }
        }
    }
    omp_set_num_threads(original_threads);
}
#endif
