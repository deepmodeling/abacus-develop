#include "source_io/module_parameter/read_input.h"
#include "source_io/input_help.h"

#include <gtest/gtest.h>
#include <cstdio>
#include <fstream>
#include <sstream>

namespace
{

class InputDomainReaderTest : public testing::Test
{
  protected:
    std::string filename;

    void SetUp() override
    {
        filename = testing::TempDir() + "abacus_input_domain_INPUT";
    }

    void TearDown() override
    {
        std::remove(filename.c_str());
        const std::string written = filename + ".written";
        std::remove(written.c_str());
    }

    void write_input(const std::string& values, const std::string& basis)
    {
        std::ofstream out(filename);
        out << "INPUT_PARAMETERS\nbasis_type " << basis << "\nntype 1\necutwfc 20\n" << values;
        ASSERT_TRUE(out.good());
    }

    void write_input(const std::string& values)
    {
        write_input(values, "pw");
    }

    std::string reject_input(const std::string& values, const std::string& basis)
    {
        write_input(values, basis);
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        Parameter input;
        testing::internal::CaptureStdout();
        EXPECT_EXIT(reader.read_parameters(input, filename), testing::ExitedWithCode(1), "");
        return testing::internal::GetCapturedStdout();
    }

    std::string reject_input(const std::string& values)
    {
        return reject_input(values, "pw");
    }
};

TEST_F(InputDomainReaderTest, TDAmplitudeListsUseComponentOrder)
{
    const std::string fields = "td_ttype 3 0 3\ntd_vext_dire 1 2 3\ntd_heavi_t0 2 4\n";
    for (const std::string amplitudes: {"td_efield_amp 2 -0.5 7\n", ""})
    {
        write_input(amplitudes + fields);
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        Parameter param;
        reader.read_parameters(param, filename);
        const std::vector<double> expected = amplitudes.empty() ? std::vector<double>{0.25, 0.25, 0.25}
                                                                : std::vector<double>{2, -0.5, 7};
        EXPECT_EQ(param.inp.td_efield_amp, expected);
        EXPECT_TRUE(param.inp.td_dipole_moment.empty());
    }
}

TEST_F(InputDomainReaderTest, SelectsDipoleMomentForPeriodicSources)
{
    write_input("esolver_type tddft\ncalculation md\nmd_nstep 1\nsymmetry -1\n"
                "td_stype 3\ntd_dipole_position 1 2 3\ntd_dipole_width 0.5\n"
                "td_efield_amp 9\ntd_dipole_moment -0.5\n");
    ModuleIO::ReadInput reader(0);
    reader.check_ntype_flag = false;
    Parameter param;
    reader.read_parameters(param, filename);
    EXPECT_TRUE(param.inp.td_efield_amp.empty());
    EXPECT_EQ(param.inp.td_dipole_moment, std::vector<double>{-0.5});
}

TEST_F(InputDomainReaderTest, KeepsExplicitValuesAndContextualDefaults)
{
    for (const int spin : {1, 2, 4})
    {
        for (const int grad : {0, 1, 2})
        {
            const std::string values = "gga_grad " + std::to_string(grad) + "\nnspin " + std::to_string(spin) + "\n";
            write_input(values);
            ModuleIO::ReadInput reader(0);
            reader.check_ntype_flag = false;
            Parameter input;
            reader.read_parameters(input, filename);
            EXPECT_EQ(input.inp.nspin, spin);
            EXPECT_EQ(input.inp.gga_grad, grad);
            const double expected_beta = spin == 1 ? 0.8 : 0.4;
            EXPECT_DOUBLE_EQ(input.inp.mixing_beta, expected_beta);
        }
    }

    write_input("");
    ModuleIO::ReadInput reader(0);
    reader.check_ntype_flag = false;
    Parameter input;
    reader.read_parameters(input, filename);
    EXPECT_EQ(input.inp.nspin, 1);
    EXPECT_EQ(input.inp.gga_grad, 0);
}

TEST_F(InputDomainReaderTest, RejectsMalformedAndOutOfDomainExplicitValues)
{
    for (const std::string value : {"3", "0", "-1", "2abc", "2.0", "2 4", "999999999999999999999"})
    {
        const std::string values = "nspin " + value + "\n";
        const std::string output = reject_input(values);
        EXPECT_NE(output.find("supplied '" + value + "'"), std::string::npos);
        EXPECT_NE(output.find("Expected one Integer from {1, 2, 4}"), std::string::npos);
        EXPECT_NE(output.find("input-main.html#nspin"), std::string::npos);
        EXPECT_NE(output.find(filename), std::string::npos);
    }
    const std::string output = reject_input("gga_grad 3\n");
    EXPECT_NE(output.find("Expected one Integer from {0, 1, 2}"), std::string::npos);
    EXPECT_NE(output.find("input-main.html#gga-grad"), std::string::npos);

    const std::string exx_output = reject_input("device_exx ddla\n", "lcao");
    EXPECT_NE(exx_output.find("Invalid INPUT parameter 'device_exx': supplied 'ddla'."), std::string::npos);
    EXPECT_NE(exx_output.find("Expected one String from {cpu, gpu}."), std::string::npos);
}

TEST_F(InputDomainReaderTest, CalculationRequirementsSupplyForcesAndRejectExplicitConflicts)
{
    for (const std::pair<std::string, bool>& mode : std::vector<std::pair<std::string, bool>>{
             {"md", true}, {"relax", true}, {"cell-relax", true},
             {"get_wf", false}, {"get_pchg", false}, {"get_s", false}})
    {
        SCOPED_TRACE(mode.first);
        const std::string context = "calculation " + mode.first + "\nmd_tfirst 300\n";
        const std::string basis = mode.second ? "pw" : "lcao";
        const std::string required = mode.second ? "true" : "false";
        const std::string conflict = mode.second ? "false" : "true";
        for (const bool explicit_value : {false, true})
        {
            const std::string force = explicit_value ? "cal_force " + required + "\n" : "";
            const std::string fields = force + context;
            write_input(fields, basis);
            ModuleIO::ReadInput reader(0);
            reader.check_ntype_flag = false;
            Parameter input;
            reader.read_parameters(input, filename);
            EXPECT_EQ(input.inp.cal_force, mode.second);
            EXPECT_EQ(reader.is_explicit("cal_force"), explicit_value);
        }
        const std::string fields = context + "cal_force " + conflict + "\n";
        const std::string error = reject_input(fields, basis);
        EXPECT_NE(error.find("calculation=" + mode.first), std::string::npos);
        EXPECT_NE(error.find("cal_force=" + conflict), std::string::npos);
        EXPECT_NE(error.find("Requires cal_force==" + required), std::string::npos);
        EXPECT_NE(error.find("https://abacus.deepmodeling.com/en/latest/advanced/input_files/input-main.html#calculation"),
                  std::string::npos);
    }
}

TEST_F(InputDomainReaderTest, BseRequirementsAcceptDefaultsAndRejectExplicitConflicts)
{
    for (const std::string& fields : {"bse_mem_save true\n",
                                     "bse_continue 0\nbse_ri_hartree true\nbse_mem_save true\n"})
    {
        write_input(fields);
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        Parameter input;
        reader.read_parameters(input, filename);
        EXPECT_EQ(input.inp.bse_continue, 0);
        EXPECT_TRUE(input.inp.bse_ri_hartree);
    }
    for (const std::string& conflict : {"bse_continue 2\n", "bse_ri_hartree false\n"})
    {
        const std::string fields = conflict + "bse_mem_save true\n";
        const std::string error = reject_input(fields);
        EXPECT_NE(error.find("bse_mem_save=true"), std::string::npos);
        EXPECT_NE(error.find("Requires bse_continue==0 and bse_ri_hartree==true"), std::string::npos);
        EXPECT_NE(error.find("input-main.html#bse-mem-save"), std::string::npos);
    }
}

TEST_F(InputDomainReaderTest, InactiveRequirementsPreserveValuesAndExplicitPresence)
{
    for (const std::string& force : {"0", "1"})
    {
        const std::string fields = "socket_driver true\ncal_force " + force
                                  + "\nbse_mem_save false\nbse_continue 2\nbse_ri_hartree false\n";
        write_input(fields);
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        Parameter input;
        reader.read_parameters(input, filename);
        EXPECT_EQ(input.inp.cal_force, force == "1");
        EXPECT_EQ(input.inp.bse_continue, 2);
        EXPECT_FALSE(input.inp.bse_ri_hartree);
        EXPECT_TRUE(reader.is_explicit("cal_force"));
        EXPECT_TRUE(reader.is_explicit("bse_mem_save"));
        reader.clear();
        EXPECT_FALSE(reader.is_explicit("cal_force"));
        write_input("calculation md\nmd_tfirst 300\n");
        Parameter next;
        reader.read_parameters(next, filename);
        EXPECT_TRUE(next.inp.cal_force);
        EXPECT_FALSE(reader.is_explicit("cal_force"));
    }
    const std::string error = reject_input("calculation md\ncal_force\n");
    EXPECT_NE(error.find("Invalid INPUT parameter 'cal_force': supplied ''. Expected one Boolean"), std::string::npos);
}

TEST_F(InputDomainReaderTest, NscfRequirementPrecedesOutputFrequencyDefault)
{
    for (const bool explicit_frequency : {false, true})
    {
        const std::string fields = explicit_frequency ? "out_freq_elec 7\ncalculation nscf\n"
                                                     : "calculation nscf\n";
        write_input(fields);
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        Parameter input;
        reader.read_parameters(input, filename);
        EXPECT_EQ(input.inp.scf_nmax, 1);
        const int expected_frequency = explicit_frequency ? 7 : 1;
        EXPECT_EQ(input.inp.out_freq_elec, expected_frequency);
        EXPECT_FALSE(reader.is_explicit("scf_nmax"));
        EXPECT_EQ(reader.is_explicit("out_freq_elec"), explicit_frequency);
    }
}

TEST_F(InputDomainReaderTest, RequirementsUseNormalizedBasisAndAutomaticChargeExtrapolation)
{
    write_input("calculation nscf\ntowannier90 true\nbx 2\nby 3\nbz 4\n", "lcao_in_pw");
    ModuleIO::ReadInput reader(0);
    reader.check_ntype_flag = false;
    Parameter input;
    reader.read_parameters(input, filename);
    EXPECT_EQ(input.inp.basis_type, "lcao");
    EXPECT_EQ(input.inp.bx, 2);
    EXPECT_EQ(input.inp.by, 3);
    EXPECT_EQ(input.inp.bz, 4);

    write_input("calculation get_wf\nchg_extrap default\n", "lcao");
    ModuleIO::ReadInput next_reader(0);
    next_reader.check_ntype_flag = false;
    Parameter next;
    next_reader.read_parameters(next, filename);
    EXPECT_EQ(next.inp.chg_extrap, "atomic");
    EXPECT_TRUE(next_reader.is_explicit("chg_extrap"));
}

TEST_F(InputDomainReaderTest, SymmetryRequirementUsesResolvedValue)
{
    for (const bool md : {false, true})
    {
        const std::string fields = md ? "calculation md\nmd_tfirst 300\nsymmetry 1\n" : "";
        write_input(fields);
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        Parameter input;
        reader.read_parameters(input, filename);
        const std::string expected_symmetry = md ? "0" : "1";
        EXPECT_EQ(input.inp.symmetry, expected_symmetry);
        EXPECT_EQ(input.inp.exx_symmetry_realspace, !md);
    }
    const std::string error = reject_input("symmetry default\n");
    EXPECT_NE(error.find("Expected one String from {-1, 0, 1}"), std::string::npos);
}

TEST_F(InputDomainReaderTest, ExxRequirementFollowsAutomaticCorrectionSelection)
{
    for (const std::string& correction : {"", "exx_singularity_correction default\n",
                                          "exx_singularity_correction limits\n"})
    {
        const std::string fields = "dft_functional hse\n" + correction;
        write_input(fields);
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        Parameter input;
        reader.read_parameters(input, filename);
        EXPECT_EQ(input.inp.exx_singularity_correction, "limits");
        EXPECT_FALSE(input.inp.exx_gamma_extra);
        EXPECT_FALSE(reader.is_explicit("exx_gamma_extra"));
        const std::string conflict = fields + "exx_gamma_extra true\n";
        const std::string error = reject_input(conflict);
        EXPECT_NE(error.find("exx_singularity_correction=limits"), std::string::npos);
        EXPECT_NE(error.find("Requires exx_gamma_extra==false"), std::string::npos);
    }
}

TEST_F(InputDomainReaderTest, InactiveFixedRequirementsPreserveExplicitValues)
{
    write_input("md_pmode aniso\nmd_pcouple xy\ncal_stress false\ninit_vel false\n"
                "of_wt_rho0 0\nof_hold_rho0 false\nof_kinetic wt\nof_read_kernel true\n"
                "of_full_pw true\nof_full_pw_dim 1\nrdmft_power_alpha 0.75\n");
    ModuleIO::ReadInput reader(0);
    reader.check_ntype_flag = false;
    Parameter input;
    reader.read_parameters(input, filename);
    EXPECT_EQ(input.mdp.md_pcouple, "xy");
    EXPECT_FALSE(input.inp.cal_stress);
    EXPECT_FALSE(input.inp.init_vel);
    EXPECT_FALSE(input.inp.of_hold_rho0);
    EXPECT_TRUE(input.inp.of_read_kernel);
    EXPECT_EQ(input.inp.of_full_pw_dim, 1);
    EXPECT_DOUBLE_EQ(input.inp.rdmft_power_alpha, 0.75);
}

TEST_F(InputDomainReaderTest, ReportsIndependentErrorsTogether)
{
    const std::string output = reject_input("nspin 3\ngga_grad -1\n");
    EXPECT_NE(output.find("Invalid INPUT parameter 'nspin'"), std::string::npos);
    EXPECT_NE(output.find("Invalid INPUT parameter 'gga_grad'"), std::string::npos);
}

TEST_F(InputDomainReaderTest, RequiresPositiveIonicBfgsRadius)
{
    const std::string relax = "calculation relax\nrelax_method bfgs\n";
    for (const std::string key : {"relax_bfgs_init", "relax_bfgs_rmax"})
    {
        const std::string output = reject_input(relax + key + " 0\n");
        EXPECT_NE(output.find("Requires " + key + ">0"), std::string::npos);
    }
}

TEST_F(InputDomainReaderTest, RejectsAngularMomentumOutputWithSpinorBasis)
{
    const std::string output = reject_input("nspin 4\nout_mat_l 1\n", "lcao");
    EXPECT_NE(output.find("Invalid INPUT parameter 'out_mat_l'"), std::string::npos);
    EXPECT_NE(output.find("nspin = 4"), std::string::npos);
}

TEST_F(InputDomainReaderTest, RejectsMissingValuesIncludingLastLineWithoutNewline)
{
    for (const std::string values : {"nspin\n", "nspin", "gga_grad # missing value\n"})
    {
        const std::string output = reject_input(values);
        EXPECT_NE(output.find("supplied ''"), std::string::npos);
    }
    const std::string output = reject_input("nspin\nnspin 2\n");
    EXPECT_NE(output.find("has been read twice"), std::string::npos);
}

TEST_F(InputDomainReaderTest, PreservesLegacyEmptyValues)
{
    write_input("pseudo_dir\norbital_dir\ndfpt_qfile\nout_pchg\n");
    ModuleIO::ReadInput reader(0);
    reader.check_ntype_flag = false;
    Parameter input;
    reader.read_parameters(input, filename);
    EXPECT_TRUE(input.inp.pseudo_dir.empty());
    EXPECT_TRUE(input.inp.orbital_dir.empty());
    EXPECT_TRUE(input.inp.dfpt_qfile.empty());
    EXPECT_TRUE(input.inp.out_pchg.empty());
}

TEST_F(InputDomainReaderTest, RejectsMalformedRpaCutoffTokens)
{
    for (const std::string cut_name : {"rpa_cut_coulomb", "rpa_cut_radius", "rpa_cut_width"})
    {
        for (const std::string cut_tokens : {"\nscf_nmax 20\n", "", " invalid\n", " 1 2\n"})
        {
            const std::string cut_input = cut_name + cut_tokens;
            const std::string cut_output = reject_input(cut_input);
            const std::string cut_error = "Invalid INPUT parameter '" + cut_name + "'";
            EXPECT_NE(cut_output.find(cut_error), std::string::npos) << cut_input;
        }
    }
    for (const std::string cut_input : {"rpa_cut_coulomb log_erfc extra\n",
                                       "rpa_cut_radius inscribed extra\n",
                                       "rpa_cut_width 1\n", "rpa_cut_width 1.2501\n",
                                       "rpa_cut_width nan\n", "rpa_cut_width inf\n"})
    {
        const std::string cut_output = reject_input(cut_input);
        EXPECT_NE(cut_output.find("Invalid INPUT parameter 'rpa_cut_"), std::string::npos) << cut_input;
    }
}

TEST_F(InputDomainReaderTest, AcceptsRpaCutoffChoicesAndWidthUpperBound)
{
    for (const std::string cut_mode : {"hard", "log_erfc"})
    {
        for (const std::string cut_radius : {"legacy", "inscribed"})
        {
            const std::string cut_input = "rpa_cut_coulomb " + cut_mode + "\nrpa_cut_radius "
                + cut_radius + "\nrpa_cut_width 1.25\n";
            write_input(cut_input);
            ModuleIO::ReadInput cut_reader(0);
            cut_reader.check_ntype_flag = false;
            Parameter cut_parameters;
            cut_reader.read_parameters(cut_parameters, filename);
            EXPECT_EQ(cut_parameters.inp.rpa_cut_coulomb, cut_mode);
            EXPECT_EQ(cut_parameters.inp.rpa_cut_radius, cut_radius);
            EXPECT_DOUBLE_EQ(cut_parameters.inp.rpa_cut_width, 1.25);
        }
    }
}

TEST_F(InputDomainReaderTest, RejectsMissingOrdinaryStringValues)
{
    for (const std::string label : {"stru_file", "kpoint_file", "suffix", "dft_functional"})
    {
        for (const std::string ending : {"", "\n", " # missing value\n", " ! missing value\n"})
        {
            const std::string values = label + ending;
            const std::string output = reject_input(values);
            const std::string diagnostic = "Invalid INPUT parameter '" + label + "': supplied ''";
            const std::string manual = ModuleIO::input_manual_link(label);
            EXPECT_NE(output.find(diagnostic), std::string::npos);
            EXPECT_NE(output.find("Expected one String."), std::string::npos);
            EXPECT_NE(output.find(manual), std::string::npos);
            EXPECT_NE(output.find(filename), std::string::npos);
        }
    }
}

TEST_F(InputDomainReaderTest, RejectsExtraOrdinaryStringValues)
{
    const std::string output = reject_input("stru_file STRU extra\n");
    EXPECT_NE(output.find("supplied 'STRU extra'"), std::string::npos);
    EXPECT_NE(output.find("Expected one String."), std::string::npos);
    EXPECT_NE(output.find("input-main.html#stru-file"), std::string::npos);
}

TEST_F(InputDomainReaderTest, KeepsExplicitStringPathsAndOmittedDefaults)
{
    write_input("stru_file /tmp/structure\nkpoint_file //server/KPT # custom path\n");
    ModuleIO::ReadInput reader(0);
    reader.check_ntype_flag = false;
    Parameter input;
    reader.read_parameters(input, filename);
    EXPECT_EQ(input.inp.stru_file, "/tmp/structure");
    EXPECT_EQ(input.inp.kpoint_file, "//server/KPT");
    EXPECT_EQ(input.inp.suffix, "ABACUS");

    write_input("");
    ModuleIO::ReadInput defaults_reader(0);
    defaults_reader.check_ntype_flag = false;
    Parameter defaults;
    defaults_reader.read_parameters(defaults, filename);
    EXPECT_EQ(defaults.inp.stru_file, "STRU");
    EXPECT_EQ(defaults.inp.kpoint_file, "KPT");
}

TEST_F(InputDomainReaderTest, KeepsTrailingCommentsAndAbsolutePaths)
{
    write_input("scf_thr 1e-7 // about iteration\n"
                "nspin 2 // magnetic calculation\n"
                "pseudo_dir /tmp//pseudo\norbital_dir //server/orbitals\n");
    ModuleIO::ReadInput reader(0);
    reader.check_ntype_flag = false;
    Parameter input;
    reader.read_parameters(input, filename);
    EXPECT_DOUBLE_EQ(input.inp.scf_thr, 1e-7);
    EXPECT_EQ(input.inp.nspin, 2);
    EXPECT_EQ(input.inp.pseudo_dir, "/tmp//pseudo/");
    EXPECT_EQ(input.inp.orbital_dir, "//server/orbitals/");
}

TEST_F(InputDomainReaderTest, ReadsWriterOutputWithEmptyOptionalValues)
{
    write_input("nspin 2\ngga_grad 0\n");
    ModuleIO::ReadInput reader(0);
    reader.check_ntype_flag = false;
    Parameter input;
    reader.read_parameters(input, filename);
    const std::string written = filename + ".written";
    reader.write_parameters(input, written);

    ModuleIO::ReadInput roundtrip_reader(0);
    roundtrip_reader.check_ntype_flag = false;
    Parameter roundtrip;
    roundtrip_reader.read_parameters(roundtrip, written);
    EXPECT_EQ(roundtrip.inp.nspin, 2);
    EXPECT_EQ(roundtrip.inp.gga_grad, 0);
    EXPECT_EQ(roundtrip.inp.pseudo_dir, input.inp.pseudo_dir);
    EXPECT_EQ(roundtrip.inp.dfpt_qfile, input.inp.dfpt_qfile);
    EXPECT_EQ(roundtrip.inp.out_pchg, input.inp.out_pchg);
}

TEST_F(InputDomainReaderTest, RoundTripsDftuModesWithoutActivatingUnusedAlpha)
{
    const std::vector<std::string> modes = {
        "dft_plus_u 0\n",
        "dft_plus_u 1\n",
        "dft_plus_u 1\ndftu_dc fll\n",
        "dft_plus_u 2\ndftu_dc fll\n",
        "dft_plus_u 1\ndftu_dc amf\n",
        "dft_plus_u 1\ndftu_dc mixed\ndftu_alpha 0\n",
        "dft_plus_u 1\ndftu_dc mixed\ndftu_alpha 0.25\n",
        "dft_plus_u 1\ndftu_dc mixed\ndftu_alpha 1\n"};
    for (const int spin : {1, 2})
    {
        for (const auto& mode : modes)
        {
            SCOPED_TRACE(mode);
            SCOPED_TRACE(spin);
            std::ofstream out(filename);
            out << "INPUT_PARAMETERS\nbasis_type lcao\nntype 1\necutwfc 100\n"
                   "ks_solver lapack\ndft_functional PBE\nsymmetry 0\n"
                   "orbital_corr 2\nhubbard_u 2\nonsite_radius 5\nnspin "
                << spin << '\n' << mode;
            ASSERT_TRUE(out.good());
            out.close();
            ModuleIO::ReadInput reader(0);
            reader.check_ntype_flag = false;
            Parameter input;
            reader.read_parameters(input, filename);
            const std::string written = filename + ".written";
            reader.write_parameters(input, written);
            std::ifstream emitted(written);
            ASSERT_TRUE(emitted.good());
            std::ostringstream contents;
            contents << emitted.rdbuf();
            const std::string text = contents.str();
            const bool has_alpha = text.find("dftu_alpha") != std::string::npos;
            EXPECT_EQ(has_alpha, input.inp.dftu_dc == "mixed");

            ModuleIO::ReadInput rereader(0);
            rereader.check_ntype_flag = false;
            Parameter restored;
            rereader.read_parameters(restored, written);
            EXPECT_EQ(restored.inp.dft_plus_u, input.inp.dft_plus_u);
            EXPECT_EQ(restored.inp.dftu_dc, input.inp.dftu_dc);
            EXPECT_EQ(restored.inp.nspin, spin);
            if (has_alpha)
            {
                EXPECT_DOUBLE_EQ(restored.inp.dftu_alpha, input.inp.dftu_alpha);
            }
        }
    }
}

TEST_F(InputDomainReaderTest, RejectsMissingOrInactiveDftuAlpha)
{
    for (const std::string mode : {"fll", "amf"})
    {
        const std::string values = "dftu_dc " + mode + "\ndftu_alpha 0.5\n";
        const std::string output = reject_input(values);
        EXPECT_NE(output.find("dftu_alpha is only used with dftu_dc mixed"), std::string::npos);
    }
    const std::string output = reject_input("dftu_dc mixed\n");
    EXPECT_NE(output.find("requires an explicit finite dftu_alpha"), std::string::npos);
}

TEST_F(InputDomainReaderTest, RoundTripsDftuAlphaAtFullDoublePrecision)
{
    const std::vector<std::string> values = {
        "0", "1e-8", "0.12345678901234566", "0.5", "0.99999999", "0.9999999999999999", "1"};
    for (const int spin : {1, 2})
    {
        for (const std::string& value : values)
        {
            SCOPED_TRACE(value);
            SCOPED_TRACE(spin);
            std::ofstream out(filename);
            out << "INPUT_PARAMETERS\nbasis_type lcao\nntype 1\necutwfc 100\n"
                   "ks_solver lapack\ndft_functional PBE\nsymmetry 0\n"
                   "orbital_corr 2\nhubbard_u 2\nonsite_radius 5\n"
                   "dft_plus_u 1\ndftu_dc mixed\ndftu_alpha "
                << value << "\nnspin " << spin << '\n';
            ASSERT_TRUE(out.good());
            out.close();
            const double expected = std::stod(value);
            const std::string written = filename + ".written";
            for (int repeat = 0; repeat < 2; ++repeat)
            {
                ModuleIO::ReadInput reader(0);
                reader.check_ntype_flag = false;
                Parameter input;
                reader.read_parameters(input, filename);
                ASSERT_EQ(input.inp.dftu_alpha, expected);
                reader.write_parameters(input, written);
                ModuleIO::ReadInput rereader(0);
                rereader.check_ntype_flag = false;
                Parameter restored;
                rereader.read_parameters(restored, written);
                EXPECT_EQ(restored.inp.dftu_alpha, expected);
                EXPECT_EQ(restored.inp.dftu_dc, "mixed");
                EXPECT_EQ(restored.inp.nspin, spin);
            }
        }
    }
}

TEST_F(InputDomainReaderTest, RejectsMissingStringChoiceAtEndOfFile)
{
    const std::string output = reject_input("calculation");
    EXPECT_NE(output.find("Invalid INPUT parameter 'calculation': supplied ''"), std::string::npos);
}

TEST_F(InputDomainReaderTest, RetainsExistingSpinDependencyCheck)
{
    const std::string output = reject_input("nspin 2\nnoncolin 1\n");
    EXPECT_NE(output.find("Requires nspin==4"), std::string::npos);
}

TEST_F(InputDomainReaderTest, RejectsPrivateSentinelsBeforeDefaultResolution)
{
    for (const std::string value : {"-1", "0", "3", "1abc"})
    {
        const std::string output = reject_input("scf_thr_type " + value + "\n");
        EXPECT_NE(output.find("supplied '" + value + "'"), std::string::npos);
        EXPECT_NE(output.find("from {1, 2}"), std::string::npos);
        EXPECT_NE(output.find("input-main.html#scf-thr-type"), std::string::npos);
    }
    for (const std::string basis : {"pw", "lcao"})
    {
        std::ofstream out(filename);
        out << "INPUT_PARAMETERS\nbasis_type " << basis << "\nntype 1\n";
        out.close();
        ModuleIO::ReadInput reader(0);
        reader.check_ntype_flag = false;
        Parameter input;
        reader.read_parameters(input, filename);
        const int expected = basis == "pw" ? 1 : 2;
        EXPECT_EQ(input.inp.scf_thr_type, expected);
    }
    write_input("scf_thr_type 2\nmixing_beta 0\nmixing_beta_mag 0.2\nmixing_gg0_mag 0.7\n");
    ModuleIO::ReadInput reader(0);
    reader.check_ntype_flag = false;
    Parameter input;
    reader.read_parameters(input, filename);
    EXPECT_EQ(input.inp.scf_thr_type, 2);
    EXPECT_EQ(input.inp.mixing_beta, 0);
    EXPECT_EQ(input.inp.mixing_beta_mag, 0.2);
    EXPECT_EQ(input.inp.mixing_gg0_mag, 0.7);
}

TEST_F(InputDomainReaderTest, ChecksTypesRangesAndDependenciesThroughOnePath)
{
    const std::vector<std::pair<std::string, std::string>> invalid = {
        {"scf_nmax 2oops", "scf-nmax"}, {"mixing_beta nan", "mixing-beta"},
        {"mixing_beta -0.5", "mixing-beta"}, {"cal_force maybe", "cal-force"},
        {"symmetry 2", "symmetry"}, {"fft_mode 4", "fft-mode"},
        {"md_thermostat unknown", "md-thermostat"}, {"lin_maxiter 0", "lin-maxiter"},
        {"out_wfc_lcao 1", "out-wfc-lcao"}, {"dip_cor_flag true", "dip-cor-flag"}};
    for (const std::pair<std::string, std::string>& example : invalid)
    {
        const std::string output = reject_input(example.first + "\n");
        EXPECT_NE(output.find("Invalid INPUT parameter"), std::string::npos) << example.first;
        EXPECT_NE(output.find("input-main.html#" + example.second), std::string::npos) << example.first;
    }
    // The legacy nupdown reset used to erase this conflicting explicit value.
    const std::string output = reject_input("nupdown 1\nnspin 1\n");
    EXPECT_NE(output.find("nupdown=1"), std::string::npos);
    EXPECT_NE(output.find("Requires nupdown==0"), std::string::npos);
}

TEST_F(InputDomainReaderTest, PreservesDisabledModesNegativePhysicsAndInactiveSwitches)
{
    write_input("scf_ene_thr -1\nnbspline -1\nmixing_angle -10\n"
                "md_pfirst -2\nmd_plast -1\nout_wfc_lcao 0\ncal_force false\n");
    ModuleIO::ReadInput reader(0);
    reader.check_ntype_flag = false;
    Parameter input;
    reader.read_parameters(input, filename);
    EXPECT_EQ(input.inp.scf_ene_thr, -1);
    EXPECT_EQ(input.inp.nbspline, -1);
    EXPECT_EQ(input.inp.mixing_angle, -10);
    EXPECT_EQ(input.mdp.md_pfirst, -2);
    EXPECT_EQ(input.mdp.md_plast, -1);
    EXPECT_EQ(input.inp.out_wfc_lcao, 0);
    EXPECT_FALSE(input.inp.cal_force);
    const std::string written = filename + ".written";
    reader.write_parameters(input, written);
    ModuleIO::ReadInput rereader(0);
    rereader.check_ntype_flag = false;
    Parameter restored;
    rereader.read_parameters(restored, written);
    EXPECT_EQ(restored.inp.nspin, 1);
    EXPECT_EQ(restored.inp.mixing_beta_mag, input.inp.mixing_beta_mag);
    EXPECT_EQ(restored.mdp.md_plast, -1);
}

TEST(InputDomainHelp, ExportsTheRuntimeRules)
{
    const ModuleIO::ParameterMetadata calculation = ModuleIO::ParameterHelp::get_metadata("calculation");
    EXPECT_NE(calculation.requirements.find("When calculation in [md, relax, cell-relax]: require cal_force==true"),
              std::string::npos);
    EXPECT_NE(calculation.requirements.find("When calculation in [get_wf, get_pchg, get_s]: require cal_force==false"),
              std::string::npos);
    EXPECT_EQ(calculation.requirements.find("md_type"), std::string::npos);
    EXPECT_EQ(calculation.requirements.find("md_tfirst"), std::string::npos);
    EXPECT_EQ(calculation.requirements.find("md_restart"), std::string::npos);
    for (const std::pair<std::string, std::string>& rule :
         std::vector<std::pair<std::string, std::string>>{
             {"esolver_type", "When esolver_type in [lj, dp] and calculation==md: require cal_stress==true"},
             {"md_type", "When md_type in [msst, npt] and calculation==md: require cal_stress==true"},
             {"md_tfirst", "When md_tfirst<0 and calculation==md: require init_vel==true"},
             {"md_restart", "When md_restart==true and calculation==md: require init_vel==true"}})
    {
        const ModuleIO::ParameterMetadata owner = ModuleIO::ParameterHelp::get_metadata(rule.first);
        EXPECT_NE(owner.requirements.find(rule.second), std::string::npos) << rule.first;
    }
    const ModuleIO::ParameterMetadata bse = ModuleIO::ParameterHelp::get_metadata("bse_mem_save");
    EXPECT_NE(bse.requirements.find("When bse_mem_save==true: require bse_continue==0 and bse_ri_hartree==true"),
              std::string::npos);
    const ModuleIO::ParameterMetadata spin = ModuleIO::ParameterHelp::get_metadata("nspin");
    EXPECT_EQ(spin.allowed_values, "1, 2, 4");
    std::ostringstream help;
    ASSERT_TRUE(ModuleIO::ParameterHelp::show_parameter_help("gga_grad", help));
    EXPECT_NE(help.str().find("Allowed values: 0, 1, 2"), std::string::npos);
    std::ostringstream yaml;
    ModuleIO::ParameterHelp::generate_yaml(yaml);
    const std::string dump = yaml.str();
    EXPECT_NE(dump.find("allowed_values: [1, 2, 4]"), std::string::npos);
    EXPECT_NE(dump.find("allowed_values: [0, 1, 2]"), std::string::npos);
    EXPECT_NE(dump.find("allowed_values: [\"-1\", \"0\", \"1\"]"), std::string::npos);
    EXPECT_NE(dump.find("value_rule:"), std::string::npos);
    EXPECT_NE(dump.find("requirements:"), std::string::npos);
    const ModuleIO::ParameterMetadata criterion = ModuleIO::ParameterHelp::get_metadata("scf_thr_type");
    EXPECT_EQ(criterion.allowed_values, "1, 2");
    EXPECT_NE(spin.requirements.find("nspin==4"), std::string::npos);
}

} // namespace
