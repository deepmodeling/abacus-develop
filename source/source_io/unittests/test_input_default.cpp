#include "source_io/module_parameter/read_input.h"
#include "source_io/input_help.h"

#include <gtest/gtest.h>
#include <cstdio>
#include <fstream>
#include <sstream>

namespace ModuleIO
{
class ReadInputStageTest : public testing::Test
{
  protected:
    std::string filename;

    void SetUp() override { filename = testing::TempDir() + "abacus_staged_INPUT"; }
    void TearDown() override { std::remove(filename.c_str()); }

    void write(const std::string& fields)
    {
        std::ofstream file(filename);
        file << "INPUT_PARAMETERS\nbasis_type pw\nntype 1\necutwfc 20\n" << fields;
        ASSERT_TRUE(file.good());
    }

    void read(ReadInput& reader, Parameter& param)
    {
        reader.check_ntype_flag = false;
        reader.read_parameters(param, filename);
    }

    std::string read_with_context(ReadInput& reader, const InputContext& context, Parameter& param)
    { reader.context_ = context; return reader.read_txt_input(param, filename); }

    std::string reject(ReadInput& reader)
    {
        Parameter param;
        reader.check_ntype_flag = false;
        testing::internal::CaptureStdout();
        EXPECT_EXIT(reader.read_parameters(param, filename), testing::ExitedWithCode(1), "");
        return testing::internal::GetCapturedStdout();
    }

    Input_Item& item(ReadInput& reader, const std::string& name)
    {
        for (std::pair<std::string, Input_Item>& entry : reader.input_lists)
        {
            if (entry.first == name) { return entry.second; }
        }
        throw std::invalid_argument("Missing fixture parameter: " + name);
    }

    void initialize_metadata(ReadInput& reader) { reader.initialize_default_metadata(); }
    void reverse_staged_registration(ReadInput& reader)
    {
        // Only staged slots may move. Legacy resets retain their order.
        std::vector<Input_Item> staged;
        for (const std::pair<std::string, Input_Item>& entry : reader.input_lists)
        {
            if (entry.second.default_rule.stage != InputStage::Legacy) { staged.push_back(entry.second); }
        }
        std::vector<std::pair<std::string, Input_Item>> reordered;
        for (const std::pair<std::string, Input_Item>& entry : reader.input_lists)
        {
            if (entry.second.default_rule.stage == InputStage::Legacy) { reordered.push_back(entry); }
            else
            {
                reordered.push_back(std::make_pair(staged.back().label, staged.back()));
                staged.pop_back();
            }
        }
        reader.input_lists.swap(reordered);
    }

    void install_legacy_writer(ReadInput& reader)
    {
        const InputDomain target = item(reader, "md_plast").domain;
        item(reader, "ecutwfc").reset_value = [target](const Input_Item&, Parameter& param) {
            const InputValue replacement(42.0);
            target.assign(param, replacement);
        };
    }
};

TEST_F(ReadInputStageTest, LineOrderAndMigratedRegistrationOrderDoNotSelectDefaults)
{
    const std::vector<std::string> inputs = {
        "calculation md\nmd_type npt\nmd_tfirst 300\nmd_pfirst -2.5\n",
        "md_pfirst -2.5\nmd_tfirst 300\nmd_type npt\ncalculation md\n"};
    for (const std::string& fields : inputs)
    {
        for (const bool reverse : {false, true})
        {
            ReadInput reader(0);
            if (reverse) { reverse_staged_registration(reader); }
            Parameter param;
            write(fields);
            read(reader, param);
            EXPECT_TRUE(param.inp.cal_force);
            EXPECT_TRUE(param.inp.cal_stress);
            EXPECT_EQ(param.mdp.md_pcouple, "xyz");
            EXPECT_DOUBLE_EQ(param.mdp.md_plast, -2.5);
            EXPECT_EQ(reader.resolutions().at("md_plast").origin, InputOrigin::DefaultRule);
            EXPECT_EQ(reader.resolutions().at("cal_stress").origin, InputOrigin::Requirement);
        }
    }
}

TEST_F(ReadInputStageTest, ExplicitZeroFalseNegativeAndSpellingArePreserved)
{
    write("cal_force 0\ncal_stress FALSE\nmd_pfirst -2.5\nmd_plast 0\nscf_nmax 0\n");
    ReadInput reader(0);
    Parameter param;
    read(reader, param);
    EXPECT_FALSE(param.inp.cal_force);
    EXPECT_FALSE(param.inp.cal_stress);
    EXPECT_EQ(param.inp.scf_nmax, 0);
    EXPECT_DOUBLE_EQ(param.mdp.md_pfirst, -2.5);
    EXPECT_DOUBLE_EQ(param.mdp.md_plast, 0.0);
    const InputResolution& force = reader.resolutions().at("cal_force");
    ASSERT_EQ(force.raw_request.size(), 1U);
    EXPECT_EQ(force.raw_request.front(), "0");
    EXPECT_EQ(force.requested.format(), "false");
    EXPECT_EQ(force.origin, InputOrigin::EquivalentSpelling);
    EXPECT_EQ(reader.resolutions().at("md_pfirst").origin, InputOrigin::Explicit);
}

TEST_F(ReadInputStageTest, OmittedAndEquivalentExplicitRequestsAgree)
{
    for (const std::string& fields : {std::string("md_pfirst -3\n"),
                                     std::string("md_pfirst -3\nmd_plast -3\ndevice cpu\ndiago_proc 0\n")})
    {
        write(fields);
        ReadInput reader(0);
        Parameter param;
        read(reader, param);
        EXPECT_EQ(param.inp.device, "cpu");
        EXPECT_EQ(param.inp.diago_proc, 1);
        EXPECT_DOUBLE_EQ(param.mdp.md_plast, -3.0);
        if (reader.is_explicit("diago_proc"))
        {
            const InputResolution& result = reader.resolutions().at("diago_proc");
            EXPECT_EQ(result.origin, InputOrigin::Automatic);
            EXPECT_EQ(result.requested.format(), "0");
            EXPECT_EQ(result.value.format(), "1");
        }
    }
}

TEST_F(ReadInputStageTest, RequirementsAreGatheredAtTargetBeforeItsConsumers)
{
    ReadInput reader(0);
    // The owner is unrelated to execution order, including an unmigrated owner.
    item(reader, "out_freq_elec").add_requirement("calculation==scf", "scf_nmax==7");
    reverse_staged_registration(reader);
    write("");
    Parameter param;
    read(reader, param);
    EXPECT_EQ(param.inp.scf_nmax, 7);
    EXPECT_EQ(param.inp.out_freq_elec, 7);
    EXPECT_EQ(reader.resolutions().at("scf_nmax").origin, InputOrigin::Requirement);
}

TEST_F(ReadInputStageTest, NscfRequirementReachesLegacyOutputConsumer)
{
    for (const std::string& fields : {std::string("calculation nscf\n"),
                                     std::string("scf_nmax 1\ncalculation nscf\n")})
    {
        ReadInput reader(0);
        reverse_staged_registration(reader);
        write(fields);
        Parameter param;
        read(reader, param);
        EXPECT_EQ(param.inp.scf_nmax, 1);
        EXPECT_EQ(param.inp.out_freq_elec, 1);
    }
}

TEST_F(ReadInputStageTest, ExplicitRequirementConflictIsDiagnosed)
{
    ReadInput reader(0);
    write("calculation md\ncal_force false\n");
    const std::string error = reject(reader);
    EXPECT_NE(error.find("Requires cal_force==true"), std::string::npos);
    EXPECT_NE(error.find("supplied 'false'"), std::string::npos);
}

TEST_F(ReadInputStageTest, IncompatibleRequirementsCannotPickTheLastOwner)
{
    ReadInput reader(0);
    item(reader, "md_plast").add_requirement("calculation==md", "cal_force==false");
    write("calculation md\n");
    const std::string error = reject(reader);
    EXPECT_NE(error.find("conflicting requirements"), std::string::npos);
}

TEST_F(ReadInputStageTest, MissingAndUnmigratedDependenciesAreDiagnosed)
{
    for (const std::string& dependency : {std::string("missing_parameter"), std::string("ecutwfc")})
    {
        ReadInput reader(0);
        item(reader, "md_plast").default_rule = InputDefault::from_parameter(InputStage::Numerical, dependency);
        ASSERT_NO_THROW(initialize_metadata(reader));
        item(reader, "md_plast").default_rule = InputDefault::from_parameter(InputStage::Numerical, "md_pfirst");
        write("");
        const std::string error = reject(reader);
        EXPECT_NE(error.find("Missing or unmigrated INPUT dependency: md_plast -> " + dependency), std::string::npos);
    }
}

TEST_F(ReadInputStageTest, SameStageCycleIsDiagnosedEvenWithExplicitValues)
{
    ReadInput reader(0);
    item(reader, "md_pfirst").default_rule = InputDefault::from_parameter(InputStage::Numerical, "md_plast");
    write("md_pfirst 0\nmd_plast 0\n");
    const std::string error = reject(reader);
    EXPECT_NE(error.find("Cyclic INPUT default dependency"), std::string::npos);
}

TEST_F(ReadInputStageTest, ReverseStageReferenceAndRequirementAreDiagnosed)
{
    for (const bool requirement : {false, true})
    {
        ReadInput reader(0);
        if (requirement) { item(reader, "md_plast").add_requirement("md_pfirst>0", "device==cpu"); }
        else { item(reader, "md_pmode").default_rule = InputDefault::from_parameter(InputStage::Environment, "md_type"); }
        write("");
        const std::string error = reject(reader);
        EXPECT_NE(error.find("Reverse-stage INPUT dependency"), std::string::npos);
    }
}

TEST_F(ReadInputStageTest, TypeMismatchAndMigratedResetAreDiagnosed)
{
    for (const bool reset : {false, true})
    {
        ReadInput reader(0);
        if (reset) { item(reader, "md_plast").reset_value = [](const Input_Item&, Parameter&) {}; }
        else { item(reader, "md_plast").default_rule = InputDefault::from_parameter(InputStage::Numerical, "calculation"); }
        write("");
        const std::string error = reject(reader);
        const std::string expected = reset ? "no legacy reset" : "INPUT default type mismatch";
        EXPECT_NE(error.find(expected), std::string::npos);
    }
}

TEST_F(ReadInputStageTest, LegacyWritesCannotBypassFinalizedValues)
{
    ReadInput reader(0);
    install_legacy_writer(reader);
    write("md_pfirst -2\n");
    const std::string error = reject(reader);
    EXPECT_NE(error.find("Legacy writer 'ecutwfc' changed finalized INPUT 'md_plast'"), std::string::npos);
}

TEST_F(ReadInputStageTest, ContextKeepsCompilationAndVisibilitySeparate)
{
    InputContext context;
    context.gpu_compiled = false;
    context.root_gpu_visible = false;
    EXPECT_NE(validate_input_device_capability("gpu", context).find("not compiled"), std::string::npos);
    context.gpu_compiled = true;
    EXPECT_NE(validate_input_device_capability("gpu", context).find("No available GPU"), std::string::npos);
    context.root_gpu_visible = true;
    EXPECT_TRUE(validate_input_device_capability("gpu", context).empty());
    EXPECT_TRUE(validate_input_device_basis("gpu", "pw").empty());
    EXPECT_FALSE(validate_input_device_basis("gpu", "lcao_in_pw").empty());
    EXPECT_TRUE(validate_input_device_basis("cpu", "lcao_in_pw").empty());
    EXPECT_TRUE(validate_input_device_capability("cpu", context).empty());
    ReadInput reader(0);
    write("");
    Parameter param;
    read(reader, param);
    EXPECT_EQ(param.inp.device, "cpu");
    EXPECT_EQ(reader.context().process_count, 1);
}

TEST_F(ReadInputStageTest, EnvironmentFailurePrecedesEveryLaterStage)
{
    const InputContext context = InputContext::detect(1);
    const std::string expected = validate_input_device_capability("gpu", context);
    if (expected.empty()) { GTEST_SKIP() << "Requires an unavailable GPU."; }
    const std::vector<std::string> conflicts = {
        "calculation md\n", "md_pcouple none\n", "calculation md\ncal_force false\n"};
    for (const std::string& fields : conflicts)
    {
        for (const bool reverse : {false, true})
        {
            ReadInput reader(0);
            // A valid requirement on a calculation-stage target proves that
            // even that first later stage is not evaluated before the gate.
            if (fields == conflicts.front()) { item(reader, "md_plast").add_requirement("device==gpu", "calculation==scf"); }
            if (reverse) { reverse_staged_registration(reader); }
            const std::string input = "device gpu\n" + fields;
            write(input);
            const std::string error = reject(reader);
            EXPECT_NE(error.find(expected), std::string::npos);
            EXPECT_EQ(error.find("Requires "), std::string::npos);
        }
    }
}

TEST_F(ReadInputStageTest, GpuProbeRunsLazilyOnlyWhenDeviceIsGpu)
{
    const std::vector<std::pair<std::string, bool>> cases = {{"cpu", false}, {"gpu", false}, {"gpu", true}};
    for (const std::pair<std::string, bool>& entry : cases)
    {
        int probe_calls = 0;
        InputContext context;
        context.gpu_compiled = true;
        context.gpu_probe = [&probe_calls, &entry]() { ++probe_calls; return entry.second; };
        const std::string fields = "device " + entry.first + "\n";
        write(fields);
        ReadInput reader(0);
        Parameter param;
        const std::string error = read_with_context(reader, context, param);
        const bool expect_probe = entry.first == "gpu";
        const int expected_calls = expect_probe ? 1 : 0;
        const bool expected_visible = expect_probe && entry.second;
        EXPECT_EQ(probe_calls, expected_calls);
        EXPECT_EQ(reader.context().root_gpu_probed, expect_probe);
        EXPECT_EQ(reader.context().root_gpu_visible, expected_visible);
        if (!expect_probe || entry.second) { EXPECT_TRUE(error.empty()); EXPECT_EQ(param.inp.device, entry.first); }
        else { EXPECT_NE(error.find("No available GPU"), std::string::npos); }
    }
}

TEST_F(ReadInputStageTest, CompoundRequirementsPreserveRepeatedTargetPredicates)
{
    ReadInput reader(0);
    item(reader, "md_plast").add_requirement("calculation==scf", "scf_nmax==1 and scf_nmax>0");
    write("");
    Parameter param;
    read(reader, param);
    EXPECT_EQ(param.inp.scf_nmax, 1);
    EXPECT_EQ(param.inp.out_freq_elec, 1);

    ReadInput conflicting(0);
    item(conflicting, "md_plast").add_requirement("calculation==scf", "scf_nmax==1 and scf_nmax>2");
    install_legacy_writer(conflicting);
    const std::string error = reject(conflicting);
    EXPECT_NE(error.find("Requires scf_nmax==1 and scf_nmax>2"), std::string::npos);
    EXPECT_EQ(error.find("Legacy writer"), std::string::npos);
}

TEST_F(ReadInputStageTest, NestedOrKeepsTheLegacyBasisCondition)
{
    for (const std::string& basis : {std::string("pw"), std::string("lcao")})
    {
        ReadInput reader(0);
        item(reader, "md_plast").add_requirement("calculation==scf", "cal_force==true and (cal_force==false or basis_type==pw)");
        std::ofstream file(filename);
        file << "INPUT_PARAMETERS\nntype 1\necutwfc 20\nbasis_type " << basis << "\n";
        file.close();
        if (basis == "pw")
        {
            Parameter param;
            read(reader, param);
            EXPECT_TRUE(param.inp.cal_force);
        }
        else
        {
            const std::string error = reject(reader);
            EXPECT_NE(error.find("Requires cal_force==true and (cal_force==false or basis_type==pw)"), std::string::npos);
        }
    }
}

TEST_F(ReadInputStageTest, PredicatesValidateWithoutInferringOrAssignments)
{
    ReadInput reader(0);
    item(reader, "md_plast").add_requirement("calculation==scf", "scf_nmax>0 and (scf_nmax==100 or scf_nmax==7)");
    write("");
    Parameter param;
    read(reader, param);
    EXPECT_EQ(param.inp.scf_nmax, 100);
    EXPECT_EQ(reader.resolutions().at("scf_nmax").origin, InputOrigin::DefaultRule);

    reader.clear();
    write("scf_nmax 7\n");
    Parameter explicit_param;
    read(reader, explicit_param);
    EXPECT_EQ(explicit_param.inp.scf_nmax, 7);
    EXPECT_EQ(reader.resolutions().at("scf_nmax").origin, InputOrigin::Explicit);

    reader.clear();
    write("scf_nmax 0\n");
    const std::string error = reject(reader);
    EXPECT_NE(error.find("Requires scf_nmax>0 and (scf_nmax==100 or scf_nmax==7)"), std::string::npos);
}

TEST_F(ReadInputStageTest, UnsatisfiedOrCannotChooseAnOmittedDefault)
{
    ReadInput reader(0);
    item(reader, "md_plast").add_requirement("calculation==md", "cal_force==false or cal_stress==true");
    write("calculation md\n");
    const std::string error = reject(reader);
    EXPECT_NE(error.find("Requires cal_force==false or cal_stress==true"), std::string::npos);
    EXPECT_NE(error.find("Only fixed equalities joined by and can supply omitted values"), std::string::npos);
}

TEST_F(ReadInputStageTest, ProcessBoundsAreCheckedBeforeDependentRequirements)
{
    const std::vector<std::string> names = {"diago_proc", "scf_nmax"};
    const std::vector<std::pair<std::string, std::string>> cases = {
        {"-1", " must not be negative."}, {"2", " cannot exceed the number of MPI processes."}};
    for (const std::string& name : names)
    {
        for (const std::pair<std::string, std::string>& entry : cases)
        {
            ReadInput reader(0);
            if (name == "diago_proc") { item(reader, "md_plast").add_requirement("diago_proc!=1", "scf_nmax==7"); }
            else { item(reader, name).default_rule = InputDefault::process_count(InputStage::Numerical); }
            const std::string prefix = name == "diago_proc" ? "scf_nmax 8\n" : "";
            const std::string fields = prefix + name + " " + entry.first + "\n";
            write(fields);
            const std::string error = reject(reader);
            const std::string expected = name + entry.second;
            EXPECT_NE(error.find(expected), std::string::npos);
            if (name == "diago_proc") { EXPECT_EQ(error.find("Requires scf_nmax"), std::string::npos); }
            else { EXPECT_EQ(error.find("diago_proc"), std::string::npos); }
        }
    }
}

TEST_F(ReadInputStageTest, ProcessCountAcceptsAutomaticAndInclusiveBoundaries)
{
    for (const int count : {0, 1, 4})
    {
        ReadInput reader(0);
        Parameter param;
        param.set_pal_param(0, 4, 1);
        const std::string fields = "diago_proc " + std::to_string(count) + "\n";
        write(fields);
        read(reader, param);
        const int expected = count == 0 ? 4 : count;
        const InputOrigin origin = count == 0 ? InputOrigin::Automatic : InputOrigin::Explicit;
        EXPECT_EQ(param.inp.diago_proc, expected);
        EXPECT_EQ(reader.resolutions().at("diago_proc").origin, origin);
    }
}

TEST_F(ReadInputStageTest, RequirementExplanationsSeparateOnlyBetweenRules)
{
    for (const bool multiple : {false, true})
    {
        ReadInput reader(0);
        if (multiple) { item(reader, "md_plast").add_requirement("calculation==md", "cal_force==true"); }
        write("calculation md\nmd_tfirst 300\n");
        Parameter param;
        read(reader, param);
        const std::string& explanation = reader.resolutions().at("cal_force").explanation;
        std::string expected = "cal_force==true when calculation in [md, relax, cell-relax] (declared by calculation)";
        if (multiple) { expected += "; cal_force==true when calculation==md (declared by md_plast)"; }
        EXPECT_EQ(explanation, expected);
    }
}

TEST_F(ReadInputStageTest, DeclarationsCoverExactlyTheDocumentedSlice)
{
    ReadInput reader(0);
    std::map<InputStage, int> counts;
    RecordProperty("registered_parameters", static_cast<int>(reader.get_input_lists().size()));
    for (const std::pair<std::string, Input_Item>& entry : reader.get_input_lists())
    {
        const InputStage stage = entry.second.default_rule.stage;
        if (stage == InputStage::Legacy) { continue; }
        ++counts[stage];
        EXPECT_FALSE(static_cast<bool>(entry.second.reset_value));
        EXPECT_TRUE(entry.second.domain.writable());
        EXPECT_EQ(entry.second.default_value.find("Resolution stage:"), std::string::npos);
        const ParameterMetadata metadata = ParameterHelp::get_metadata(entry.first);
        EXPECT_EQ(metadata.default_value, entry.second.default_value);
    }
    EXPECT_EQ(counts[InputStage::Environment], 1);
    EXPECT_EQ(counts[InputStage::Calculation], 2);
    EXPECT_EQ(counts[InputStage::Algorithm], 3);
    EXPECT_EQ(counts[InputStage::Numerical], 6);
    std::ostringstream yaml;
    ParameterHelp::generate_yaml(yaml);
    EXPECT_EQ(ParameterHelp::get_metadata("md_plast").default_value, "resolved md_pfirst");
    EXPECT_NE(yaml.str().find("resolution_stage: numerical"), std::string::npos);
    EXPECT_NE(yaml.str().find("requires md_pcouple==xyz when md_pmode==iso"), std::string::npos);
}

TEST_F(ReadInputStageTest, ClearDiscardsOldRequestsAndProvenance)
{
    ReadInput reader(0);
    write("md_pfirst -4\n");
    Parameter first;
    read(reader, first);
    reader.clear();
    EXPECT_TRUE(reader.resolutions().empty());
    write("");
    Parameter second;
    read(reader, second);
    EXPECT_DOUBLE_EQ(second.mdp.md_plast, -1.0);
    EXPECT_TRUE(reader.resolutions().at("md_pfirst").raw_request.empty());
}
} // namespace ModuleIO
