#include "source_io/module_parameter/read_input.h"

#include <gtest/gtest.h>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{
ModuleIO::Input_Item input_item(const ModuleIO::ReadInput& reader, const std::string& name)
{
    for (const std::pair<std::string, ModuleIO::Input_Item>& entry : reader.get_input_lists())
    {
        if (entry.first == name) { return entry.second; }
    }
    throw std::runtime_error("Missing INPUT item: " + name);
}

void read_scalar(const ModuleIO::ReadInput& reader, Parameter& parameter,
                 const std::string& name, const std::string& value)
{
    ModuleIO::Input_Item item = input_item(reader, name);
    item.str_values = {value};
    item.read_value(item, parameter);
}

void enable_pw_pdos(const ModuleIO::ReadInput& reader, Parameter& parameter, int mode)
{
    read_scalar(reader, parameter, "basis_type", "pw");
    read_scalar(reader, parameter, "symmetry", "-1");
    const std::string value = std::to_string(mode);
    read_scalar(reader, parameter, "out_dos", value);
}
} // namespace

TEST(ReadInputOutBand, LegacyModesAndDefaultArePreserved)
{
    ModuleIO::ReadInput reader(0);
    const ModuleIO::Input_Item item = input_item(reader, "out_dos");
    Parameter parameter;
    EXPECT_EQ(parameter.inp.out_dos[0], 0);
    EXPECT_THROW(input_item(reader, "pdos_method"), std::runtime_error);
    for (const std::string& basis : {"pw", "lcao"})
    {
        read_scalar(reader, parameter, "basis_type", basis);
        for (int mode = 0; mode <= 2; ++mode)
        {
            const std::string value = std::to_string(mode);
            read_scalar(reader, parameter, "out_dos", value);
            EXPECT_NO_THROW(item.check_value(item, parameter));
        }
    }
}

TEST(ReadInputOutBand, PwProjectionAcceptsBothFormatsScfNscfAndCollinearSpins)
{
    ModuleIO::ReadInput reader(0);
    const ModuleIO::Input_Item item = input_item(reader, "out_dos");
    for (int mode = 3; mode <= 8; ++mode)
    {
        for (int nspin = 1; nspin <= 2; ++nspin)
        {
            Parameter parameter;
            enable_pw_pdos(reader, parameter, mode);
            const std::string spin = std::to_string(nspin);
            read_scalar(reader, parameter, "nspin", spin);
            EXPECT_NO_THROW(item.check_value(item, parameter));
            read_scalar(reader, parameter, "calculation", "nscf");
            EXPECT_NO_THROW(item.check_value(item, parameter));
        }
    }
}

TEST(ReadInputOutBand, PwProjectionRejectsUnsupportedModesAndInvalidGaussian)
{
    ModuleIO::ReadInput reader(0);
    const ModuleIO::Input_Item item = input_item(reader, "out_dos");
    const std::vector<std::pair<std::string, std::string>> invalid = {
        {"basis_type", "lcao_in_pw"}, {"esolver_type", "sdft"}, {"calculation", "relax"},
        {"calculation", "get_wf"}, {"calculation", "get_pchg"},
        {"out_dos", "-1"}, {"out_dos", "9"}, {"nspin", "4"}, {"symmetry", "1"},
        {"symmetry", "0"}, {"gamma_only", "true"}, {"mem_saver", "1"}, {"bndpar", "2"},
        {"dos_sigma", "0"}, {"dos_sigma", "nan"}, {"dos_edelta_ev", "-1"}};
    for (int mode = 3; mode <= 8; ++mode)
    {
        for (const std::pair<std::string, std::string>& setting : invalid)
        {
            Parameter parameter;
            enable_pw_pdos(reader, parameter, mode);
            read_scalar(reader, parameter, setting.first, setting.second);
            item.reset_value(item, parameter);
            EXPECT_EXIT(item.check_value(item, parameter), testing::ExitedWithCode(1), "") << setting.first;
        }
    }
}

TEST(ReadInputOutBand, PrecisionAndResetRetainOutputIntent)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameter;
    enable_pw_pdos(reader, parameter, 3);
    ModuleIO::Input_Item item = input_item(reader, "out_dos");
    item.str_values = {"3", "12"};
    item.read_value(item, parameter);
    EXPECT_EQ(parameter.inp.out_dos[1], 12);
    EXPECT_NO_THROW(item.check_value(item, parameter));
    read_scalar(reader, parameter, "calculation", "get_wf");
    item.reset_value(item, parameter);
    EXPECT_EQ(parameter.inp.out_dos[0], 3); // unsupported requests must reach validation
    read_scalar(reader, parameter, "out_dos", "1");
    item.reset_value(item, parameter);
    EXPECT_EQ(parameter.inp.out_dos[0], 0); // legacy get_wf reset
}

TEST(ReadInputOutBand, LcaoAcceptsAllMethodsGammaAndSpinorWithoutPwRestrictions)
{
    ModuleIO::ReadInput reader(0);
    const ModuleIO::Input_Item item = input_item(reader, "out_dos");
    for (int mode = 3; mode <= 8; ++mode)
    {
        for (const std::string& spin : {"1", "2", "4"})
        {
            Parameter parameter;
            const std::string value = std::to_string(mode);
            read_scalar(reader, parameter, "basis_type", "lcao");
            read_scalar(reader, parameter, "out_dos", value);
            read_scalar(reader, parameter, "nspin", spin);
            EXPECT_NO_THROW(item.check_value(item, parameter));
            read_scalar(reader, parameter, "gamma_only", "true");
            EXPECT_NO_THROW(item.check_value(item, parameter));
            read_scalar(reader, parameter, "calculation", "nscf");
            EXPECT_NO_THROW(item.check_value(item, parameter));
            read_scalar(reader, parameter, "dos_sigma", "0");
            EXPECT_EXIT(item.check_value(item, parameter), testing::ExitedWithCode(1), "");
        }
    }
}
