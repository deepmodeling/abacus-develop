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

void enable_pw_pdos(const ModuleIO::ReadInput& reader, Parameter& parameter)
{
    read_scalar(reader, parameter, "basis_type", "pw");
    read_scalar(reader, parameter, "symmetry", "-1");
    read_scalar(reader, parameter, "out_dos", "1");
    read_scalar(reader, parameter, "out_pdos", "true");
}
} // namespace

TEST(ReadInputOutBand, PwPdosIsOptIn)
{
    ModuleIO::ReadInput reader(0);
    Parameter parameter;
    const ModuleIO::Input_Item item = input_item(reader, "out_pdos");
    EXPECT_FALSE(parameter.inp.out_pdos);
    EXPECT_EQ(item.default_value, "false");
    EXPECT_NO_THROW(item.check_value(item, parameter));
}

TEST(ReadInputOutBand, PwPdosAcceptsScfAndNscfCollinearModes)
{
    ModuleIO::ReadInput reader(0);
    const ModuleIO::Input_Item item = input_item(reader, "out_pdos");
    for (int nspin = 1; nspin <= 2; ++nspin)
    {
        Parameter parameter;
        enable_pw_pdos(reader, parameter);
        const std::string spin = std::to_string(nspin);
        read_scalar(reader, parameter, "nspin", spin);
        EXPECT_NO_THROW(item.check_value(item, parameter));
        read_scalar(reader, parameter, "calculation", "nscf");
        EXPECT_NO_THROW(item.check_value(item, parameter));
    }
}

TEST(ReadInputOutBand, PwPdosRejectsUnsupportedModesAndInvalidGaussian)
{
    ModuleIO::ReadInput reader(0);
    const ModuleIO::Input_Item item = input_item(reader, "out_pdos");
    const std::vector<std::pair<std::string, std::string>> invalid = {
        {"basis_type", "lcao"}, {"esolver_type", "sdft"}, {"calculation", "relax"},
        {"out_dos", "0"}, {"out_dos", "2"}, {"nspin", "4"}, {"symmetry", "1"},
        {"symmetry", "0"}, {"mem_saver", "1"}, {"bndpar", "2"},
        {"dos_sigma", "0"}, {"dos_sigma", "nan"}, {"dos_edelta_ev", "-1"}};
    for (const std::pair<std::string, std::string>& setting : invalid)
    {
        Parameter parameter;
        enable_pw_pdos(reader, parameter);
        read_scalar(reader, parameter, setting.first, setting.second);
        EXPECT_EXIT(item.check_value(item, parameter), ::testing::ExitedWithCode(1), "") << setting.first;
    }
}
