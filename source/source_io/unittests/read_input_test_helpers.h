#ifndef ABACUS_READ_INPUT_TEST_HELPERS_H
#define ABACUS_READ_INPUT_TEST_HELPERS_H

#include "source_base/tool_quit.h"
#include "source_io/module_parameter/parameter.h"
#include "source_io/module_parameter/read_input.h"

#include <algorithm>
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

namespace ReadInputTest
{
inline ModuleIO::Input_Item item_named(const ModuleIO::ReadInput &reader, const std::string &name)
{
    const std::vector<std::pair<std::string, ModuleIO::Input_Item>> &items = reader.get_input_lists();
    const std::vector<std::pair<std::string, ModuleIO::Input_Item>>::const_iterator found = std::find_if(
        items.begin(), items.end(),
        [&name](const std::pair<std::string, ModuleIO::Input_Item> &entry) { return entry.first == name; });
    if (found == items.end())
    {
        throw std::runtime_error("Missing INPUT registration: " + name);
    }
    return found->second;
}

inline void read_value(
    const ModuleIO::ReadInput &reader,
    Parameter &parameter,
    const std::string &name,
    const std::string &value)
{
    ModuleIO::Input_Item item = item_named(reader, name);
    item.str_values = {value};
    item.read_value(item, parameter);
}
inline void check_item(const ModuleIO::Input_Item &item, const Parameter &param)
{
    ModuleIO::ReadInput schema(-1);
    ModuleIO::InputValues values;
    for (const std::pair<std::string, ModuleIO::Input_Item> &entry : schema.get_input_lists())
    {
        if (entry.second.domain.bound())
        {
            values[entry.first] = entry.second.domain.value(param);
        }
    }
    std::string error = item.domain.validate_resolved(item.label, values);
    error += item.domain.validate_requirements(item.label, values);
    if (!error.empty())
    {
        ModuleBase::WARNING_QUIT("ReadInput", error);
    }
    if (item.check_value)
    {
        item.check_value(item, param);
    }
}

} // namespace ReadInputTest

#endif // ABACUS_READ_INPUT_TEST_HELPERS_H
