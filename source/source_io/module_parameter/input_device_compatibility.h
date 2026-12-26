#ifndef MODULE_IO_INPUT_DEVICE_COMPATIBILITY_H
#define MODULE_IO_INPUT_DEVICE_COMPATIBILITY_H

#include "input_parameter.h"

#include <string>

namespace ModuleIO
{
// Check explicit GPU requests against build capabilities without probing hardware.
std::string validate_input_device_compatibility(const Input_para& input);
} // namespace ModuleIO

#endif
