#ifndef MODULE_IO_INPUT_DEFAULT_H
#define MODULE_IO_INPUT_DEFAULT_H

#include "input_domain.h"

namespace ModuleIO
{
enum class InputStage { Legacy, Environment, Calculation, Algorithm, Numerical };
std::string input_stage_name(InputStage stage);

// Facts, not policy. Visibility is local to the INPUT-reading rank, not a
// promise about every node. Device initialization remains an all-rank action.
struct InputContext
{
    bool mpi_compiled = false;
    bool gpu_compiled = false;
    bool root_gpu_visible = false;
    bool root_gpu_probed = false;
    int process_count = 1;
    std::function<bool()> gpu_probe;
    static InputContext detect(int process_count);
};

std::string validate_input_device_capability(const std::string& device, const InputContext& context);
std::string validate_input_device_basis(const std::string& device, const std::string& basis);

// Small typed expressions for the first migration: constants, a parameter
// reference, and the process-count fact. No callback can write another field.
struct InputDefault
{
    enum class Source { Literal, Parameter, ProcessCount };
    InputStage stage = InputStage::Legacy;
    Source source = Source::Literal;
    InputValue literal;
    std::string dependency;

    InputDefault() = default;
    InputDefault(InputStage stage, const InputValue& value);
    static InputDefault from_parameter(InputStage stage, const std::string& name);
    // The documented explicit 0 spelling also requests the process count.
    static InputDefault process_count(InputStage stage);
    std::string description() const;
};

enum class InputOrigin { Explicit, EquivalentSpelling, DefaultRule, Requirement, Automatic };
struct InputResolution
{
    std::vector<std::string> raw_request;
    InputValue requested;
    InputValue value;
    InputStage stage = InputStage::Legacy;
    InputOrigin origin = InputOrigin::DefaultRule;
    std::string explanation;
};
using InputResolutions = std::map<std::string, InputResolution>;
} // namespace ModuleIO
#endif // MODULE_IO_INPUT_DEFAULT_H
