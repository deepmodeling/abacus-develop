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

// Formula text belongs to the registration, never to user-supplied INPUT.
struct InputDefault
{
    enum class Automatic { Never, Negative, NonPositive, ProcessCount };
    InputStage stage = InputStage::Legacy;
    Automatic automatic = Automatic::Never;

    InputDefault() = default;
    InputDefault(InputStage stage, const InputValue& value);
    static InputDefault formula(InputStage stage, const std::string& expression);
    static InputDefault process_count(InputStage stage);
    static constexpr int density_cutoff_ratio = 4;
    static InputDefault wave_cutoff();
    bool use_default(const InputValue& request) const;
    std::vector<std::string> dependencies() const;
    AvailabilityValueKind kind(const std::map<std::string, AvailabilityValueKind>& types) const;
    InputValue evaluate(const InputValues& values, const InputContext& context, const InputValues& requests) const;
    std::string description() const;

  private:
    std::string expression_;
    InputValue literal_;
    bool wave_cutoff_ = false;
    std::vector<std::string> postfix_;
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
