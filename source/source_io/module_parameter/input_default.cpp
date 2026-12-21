#include "read_input.h"
#include "source_base/module_device/device.h"

#include <set>
#include <stdexcept>

namespace ModuleIO
{
std::string input_stage_name(const InputStage stage)
{
    switch (stage)
    {
    case InputStage::Environment: return "environment";
    case InputStage::Calculation: return "calculation";
    case InputStage::Algorithm: return "algorithm";
    case InputStage::Numerical: return "numerical";
    default: return "legacy";
    }
}

InputContext InputContext::detect(const int process_count)
{
    InputContext context;
    context.process_count = process_count;
#ifdef __MPI
    context.mpi_compiled = true;
#endif
    context.gpu_compiled = base_device::information::gpu_support_compiled();
    // Defer the local CUDA/HIP probe until Environment resolution selects device=gpu.
    if (context.gpu_compiled) { context.gpu_probe = base_device::information::probe_gpu_availability; }
    return context;
}

std::string validate_input_device_capability(const std::string& device, const InputContext& context)
{
    if (device != "gpu") { return ""; }
    std::string expected;
    if (!context.gpu_compiled) { expected = "GPU support was not compiled into this executable."; }
    else
    {
        bool visible = context.root_gpu_visible;
        if (!visible && !context.root_gpu_probed && context.gpu_probe) { visible = context.gpu_probe(); }
        if (!visible) { expected = "No available GPU was found on the INPUT-reading rank."; }
    }
    if (expected.empty()) { return ""; }
    return input_diagnostic("device", device, "resolved", expected);
}

std::string validate_input_device_basis(const std::string& device, const std::string& basis)
{
    if (device != "gpu" || basis != "lcao_in_pw") { return ""; }
    return input_diagnostic("device", device, "resolved", "The GPU does not support basis_type=lcao_in_pw.");
}

InputDefault::InputDefault(const InputStage stage, const InputValue& value) : stage(stage), literal(value) {}

InputDefault InputDefault::from_parameter(const InputStage stage, const std::string& name)
{
    InputDefault rule;
    rule.stage = stage;
    rule.source = Source::Parameter;
    rule.dependency = name;
    return rule;
}

InputDefault InputDefault::process_count(const InputStage stage)
{
    InputDefault rule;
    rule.stage = stage;
    rule.source = Source::ProcessCount;
    return rule;
}

std::string InputDefault::description() const
{
    if (source == Source::Parameter) { return "resolved " + dependency; }
    if (source == Source::ProcessCount) { return "number of MPI processes (explicit 0 has the same meaning)"; }
    return literal.format();
}

namespace
{
using Registry = std::vector<std::pair<std::string, Input_Item>>;

void references(const AvailabilityExpr& expression, std::set<std::string>& names)
{
    if (expression.is_leaf() && !expression.condition.param.empty()) { names.insert(expression.condition.param); }
    for (const AvailabilityExpr& child : expression.children) { references(child, names); }
}

void equalities(const AvailabilityExpr& expression, std::vector<AvailabilityCondition>& terms)
{
    if (expression.is_leaf() && expression.condition.op == "==") { terms.push_back(expression.condition); }
    if (expression.op == "and")
    {
        for (const AvailabilityExpr& child : expression.children) { equalities(child, terms); }
    }
}

struct TargetRequirement
{
    std::string owner;
    AvailabilityExpr when;
    AvailabilityCondition required;
    InputValue value;
};

struct DefaultNode
{
    const Input_Item* item = nullptr;
    std::set<std::string> dependencies;
    std::vector<TargetRequirement> requirements;
};

struct RequirementCheck
{
    std::string owner;
    InputRequirement requirement;
    std::set<std::string> references;
};

std::string validate_environment_device(const std::string& device, InputContext& context)
{
    if (device == "gpu" && context.gpu_compiled && !context.root_gpu_visible
        && !context.root_gpu_probed && context.gpu_probe)
    {
        // Local, non-collective discovery only. This never selects a computing device.
        context.root_gpu_visible = context.gpu_probe();
        context.root_gpu_probed = true;
    }
    return validate_input_device_capability(device, context);
}

// A per-read graph, not persistent mutable readiness flags on INPUT items.
// All incoming requirements are collected before any node can be finalized.
class DefaultGraph
{
  public:
    explicit DefaultGraph(const Registry& registry)
    {
        for (const Registry::value_type& entry : registry)
        {
            const Input_Item& item = entry.second;
            if (item.default_rule.stage == InputStage::Legacy) { continue; }
            if (item.reset_value || !item.domain.writable())
            {
                throw std::invalid_argument("Staged INPUT needs a typed binding and no legacy reset: " + entry.first);
            }
            DefaultNode node;
            node.item = &item;
            if (item.default_rule.source == InputDefault::Source::Parameter)
            {
                node.dependencies.insert(item.default_rule.dependency);
            }
            nodes_[entry.first] = node;
        }
        collect_requirements(registry);
        validate_dependencies();
        std::map<std::string, int> marks;
        const std::vector<InputStage> stages = {InputStage::Environment, InputStage::Calculation,
                                               InputStage::Algorithm, InputStage::Numerical};
        for (const InputStage stage : stages)
        {
            for (const std::pair<const std::string, DefaultNode>& entry : nodes_)
            {
                if (entry.second.item->default_rule.stage == stage) { visit(entry.first, marks); }
            }
        }
    }

    std::string description(const std::string& name) const
    {
        const DefaultNode& node = nodes_.at(name);
        std::string text = node.item->default_rule.description();
        for (const TargetRequirement& rule : node.requirements)
        {
            text += "; requires " + rule.required.to_string() + " when " + rule.when.to_string();
        }
        return text;
    }

    InputResolutions resolve(InputContext& context) const
    {
        if (context.process_count < 1) { throw std::invalid_argument("INPUT context requires a positive process count."); }
        InputValues values;
        InputResolutions results;
        for (size_t index = 0; index < order_.size(); ++index)
        {
            const std::string& name = order_[index];
            const DefaultNode& node = nodes_.at(name);
            const Input_Item& item = *node.item;
            const InputDefault& rule = item.default_rule;
            InputResolution result;
            result.stage = rule.stage;
            result.raw_request = item.str_values;
            result.explanation = rule.description();
            if (item.is_read())
            {
                if (item.str_values.size() != 1) { throw std::invalid_argument("Staged INPUT requires one scalar: " + name); }
                result.requested = parse_input_scalar(item.domain.kind(), item.str_values.front());
                result.value = result.requested;
                result.origin = InputOrigin::Explicit;
                result.explanation = "explicit INPUT";
                if (item.str_values.front() != result.requested.format())
                {
                    result.origin = InputOrigin::EquivalentSpelling;
                    result.explanation = "equivalent scalar spelling of explicit INPUT";
                }
            }
            else if (rule.source == InputDefault::Source::Parameter) { result.value = values.at(rule.dependency); }
            else if (rule.source == InputDefault::Source::ProcessCount) { result.value = InputValue(context.process_count); }
            else { result.value = rule.literal; }

            const InputValue automatic(0);
            if (item.is_read() && rule.source == InputDefault::Source::ProcessCount
                && equal_input_values(result.requested, automatic))
            {
                result.value = InputValue(context.process_count);
                result.origin = InputOrigin::Automatic;
                result.explanation = rule.description();
            }
            apply_requirements(name, node, values, result);
            if (rule.source == InputDefault::Source::ProcessCount)
            {
                const double count = result.value.numbers.at(0);
                if (count < 0) { throw std::invalid_argument(name + " must not be negative."); }
                if (count > context.process_count)
                {
                    throw std::invalid_argument(name + " cannot exceed the number of MPI processes.");
                }
            }
            values[name] = result.value;
            validate_requirements(values);
            results[name] = result;

            // Gate the next stage using only completed environment values and
            // immutable facts. No Parameter writes or later basis choices here.
            const size_t next = index + 1;
            const bool stage_ends = next == order_.size()
                                    || nodes_.at(order_[next]).item->default_rule.stage != rule.stage;
            if (stage_ends && rule.stage == InputStage::Environment)
            {
                const std::string& device = values.at("device").strings.at(0);
                const std::string error = validate_environment_device(device, context);
                if (!error.empty()) { throw std::invalid_argument(error); }
            }
        }
        return results;
    }

  private:
    std::map<std::string, DefaultNode> nodes_;
    std::vector<std::string> order_;
    std::vector<RequirementCheck> requirement_checks_;

    void collect_requirements(const Registry& registry)
    {
        for (const Registry::value_type& entry : registry)
        {
            for (const InputRequirement& requirement : entry.second.domain.requirements())
            {
                if (!requirement.resolve_defaults) { continue; }
                std::vector<AvailabilityCondition> terms;
                equalities(requirement.require, terms);
                std::set<std::string> targets;
                references(requirement.require, targets);
                for (const std::string& target : targets)
                {
                    if (nodes_.count(target) != 0)
                    {
                        // Equality extraction derives defaults; it must not
                        // discard other predicates on the same target.
                        RequirementCheck check;
                        check.owner = entry.first;
                        check.requirement = requirement;
                        check.references = targets;
                        references(requirement.when, check.references);
                        requirement_checks_.push_back(check);
                        break;
                    }
                }
                for (const AvailabilityCondition& term : terms)
                {
                    const std::map<std::string, DefaultNode>::iterator found = nodes_.find(term.param);
                    if (found == nodes_.end()) { continue; } // Explicit transition boundary.
                    TargetRequirement rule;
                    rule.owner = entry.first;
                    rule.when = requirement.when;
                    rule.required = term;
                    rule.value = parse_input_scalar(found->second.item->domain.kind(), term.values.at(0));
                    found->second.requirements.push_back(rule);
                    references(rule.when, found->second.dependencies);
                }
            }
        }
    }

    void validate_requirements(const InputValues& values) const
    {
        for (const RequirementCheck& check : requirement_checks_)
        {
            bool ready = true;
            for (const std::string& name : check.references)
            {
                if (values.count(name) == 0) { ready = false; break; }
            }
            // Legacy values are not final here. The reader validates the
            // complete expression again after legacy defaults/normalization.
            if (!ready || !evaluate_input_condition(check.requirement.when, values)) { continue; }
            if (evaluate_input_condition(check.requirement.require, values)) { continue; }
            std::string actual;
            for (const std::string& name : check.references)
            {
                if (!actual.empty()) { actual += ", "; }
                actual += name + "=" + values.at(name).format();
            }
            const std::string expected = "Requires " + check.requirement.require.to_string()
                + ". Only fixed equalities joined by and can supply omitted values; "
                  "other unsatisfied constraints need explicit input.";
            const std::string diagnostic = input_diagnostic(check.owner, actual, "configuration", expected);
            throw std::invalid_argument(diagnostic);
        }
    }

    void validate_dependencies() const
    {
        for (const std::pair<const std::string, DefaultNode>& entry : nodes_)
        {
            const Input_Item& item = *entry.second.item;
            const InputDefault& rule = item.default_rule;
            for (const std::string& dependency : entry.second.dependencies)
            {
                const std::map<std::string, DefaultNode>::const_iterator found = nodes_.find(dependency);
                if (found == nodes_.end())
                {
                    throw std::invalid_argument("Missing or unmigrated INPUT dependency: " + entry.first + " -> " + dependency);
                }
                if (found->second.item->default_rule.stage > rule.stage)
                {
                    throw std::invalid_argument("Reverse-stage INPUT dependency: " + entry.first + " -> " + dependency);
                }
            }
            AvailabilityValueKind kind = rule.literal.kind;
            if (rule.source == InputDefault::Source::Parameter) { kind = nodes_.at(rule.dependency).item->domain.kind(); }
            if (rule.source == InputDefault::Source::ProcessCount) { kind = AvailabilityValueKind::Integer; }
            if (kind != item.domain.kind()) { throw std::invalid_argument("INPUT default type mismatch: " + entry.first); }
        }
    }

    void visit(const std::string& name, std::map<std::string, int>& marks)
    {
        if (marks[name] == 2) { return; }
        if (marks[name] == 1) { throw std::invalid_argument("Cyclic INPUT default dependency at " + name); }
        marks[name] = 1;
        for (const std::string& dependency : nodes_.at(name).dependencies) { visit(dependency, marks); }
        marks[name] = 2;
        order_.push_back(name);
    }

    void apply_requirements(const std::string& name, const DefaultNode& node, const InputValues& values,
                            InputResolution& result) const
    {
        bool constrained = false;
        for (const TargetRequirement& rule : node.requirements)
        {
            if (!evaluate_input_condition(rule.when, values)) { continue; }
            const bool mismatch = !equal_input_values(result.value, rule.value);
            if (mismatch && (!result.raw_request.empty() || constrained))
            {
                const std::string actual = result.value.format();
                const std::string expected = "Requires " + rule.required.to_string() + " when " + rule.when.to_string()
                                             + " (declared by " + rule.owner + ").";
                const std::string origin = result.raw_request.empty() ? "conflicting requirements" : "supplied";
                std::string diagnostic = input_diagnostic(name, actual, origin, expected);
                diagnostic += "Context: " + name + "=" + actual;
                std::set<std::string> dependencies;
                references(rule.when, dependencies);
                for (const std::string& dependency : dependencies)
                {
                    diagnostic += ", " + dependency + "=" + values.at(dependency).format();
                }
                diagnostic += "\nRequirement owner: " + input_manual_link(rule.owner) + "\n";
                throw std::invalid_argument(diagnostic);
            }
            if (result.raw_request.empty())
            {
                result.value = rule.value;
                result.origin = InputOrigin::Requirement;
                if (!constrained) { result.explanation.clear(); }
                if (!result.explanation.empty()) { result.explanation += "; "; }
                result.explanation += rule.required.to_string() + " when " + rule.when.to_string()
                                      + " (declared by " + rule.owner + ")";
            }
            constrained = true;
        }
    }
};
} // namespace

void ReadInput::initialize_default_metadata()
{
    try
    {
        const DefaultGraph graph(input_lists);
        for (std::pair<std::string, Input_Item>& entry : input_lists)
        {
            if (entry.second.default_rule.stage != InputStage::Legacy)
            {
                entry.second.default_value = graph.description(entry.first);
            }
        }
    }
    catch (const std::invalid_argument& error)
    {
        // Defer declaration errors to the shared INPUT diagnostic path.
        default_metadata_error_ = std::string(error.what()) + "\n";
    }
}

std::string ReadInput::resolve_staged_defaults(Parameter& param)
{
    if (!default_metadata_error_.empty()) { return default_metadata_error_; }
    try
    {
        const DefaultGraph graph(input_lists);
        resolutions_ = graph.resolve(context_);
        // Resolution is pure; commit once after the complete graph succeeds.
        for (const std::pair<std::string, Input_Item>& entry : input_lists)
        {
            const InputResolutions::const_iterator found = resolutions_.find(entry.first);
            if (found != resolutions_.end()) { entry.second.domain.assign(param, found->second.value); }
        }
    }
    catch (const std::exception& error) { return std::string(error.what()) + "\n"; }
    return "";
}

std::string ReadInput::check_finalized_defaults(const Parameter& param, const std::string& writer) const
{
    for (const std::pair<std::string, Input_Item>& entry : input_lists)
    {
        const InputResolutions::const_iterator found = resolutions_.find(entry.first);
        if (found == resolutions_.end()) { continue; }
        const InputValue actual = entry.second.domain.value(param);
        if (!equal_input_values(actual, found->second.value))
        {
            return "Legacy writer '" + writer + "' changed finalized INPUT '" + entry.first + "' from "
                   + found->second.value.format() + " to " + actual.format() + ". Migrate the dependency first.\n";
        }
    }
    return "";
}
} // namespace ModuleIO
