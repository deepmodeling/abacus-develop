#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/constants.h"
#include "source_base/tool_quit.h"

#include <array>
#include <cmath>

namespace ModuleIO
{
namespace
{

struct FieldParameterRule
{
    const char* name;
    int field_type;
    std::size_t size;
};

void check_periodic_dipoles(const Input_para& input)
{
    if (input.td_stype != 3)
    {
        if (!input.td_dipole_position.empty() || !input.td_dipole_width.empty())
        {
            ModuleBase::WARNING_QUIT("ReadInput", "Dipole geometry requires td_stype=3.");
        }
        return;
    }
    const std::size_t count = input.td_ttype.size();
    if (input.td_dipole_position.size() != 3 * count || input.td_dipole_width.size() != count)
    {
        ModuleBase::WARNING_QUIT("ReadInput", "Each dipole needs three td_dipole_position values and one td_dipole_width.");
    }
    for (const double width: input.td_dipole_width)
    {
        if (!std::isfinite(width) || width <= 0.0)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_dipole_width values must be finite and positive.");
        }
    }
    for (const double position: input.td_dipole_position)
    {
        if (!std::isfinite(position))
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_dipole_position values must be finite.");
        }
    }
}

void check_waveform_shapes(const Input_para& input, const std::array<std::size_t, 5>& field_counts)
{
    for (std::size_t index = 0; index < field_counts[0]; ++index)
    {
        if (input.td_gauss_sigma[index] == 0.0)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_gauss_sigma must be nonzero.");
        }
    }
    const std::array<const char*, 3> trape_step_names = {{"td_trape_t1", "td_trape_t2", "td_trape_t3"}};
    for (std::size_t index = 0; index < field_counts[1]; ++index)
    {
        const std::array<double, 3> steps = {{input.td_trape_t1[index], input.td_trape_t2[index], input.td_trape_t3[index]}};
        for (std::size_t boundary = 0; boundary < steps.size(); ++boundary)
        {
            if (steps[boundary] < 0.0 || steps[boundary] != std::floor(steps[boundary]))
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         std::string(trape_step_names[boundary]) + " for trapezoid field "
                                             + std::to_string(index + 1) + " must be a nonnegative integer value.");
            }
        }
        if (input.td_trape_t1[index] > input.td_trape_t2[index]
            || input.td_trape_t2[index] > input.td_trape_t3[index])
        {
            ModuleBase::WARNING_QUIT(
                "ReadInput",
                "Each trapezoid field must satisfy td_trape_t1 <= td_trape_t2 <= td_trape_t3.");
        }
    }
    for (std::size_t index = 0; index < field_counts[4]; ++index)
    {
        if (input.td_supsine_freq[index] == 0.0)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_supsine_freq must be nonzero.");
        }
        if (input.td_supsine_sigma[index] <= 0.0
            || input.td_supsine_sigma[index] >= ModuleBase::PI / 2.0)
        {
            ModuleBase::WARNING_QUIT("ReadInput",
                                     "td_supsine_sigma must be greater than 0 and less than pi/2.");
        }
        if (input.td_supsine_tstart[index] < input.td_tstart
            || input.td_supsine_tstart[index] >= input.td_supsine_tend[index]
            || input.td_supsine_tend[index] > input.td_tend)
        {
            ModuleBase::WARNING_QUIT(
                "ReadInput",
                "Each supersine pulse must satisfy td_tstart <= td_supsine_tstart < "
                "td_supsine_tend <= td_tend.");
        }
    }
}

void check_td_amplitudes(const Input_para& input)
{
    const bool periodic = input.td_stype == 3;
    const char* label = periodic ? "td_dipole_moment" : "td_efield_amp";
    const std::vector<double>& values = periodic ? input.td_dipole_moment : input.td_efield_amp;
    if (values.empty() || values.size() != input.td_ttype.size())
    {
        ModuleBase::WARNING_QUIT("ReadInput", std::string(label) + " must contain one value per td_ttype entry.");
    }
    for (double value: values)
    {
        if (!std::isfinite(value))
        {
            ModuleBase::WARNING_QUIT("ReadInput", std::string(label) + " must contain finite values.");
        }
    }
}

} // namespace

void check_td_efield_parameters(const Input_para& input)
{
    check_periodic_dipoles(input);
    // File input replaces the analytic waveforms, whose unused parameter arrays may be incomplete.
    if (input.init_vecpot)
    {
        return;
    }
    if (input.td_ttype.size() != input.td_vext_dire.size())
    {
        ModuleBase::WARNING_QUIT("ReadInput",
                                 "td_ttype and td_vext_dire must contain the same number of fields.");
    }
    check_td_amplitudes(input);
    for (const int direction: input.td_vext_dire)
    {
        if (direction < 1 || direction > 3)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_vext_dire must contain values from 1 to 3.");
        }
    }

    std::array<std::size_t, 5> field_counts = {{0, 0, 0, 0, 0}};
    for (const int field_type: input.td_ttype)
    {
        if (field_type < 0 || field_type > 4)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_ttype must contain values from 0 to 4.");
        }
        ++field_counts[field_type];
    }

    const std::array<FieldParameterRule, 19> rules = {{
        {"td_gauss_freq", 0, input.td_gauss_freq.size()},
        {"td_gauss_phase", 0, input.td_gauss_phase.size()},
        {"td_gauss_sigma", 0, input.td_gauss_sigma.size()},
        {"td_gauss_t0", 0, input.td_gauss_t0.size()},
        {"td_trape_freq", 1, input.td_trape_freq.size()},
        {"td_trape_phase", 1, input.td_trape_phase.size()},
        {"td_trape_t1", 1, input.td_trape_t1.size()},
        {"td_trape_t2", 1, input.td_trape_t2.size()},
        {"td_trape_t3", 1, input.td_trape_t3.size()},
        {"td_trigo_freq1", 2, input.td_trigo_freq1.size()},
        {"td_trigo_freq2", 2, input.td_trigo_freq2.size()},
        {"td_trigo_phase1", 2, input.td_trigo_phase1.size()},
        {"td_trigo_phase2", 2, input.td_trigo_phase2.size()},
        {"td_heavi_t0", 3, input.td_heavi_t0.size()},
        {"td_supsine_freq", 4, input.td_supsine_freq.size()},
        {"td_supsine_phase", 4, input.td_supsine_phase.size()},
        {"td_supsine_sigma", 4, input.td_supsine_sigma.size()},
        {"td_supsine_tstart", 4, input.td_supsine_tstart.size()},
        {"td_supsine_tend", 4, input.td_supsine_tend.size()},
    }};
    for (const FieldParameterRule& rule: rules)
    {
        const std::size_t field_count = field_counts[rule.field_type];
        if (field_count > 0 && rule.size != field_count)
        {
            ModuleBase::WARNING_QUIT("ReadInput",
                                     std::string(rule.name)
                                         + " must contain exactly one value for each td_ttype "
                                         + std::to_string(rule.field_type) + " occurrence.");
        }
    }

    check_waveform_shapes(input, field_counts);
}

void ReadInput::add_td_real_item(Input_Item& item, std::vector<double> Input_para::*field,
                                 const char* default_value, const char* unit, const char* availability)
{
    item.category = "Real-Time TDDFT (Common)";
    item.type = "Vector of Real";
    item.default_value = default_value;
    item.unit = unit;
    item.set_availability(availability);
    item.read_value = [field](const Input_Item& item, Parameter& para) {
        parse_expression(item.str_values, para.input.*field);
    };
    add_item(item);
}
} // namespace ModuleIO
