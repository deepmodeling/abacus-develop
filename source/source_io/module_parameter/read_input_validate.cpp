#include "read_input.h"

#include <string>

#include "input_domain.h"

namespace ModuleIO
{

std::string ReadInput::validate_explicit_tokens()
{
    // Validate original tokens before any reader or default hook can discard
    // an invalid value. In particular, std::stoi alone accepts numeric prefixes.
    std::string errors;
    for (const Input_Item* item : this->readvalue_items)
    {
        errors += item->domain.validate_explicit(item->label, item->str_values);
    }

    return errors;
}

std::string ReadInput::validate_multitoken_values()
{
    std::string errors;
    // out_dos, out_mat_xc, out_mat_p, out_mat_exx, and out_stru take one or two
    // tokens. Their vector domains skip the whole-token validation of the scalar
    // readers, so check that every supplied token is a complete value before any
    // read hook runs.
    for (const ModuleIO::Input_Item* item : this->readvalue_items)
    {
        const bool starts_with_boolean = item->label == "out_mat_xc" || item->label == "out_mat_p"
            || item->label == "out_mat_exx";
        const bool is_out_stru = item->label == "out_stru";
        if (!starts_with_boolean && item->label != "out_dos" && !is_out_stru)
        {
            continue;
        }
        bool valid = item->str_values.size() == 1 || item->str_values.size() == 2;
        if (valid)
        {
            valid = starts_with_boolean ? is_boolean_token(item->str_values[0])
                                        : (is_out_stru
                                               ? is_boolean_token(item->str_values[0]) || is_integer_token(item->str_values[0])
                                               : is_integer_token(item->str_values[0]));
        }
        if (valid && item->str_values.size() == 2)
        {
            valid = is_integer_token(item->str_values[1]);
        }
        if (!valid)
        {
            std::string expected_format_text;
            if (starts_with_boolean)
            {
                expected_format_text = "Expected a Boolean and an optional Integer.";
            }
            else if (is_out_stru)
            {
                expected_format_text = "Expected 0, 1, 2 (or a Boolean) and an optional nonnegative Integer.";
            }
            else
            {
                expected_format_text = "Expected one Integer and an optional precision Integer.";
            }
            const std::string expected_format = expected_format_text;
            const std::string diagnostic
                = input_diagnostic(item->label, longstring(item->str_values), "supplied", expected_format);
            errors += diagnostic;
        }
    }

    return errors;
}
} // namespace ModuleIO
