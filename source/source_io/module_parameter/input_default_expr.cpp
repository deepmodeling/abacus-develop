// Parse registered INPUT default formulas and derive their dependencies, values and help text.
#include "input_default.h"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <sstream>
#include <stdexcept>

namespace ModuleIO
{
namespace
{
using Kind = AvailabilityValueKind;
constexpr double lcao_wave_cutoff_ry = 100.0;

bool number(const std::string& token)
{
    return token.front() == '.' || (token.front() >= '0' && token.front() <= '9');
}

bool operation(const std::string& token)
{
    return token == "+" || token == "-" || token == "*" || token == "/";
}

// Compile the small registration grammar once. Parentheses affect order only.
class FormulaParser
{
  public:
    std::vector<std::string> parse(const std::string& text)
    {
        input_.str(text);
        expression(Precedence::Sum);
        if (peek() != EOF) { fail(); }
        return tokens_;
    }

  private:
    enum class Precedence { Sum, Product, Operand };
    std::istringstream input_;
    std::vector<std::string> tokens_;

    void fail() const
    {
        throw std::invalid_argument("Invalid INPUT default formula: " + input_.str());
    }

    int peek()
    {
        input_ >> std::ws;
        return input_.peek();
    }

    void expression(Precedence level)
    {
        if (level == Precedence::Operand)
        {
            operand();
            return;
        }
        const std::string symbols = level == Precedence::Sum ? "+-" : "*/";
        const Precedence next = level == Precedence::Sum ? Precedence::Product : Precedence::Operand;
        expression(next);
        while (symbols.find(peek()) != std::string::npos)
        {
            const std::string op(1, input_.get());
            expression(next);
            tokens_.push_back(op);
        }
    }

    void operand()
    {
        const int first = peek();
        if (first == '(')
        {
            input_.get();
            expression(Precedence::Sum);
            if (peek() != ')') { fail(); }
            input_.get();
            return;
        }
        if (first == '-' || first == '+')
        {
            input_.get();
            if (first == '-') { tokens_.push_back("0"); }
            operand();
            if (first == '-') { tokens_.push_back("-"); }
            return;
        }
        if (first == '.' || std::isdigit(first))
        {
            const std::streampos begin = input_.tellg();
            double value = 0;
            if (!(input_ >> value) || !std::isfinite(value)) { fail(); }
            const size_t length = input_.eof() ? std::string::npos : size_t(input_.tellg() - begin);
            const std::string token = input_.str().substr(begin, length);
            tokens_.push_back(token);
            return;
        }
        if (!std::isalpha(first) && first != '_') { fail(); }
        std::string name;
        while (std::isalnum(input_.peek()) || input_.peek() == '_') { name += input_.get(); }
        tokens_.push_back(name);
    }
};

InputValue calculate(const std::string& op, const InputValue& left, const InputValue& right)
{
    const double a = left.numbers.at(0);
    const double b = right.numbers.at(0);
    if (op == "/" && b == 0) { throw std::invalid_argument("Division by zero in INPUT default"); }
    double result = 0;
    if (op == "+") { result = a + b; }
    else if (op == "-") { result = a - b; }
    else if (op == "*") { result = a * b; }
    else { result = a / b; }
    if (!std::isfinite(result)) { throw std::invalid_argument("Non-finite INPUT default"); }
    return InputValue(result);
}
} // namespace

InputDefault::InputDefault(InputStage stage, const InputValue& value) : stage(stage), literal_(value) {}

InputDefault InputDefault::formula(InputStage stage, const std::string& expression)
{
    InputDefault rule;
    rule.stage = stage;
    rule.expression_ = expression;
    FormulaParser parser;
    rule.postfix_ = parser.parse(expression);
    return rule;
}

InputDefault InputDefault::process_count(InputStage stage)
{
    InputDefault rule = formula(stage, "process_count");
    rule.automatic = Automatic::ProcessCount;
    return rule;
}

InputDefault InputDefault::wave_cutoff()
{
    const InputValue pw_wave_cutoff_ry(50.0);
    InputDefault rule(InputStage::Numerical, pw_wave_cutoff_ry);
    rule.wave_cutoff_ = true;
    return rule;
}

bool InputDefault::use_default(const InputValue& request) const
{
    if (automatic == Automatic::Never) { return false; }
    const double value = request.numbers.at(0);
    if (automatic == Automatic::Negative) { return value < 0; }
    if (automatic == Automatic::NonPositive) { return value <= 0; }
    return value == 0;
}

std::string InputDefault::description() const
{
    if (wave_cutoff_)
    {
        const InputValue lcao_cutoff(lcao_wave_cutoff_ry);
        return "ecutrho / " + std::to_string(density_cutoff_ratio) + " (if ecutrho is set), otherwise "
               + lcao_cutoff.format() + " for LCAO or " + literal_.format() + " for PW";
    }
    return expression_.empty() ? literal_.format() : expression_;
}

std::vector<std::string> InputDefault::dependencies() const
{
    std::vector<std::string> names;
    for (const std::string& token : postfix_)
    {
        if (!number(token) && !operation(token) && token != "process_count") { names.push_back(token); }
    }
    return names;
}

AvailabilityValueKind InputDefault::kind(const std::map<std::string, Kind>& types) const
{
    if (postfix_.empty()) { return literal_.kind; }
    const bool arithmetic = postfix_.size() > 1;
    for (const std::string& token : postfix_)
    {
        if (operation(token) || number(token)) { continue; }
        const Kind type = token == "process_count" ? Kind::Integer : types.at(token);
        if (!arithmetic) { return type; }
        if (type != Kind::Integer && type != Kind::Real)
        {
            throw std::invalid_argument("Non-numeric operand in INPUT default: " + token);
        }
    }
    return Kind::Real;
}

InputValue InputDefault::evaluate(const InputValues& values, const InputContext& context,
                                  const InputValues& requests) const
{
    // Only the original density request may supply the reverse conversion.
    // Reading the resolved density here would create a cycle.
    if (wave_cutoff_)
    {
        const InputValues::const_iterator density = requests.find("ecutrho");
        if (density != requests.end())
        {
            const double cutoff = density->second.numbers.at(0) / density_cutoff_ratio;
            return InputValue(cutoff);
        }
        const InputValues::const_iterator basis = requests.find("basis_type");
        if (basis != requests.end() && basis->second.strings.at(0) == "lcao") { return InputValue(lcao_wave_cutoff_ry); }
    }
    if (postfix_.empty()) { return literal_; }
    std::vector<InputValue> stack;
    for (const std::string& token : postfix_)
    {
        if (operation(token))
        {
            const InputValue right = stack.back();
            stack.pop_back();
            stack.back() = calculate(token, stack.back(), right);
        }
        else if (number(token))
        {
            const double value = std::stod(token);
            stack.emplace_back(value);
        }
        else if (token == "process_count") { stack.emplace_back(context.process_count); }
        else { stack.push_back(values.at(token)); }
    }
    return stack.back();
}
} // namespace ModuleIO
