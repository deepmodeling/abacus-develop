#include "config.h"
#include <algorithm>
#include <cerrno>
#include <climits>
#include <cstdlib>
#include <cmath>
#include <iomanip>
#include <stdexcept>
#include <set>
#include <sstream>

namespace rirs
{
namespace
{
bool parse_flag(const std::string& key, const std::string& value)
{
    if (value == "1") return true;
    if (value == "0") return false;
    throw std::invalid_argument(key + " must be 0 or 1");
}

int parse_count(const std::string& key, const std::string& value)
{
    if (value.empty() || value.find_first_not_of("0123456789") != std::string::npos)
        throw std::invalid_argument(key + " must be a positive integer");
    errno = 0;
    const long number = std::strtol(value.c_str(), nullptr, 10);
    if (errno == ERANGE || number < 1 || number > INT_MAX) throw std::invalid_argument(key + " must be a positive integer");
    return static_cast<int>(number);
}

double parse_number(const std::string& key, const std::string& value)
{
    if (value.empty() || value.find_first_not_of("0123456789.eE+-") != std::string::npos)
        throw std::invalid_argument("invalid RI-RS number " + key);
    char* end = nullptr;
    errno = 0;
    const double number = std::strtod(value.c_str(), &end);
    if (errno == ERANGE || *end || !std::isfinite(number) || number < 0.)
        throw std::invalid_argument(key + " must be nonnegative and finite");
    return number;
}

double parse_positive(const std::string& key, const std::string& value)
{
    const double number = parse_number(key, value);
    if (!number) throw std::invalid_argument(key + " must be positive");
    return number;
}

double factor(const std::string& option)
{
    const size_t separator = option.find('=');
    const std::string key = option.substr(0, separator);
    const std::string value = option.substr(separator + 1);
    return parse_positive(key, value);
}
}

GridPlan::GridPlan(const char* spec)
{
    if (!spec) return;
    // A supplied rule starts with the original unmodified product grid.
    cut = 0.;
    pruned = false;
    bragg_fraction = 1.;
    partition = Partition::legacy;
    const std::string input(spec);
    const size_t split = input.find('x');
    if (split == std::string::npos)
        throw std::invalid_argument("expected RI-RS radial x angular counts");
    const size_t angular_start = split + 1;
    size_t start = input.find(':', angular_start);
    const size_t angular_length = start - angular_start;
    const std::string radial = input.substr(0, split);
    const std::string angular = input.substr(angular_start, angular_length);
    nr = parse_count("radial", radial);
    na = parse_count("angular", angular);
    // Lebedev_laikov_grid asserts on unsupported orders. Validate before
    // allocating any spheres or distributing the work.
    constexpr int supported[] = {
        6, 14, 26, 38, 50, 74, 86, 110, 146, 170, 194, 230, 266, 302, 350, 434,
        590, 770, 974, 1202, 1454, 1730, 2030, 2354, 2702, 3074, 3470, 3890, 4334, 4802, 5294, 5810
    };
    const int* last = supported + sizeof(supported) / sizeof(supported[0]);
    if (!std::binary_search(supported, last, na))
        throw std::invalid_argument("unsupported RI-RS Lebedev order");

    bool radial_set = false;
    bool bands_set = false;
    bool expect_mapping = true;
    bool expect_cut = false;
    while (start != std::string::npos)
    {
        ++start;
        const size_t end = input.find(':', start);
        const size_t length = end - start;
        const std::string option = input.substr(start, length);
        if (option.empty()) throw std::invalid_argument("empty RI-RS grid option");
        if (expect_mapping && (option == "0" || option == "1"))
        {
            map = option == "0" ? cosine : quadratic;
            expect_mapping = false;
            expect_cut = true;
            start = end;
            continue;
        }
        expect_mapping = false;
        const bool threshold = expect_cut && option.find_first_of("0123456789.+-") == 0;
        expect_cut = false;
        if (threshold) cut = parse_number("cut", option);
        else if (option == "pruned" && !pruned) pruned = true;
        else if (option == "smooth" && !smooth_aux && !tail) smooth_aux = true;
        else if (option == "tail" && !tail && !smooth_aux) tail = screened_tail;
        else if (option.find("tail=") == 0 && !tail && !smooth_aux)
        {
            tail = factor(option);
            if (tail <= taper_length) throw std::invalid_argument("screened extent must exceed taper width");
        }
        else if (option.find("scale=") == 0 && !radial_set)
        {
            radial_scale = factor(option);
            radial_set = true;
        }
        else if (option.find("bands=") == 0 && !bands_set)
        {
            band_scale = factor(option);
            bands_set = true;
        }
        else if (option == "equal" && bragg_fraction == 1.) bragg_fraction = 0.;
        else if (option == "half" && bragg_fraction == 1.) bragg_fraction = .5;
        else if (option == "m4" && map == cosine) map = m4;
        else if (option == "mk" && map == cosine) map = mk;
        else if (option == "ssf" && partition == Partition::legacy) partition = Partition::ssf;
        else if (option == "becke2" && partition == Partition::legacy) partition = Partition::becke2;
        else if (option == "becke3" && partition == Partition::legacy) partition = Partition::becke3;
        else throw std::invalid_argument("unknown or conflicting RI-RS grid option " + option);
        start = end;
    }
    if (bragg_fraction != 1. && partition == Partition::legacy)
        throw std::invalid_argument("radius adjustment requires ssf, becke2 or becke3");
    if (radial_set && map < m4)
        throw std::invalid_argument("scale requires m4 or mk");
    if (bands_set && !pruned)
        throw std::invalid_argument("bands requires pruned");
    if (pruned && na != 590 && na != 974 && na != 1202)
        throw std::invalid_argument("pruned RI-RS requires 590, 974 or 1202 angular points");
    const int minimum = pruned ? 110 : na;
    if (nr > INT_MAX / minimum)
        throw std::invalid_argument("RI-RS grid exceeds the sample count limit");
}


LinearConfig::LinearConfig(const char* spec)
{
    if (!spec || std::string(spec) == "0") return;
    enabled = true;
    const std::string options(spec);
    if (options.empty() || options.back() == ':') throw std::invalid_argument("empty linear option");
    std::istringstream stream(options);
    std::set<std::string> keys;
    std::string token;
    while (std::getline(stream, token, ':'))
    {
        const size_t separator = token.find('=');
        const bool grouping = separator == std::string::npos;
        const std::string key = grouping ? "group" : token.substr(0, separator);
        if (!keys.insert(key).second) throw std::invalid_argument("repeated linear option " + key);
        if (grouping)
        {
            if (token == "atom") cluster = false;
            else if (token == "cell" || token == "cluster" || token == "1") cluster = true;
            else throw std::invalid_argument("unknown linear grouping " + token);
            continue;
        }
        const std::string value = token.substr(separator + 1);
        if (key == "rq") rq = parse_positive(key, value);
        else if (key == "ro") ro = parse_positive(key, value);
        else if (key == "ridge") ridge = parse_positive(key, value);
        else if (key == "tol") tol = parse_positive(key, value);
        else if (key == "ftol") force_tol = parse_positive(key, value);
        else if (key == "tail") tail = parse_positive(key, value);
        else if (key == "mix") mix_operator = parse_flag(key, value);
        else if (key == "it") max_iter = parse_count(key, value);
        else throw std::invalid_argument("unknown linear option " + key);
    }
    if (tail <= taper_length) throw std::invalid_argument("screened extent must exceed taper width");
}

RirsConfig::RirsConfig(const std::string& options)
{
    if (options.empty() || options.back() == ',' || options.find_first_of(" \t\n") != std::string::npos)
        throw std::invalid_argument("expected comma-separated RI-RS settings");
    std::istringstream input(options);
    std::set<std::string> keys;
    std::string item;
    while (std::getline(input, item, ','))
    {
        const size_t pos = item.find('=');
        if (pos == std::string::npos || pos + 1 == item.size())
            throw std::invalid_argument("expected name=value in exx_rirs");
        const std::string key = item.substr(0, pos);
        const std::string value = item.substr(pos + 1);
        if (!keys.insert(key).second) throw std::invalid_argument("repeated RI-RS option " + key);
        const char* spec = value.c_str();
        if (key == "alpha") alpha = parse_count(key, value);
        else if (key == "grid_mode")
        {
            if (value != "stock" && value != "atomic")
                throw std::invalid_argument("grid_mode expects stock or atomic");
            atomic_grid = value == "atomic";
        }
        else if (key == "gamma") gamma = parse_positive(key, value);
        else if (key == "grid") grid = GridPlan(spec);
        else if (key == "linear") linear = LinearConfig(spec);
        else if (key == "compact") compact = parse_flag(key, value);
        else if (key == "ks_release") ks_release = parse_flag(key, value);
        else if (key == "g_tol") g_tol = parse_positive(key, value);
        else if (key == "split_gmax") split_gmax = parse_positive(key, value);
        else if (key == "q_reuse") q_reuse = parse_flag(key, value);
        else if (key == "q_group_size")
        {
            if (value != "auto" && value != "all") parse_count(key, value);
            q_group_size = value;
        }
        else throw std::invalid_argument("unknown RI-RS option " + key);
    }
    if (!alpha) throw std::invalid_argument("exx_rirs requires alpha");
    linear_specified = keys.count("linear") != 0;
    if (g_tol >= 1.) throw std::invalid_argument("g_tol must be smaller than one");
    if (gamma && linear.enabled) throw std::invalid_argument("linear does not support gamma splitting");
    if (gamma && grid.smooth_aux) throw std::invalid_argument("gamma requires a tail instead of smooth");
    if (!gamma && split_gmax) throw std::invalid_argument("split_gmax requires gamma");
}

void RirsConfig::validate(bool real_gamma, double omega) const
{
    if (!std::isfinite(omega) || omega < 0.) throw std::invalid_argument("invalid RI-RS screening parameter");
    if (linear.enabled && (!real_gamma || !(omega > 0.)))
        throw std::invalid_argument("linear requires real Gamma screened exchange");
    if (gamma && !(gamma > omega)) throw std::invalid_argument("gamma must be greater than omega");
    if (!gamma && !omega) throw std::invalid_argument("Fock exchange requires gamma splitting");
}

RirsConfig RirsConfig::resolved(bool real_gamma, double omega, int orbitals) const
{
    validate(real_gamma, omega);
    RirsConfig fit = *this;
    if (!linear.enabled && !gamma && !grid.tail && !grid.smooth_aux)
    {
        // Use local domains before a single dense Gram exceeds one GiB.
        constexpr double dense_gram_bytes = 1024. * 1024. * 1024.;
        constexpr double split_screening = 0.45; // inverse bohr
        const double points = double(alpha) * orbitals;
        if (real_gamma && !linear_specified && points * points * sizeof(double) > dense_gram_bytes)
        {
            fit.linear.enabled = true;
            fit.linear.cluster = false;
        }
        // Shorter screening lengths can use the physical kernel directly.
        else if (omega < split_screening)
        {
            fit.gamma = split_screening;
        }
    }
    if (fit.linear.enabled) fit.grid.tail = fit.linear.tail;
    if (!fit.grid.tail) fit.grid.tail = screened_tail;
    return fit;
}

CoulombParam short_range_terms(double gamma)
{
    using Type = Conv_Coulomb_Pot_K::Coulomb_Type;
    std::ostringstream value;
    value<<std::setprecision(17)<<gamma;
    return {{Type::Erfc,{{{"omega",value.str()},{"alpha","1"},{"singularity_correction","limits"}}}}};
}

double gamma_omega(const CoulombParam& settings)
{
    using Type = Conv_Coulomb_Pot_K::Coulomb_Type;
    if (settings.size() != 1 || !settings.count(Type::Erfc) || settings.at(Type::Erfc).size() != 1)
        throw std::invalid_argument("RI-RS Gamma requires exactly one Erfc kernel");
    const std::map<std::string, std::string>& kernel = settings.at(Type::Erfc).front();
    const std::string& correction = kernel.at("singularity_correction");
    if ((correction != "limits" && correction != "massidda" && correction != "carrier") || kernel.count("Rcut"))
        throw std::invalid_argument("RI-RS Gamma requires an untruncated Erfc kernel");
    const std::string& text = kernel.at("omega");
    size_t end = 0;
    const double omega = std::stod(text, &end);
    if (end != text.size() || !std::isfinite(omega) || !(omega > 0.))
        throw std::invalid_argument("RI-RS Gamma requires a finite positive omega");
    return omega;
}
}
