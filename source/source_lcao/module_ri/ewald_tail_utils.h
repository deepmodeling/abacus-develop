#ifndef EWALD_TAIL_UTILS_H
#define EWALD_TAIL_UTILS_H

// Types and settings of the check of the real-space range of the Ewald sums,
// and small accessors of its statistics. The other functions are declared
// here and defined in ewald_tail_utils.cpp.

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace EwaldVqDetail
{
using TailCell = std::array<int, 3>;

enum class TailMode
{
    Off,
    Warn,
    Enlarge,
    Strict
};

enum class TailDecision
{
    Accept,
    Warn,
    Expand,
    Fail
};

enum class TailBlockCoverage
{
    Common,
    AnalyticCancellation,
    Incomplete
};

struct TailBlockPlan
{
    TailBlockCoverage coverage = TailBlockCoverage::Incomplete;

    bool use_bare_multipole = false;

    bool use_gaussian_multipole = false;
};

struct TailKey
{
    int atom_i = 0;

    int atom_j = 0;

    TailCell cell{0, 0, 0};
};

bool operator==(const TailKey &lhs, const TailKey &rhs);

bool operator<(const TailKey &lhs, const TailKey &rhs);

struct TailTolerances
{
    double abs_tol = 1e-12;
    double rel_tol = 1e-10;
    double sum_rel_tol = 1e-8;
};

/// The check of the real-space range is not controlled by input
/// parameters; its settings are fixed here.
struct TailSettings
{
    /// off: no check. warn: report the size of the tail. enlarge and strict:
    /// enlarge the range until the tail is below the tolerances.
    std::string mode = "warn";
    TailTolerances tolerances;
    int guard_cells = 1;    ///< lattice-cell layers added to the probe shell
    int max_expansions = 3; ///< largest number of enlargements of the range
};

const TailSettings &tail_settings();

struct TailStats
{
    std::size_t production_blocks = 0;
    std::size_t shell_blocks = 0;
    double reference_norm = 0.0;
    double max_norm = 0.0;
    double sum_norm = 0.0;
    double hermitian_residual = 0.0;
    TailKey worst_key{};
    double worst_bare_norm = 0.0;
    double worst_gaussian_norm = 0.0;
    double worst_distance = 0.0;
    bool coverage_complete = true;
};

struct TailSample
{
    TailKey key{};
    double bare_norm = 0.0;
    double gaussian_norm = 0.0;
    double difference_norm = 0.0;
    double distance = 0.0;
};

/// Parses off, warn, enlarge or strict.
TailMode parse_tail_mode(const std::string &mode);
const char *tail_mode_name(const TailMode mode);
const char *tail_decision_name(const TailDecision decision);

bool uses_adaptive_realspace_range(const TailMode mode);

double adaptive_exact_rmesh_times(
    const double requested, const std::vector<double> &lcaos_cutoff, const std::vector<double> &abfs_cutoff);
void validate_odd_period(const TailCell &period);
TailCell expand_odd_period(const TailCell &period, const std::array<bool, 3> &periodic, const int guard_cells);
std::vector<TailCell> make_shell_cells(const TailCell &production_period, const TailCell &probe_period);

bool cell_in_period(const TailCell &cell, const TailCell &period);

double tail_reference_scale(const TailStats &stats);

double relative_tail_max(const TailStats &stats);

double relative_tail_sum(const TailStats &stats);

bool tail_passes(const TailStats &stats, const TailTolerances &tolerances);

std::vector<TailKey> make_shell_keys(
    const std::vector<int> &atoms, const TailCell &production_period, const TailCell &probe_period);

TailKey hermitian_partner(const TailKey &key);

TailKey canonical_hermitian_key(const TailKey &key);

std::uint64_t stable_tail_key_hash(const TailKey &key);

int shell_owner(const TailKey &key, const int mpi_size);

TailDecision decide_tail(const TailStats &stats,
    const TailTolerances &tolerances,
    const TailMode mode,
    const int expansions,
    const int max_expansions);

TailBlockCoverage classify_tail_block(
    const bool has_bare, const bool has_gaussian, const bool far_multipoles_equivalent);

TailBlockPlan plan_tail_block(const bool has_bare,
    const bool has_gaussian,
    const double distance,
    const double bare_support,
    const double gaussian_support);

void accumulate_tail_sample(TailStats &stats, const TailSample &sample);

std::map<int, std::vector<std::pair<int, TailCell>>> group_tail_keys_by_atom(const std::vector<TailKey> &keys);

bool far_multipoles_equivalent(
    const double distance, const double bare_support_radius, const double gaussian_support_radius);
} // namespace EwaldVqDetail

#endif
