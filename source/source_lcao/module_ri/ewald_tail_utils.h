#ifndef EWALD_TAIL_UTILS_H
#define EWALD_TAIL_UTILS_H

// Types and settings of the check of the real-space range of the Ewald sums,
// and small accessors of its statistics. The other functions are declared
// here and defined in ewald_tail_utils.cpp.

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <string>
#include <tuple>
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



inline bool operator==(const TailKey& lhs, const TailKey& rhs)

{

    return lhs.atom_i == rhs.atom_i && lhs.atom_j == rhs.atom_j && lhs.cell == rhs.cell;

}



inline bool operator<(const TailKey& lhs, const TailKey& rhs)

{

    return std::tie(lhs.atom_i, lhs.atom_j, lhs.cell)

           < std::tie(rhs.atom_i, rhs.atom_j, rhs.cell);

}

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
    int guard_cells = 1;         ///< lattice-cell layers added to the probe shell
    int max_expansions = 3;      ///< largest number of enlargements of the range
};

inline const TailSettings& tail_settings()
{
    static const TailSettings settings;
    return settings;
}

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
TailMode parse_tail_mode(const std::string& mode);
const char* tail_mode_name(const TailMode mode);
const char* tail_decision_name(const TailDecision decision);

inline bool uses_adaptive_realspace_range(const TailMode mode)
{
    return mode == TailMode::Enlarge || mode == TailMode::Strict;
}

double adaptive_exact_rmesh_times(const double requested,
                                         const std::vector<double>& lcaos_cutoff,
                                         const std::vector<double>& abfs_cutoff);
void validate_odd_period(const TailCell& period);
TailCell expand_odd_period(const TailCell& period,
                                  const std::array<bool, 3>& periodic,
                                  const int guard_cells);
std::vector<TailCell> make_shell_cells(const TailCell& production_period,
                                              const TailCell& probe_period);

bool cell_in_period(const TailCell& cell, const TailCell& period);

inline double tail_reference_scale(const TailStats& stats)
{
    return std::max(stats.reference_norm, std::numeric_limits<double>::min());
}

inline double relative_tail_max(const TailStats& stats)
{
    return stats.max_norm / tail_reference_scale(stats);
}

inline double relative_tail_sum(const TailStats& stats)
{
    return stats.sum_norm / tail_reference_scale(stats);
}

inline bool tail_passes(const TailStats& stats, const TailTolerances& tolerances)
{
    if (!stats.coverage_complete) return false;
    const double reference = tail_reference_scale(stats);
    return stats.max_norm <= tolerances.abs_tol + tolerances.rel_tol * reference
           && stats.sum_norm <= tolerances.sum_rel_tol * reference
           && stats.hermitian_residual <= tolerances.abs_tol + tolerances.rel_tol * reference;
}

std::vector<TailKey> make_shell_keys(const std::vector<int>& atoms,
                                            const TailCell& production_period,
                                            const TailCell& probe_period);

TailKey hermitian_partner(const TailKey& key);

TailKey canonical_hermitian_key(const TailKey& key);

std::uint64_t stable_tail_key_hash(const TailKey& key);

int shell_owner(const TailKey& key, const int mpi_size);

TailDecision decide_tail(const TailStats& stats,
                                const TailTolerances& tolerances,
                                const TailMode mode,
                                const int expansions,
                                const int max_expansions);

TailBlockCoverage classify_tail_block(const bool has_bare,
                                              const bool has_gaussian,
                                              const bool far_multipoles_equivalent);

TailBlockPlan plan_tail_block(const bool has_bare,
                                     const bool has_gaussian,
                                     const double distance,
                                     const double bare_support,
                                     const double gaussian_support);

void accumulate_tail_sample(TailStats& stats, const TailSample& sample);

std::map<int, std::vector<std::pair<int, TailCell>>>
group_tail_keys_by_atom(const std::vector<TailKey>& keys);

bool far_multipoles_equivalent(const double distance,
                                      const double bare_support_radius,
                                      const double gaussian_support_radius);
} // namespace EwaldVqDetail

#endif
