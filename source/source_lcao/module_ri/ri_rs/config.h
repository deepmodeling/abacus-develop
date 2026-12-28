#ifndef ABACUS_RIRS_CONFIG_H
#define ABACUS_RIRS_CONFIG_H

#include "source_hamilt/module_xc/exx_info_ri.h"
#include <string>

namespace rirs
{
enum class Partition { legacy, ssf, becke2, becke3 };

/// Real-space support in screening lengths, including the final smooth taper.
constexpr double screened_tail = 4.4;
constexpr double taper_length = 0.4;

// Parse one independent quadrature specification. The caller owns the
// resulting rule for all real and reciprocal passes of a calculation.
struct GridPlan
{
    enum Mapping { cosine, quadratic, m4, mk };
    int nr = 48;
    int na = 974;
    int map = cosine;
    double cut = 1.e-12;
    bool pruned = true;
    bool smooth_aux = false;
    double tail = 0.;
    double radial_scale = 1.;
    double band_scale = 1.;
    double bragg_fraction = 0.;
    Partition partition = Partition::becke2;

    GridPlan() = default;
    explicit GridPlan(const char* spec);
};

/// Atomic or clustered subdomains and PCG tolerances for screened exchange.
struct LinearConfig
{
    bool enabled = false;
    bool cluster = true;
    double rq = 18.0;
    double ro = 18.0;
    double ridge = 1e-8;
    double tol = 1e-5;
    double force_tol = 1e-6;
    double tail = 3.8;
    int max_iter = 128;
    bool mix_operator = false;

    explicit LinearConfig(const char* spec);
};

/// Read the broadcast INPUT value once per exchange workspace.
struct RirsConfig
{
    explicit RirsConfig(const std::string& options);
    void validate(bool real_gamma, double omega) const;
    /// Resolve geometry-dependent choices without mutating the parsed INPUT.
    RirsConfig resolved(bool real_gamma, double omega, int orbitals) const;

    GridPlan grid;
    LinearConfig linear{nullptr};
    int alpha = 0;
    bool atomic_grid = false; ///< Optimize one interpolation template per species.
    double gamma = 0.;
    double g_tol = 1.e-10;
    double split_gmax = 0.;
    bool compact = false;
    bool ks_release = false;
    bool q_reuse = true;
    std::string q_group_size = "auto";

  private:
    bool linear_specified = false;
};

CoulombParam short_range_terms(double gamma);
double gamma_omega(const CoulombParam& settings);
} // namespace rirs
#endif
