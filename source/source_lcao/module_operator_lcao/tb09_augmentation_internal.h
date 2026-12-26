#ifndef ABACUS_TB09_AUGMENTATION_INTERNAL_H
#define ABACUS_TB09_AUGMENTATION_INTERNAL_H

#include "source_base/module_mixing/mixing_data.h"
#include "tb09_augmentation.h"
#include "tb09_spin_symmetry.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <vector>

namespace hamilt
{
namespace tb09
{
// Density and Hamiltonian containers have separate layouts. Offsets refer only
// to a fixed-geometry, contiguous wrapper; without one, resolve blocks live.
struct BlockPlan
{
    const HContainer<double> *owner = nullptr;
    const double *wrapper = nullptr;
    size_t pairs = 0;
    std::vector<std::vector<std::vector<PairEntry>>> rows;
    void prepare(const HContainer<double> &container, const std::vector<Site> &sites);
};
} // namespace tb09

struct TB09Augmentation::Impl
{
    Charge *charge = nullptr;
    bool transverse = false;
    std::vector<tb09::ElementData> elements;
    std::vector<tb09::Site> sites;
    std::vector<tb09::Tb09SiteOperation> magnetic_group;

    int rank = 0;
    int ranks = 1;
    std::vector<size_t> offsets{0};
    std::vector<double> projection_buffer;
    std::vector<double> packed_site_fields;
    tb09::BlockPlan hamiltonian_blocks;
    tb09::BlockPlan density_blocks;
    tb09::BlockPlan spin_down_blocks;
    std::vector<double> previous_projector_residual;
    Base_Mixing::Mixing_Data collinear_history;
    bool positive_spin_occupations(const std::vector<double> &projected) const;

    // Charge and magnetic residuals use separate response functions.
    // The three Cartesian spin components share one mixing step.
    struct Relaxation
    {
        double previous_step = 0.0;
        double previous_norm = std::numeric_limits<double>::infinity();
        int decreasing = 0;
        double step(
            double input,
            double norm,
            double dot,
            double delta2,
            double old2)
        {
            const bool shrinking = norm > 0.0 && norm < previous_norm && old2 + dot > 0.0;
            decreasing = shrinking ? decreasing + 1 : 0;
            double mixing_step = input;
            if (decreasing >= 3 && input > 0.0 && input < 1.0 && delta2 > std::numeric_limits<double>::epsilon() * old2)
            {
                const double upper = std::min(0.8, 4 * input);
                const double candidate = -previous_step * dot / delta2;
                mixing_step = std::max(input, std::min(upper, candidate));
            }
            previous_step = mixing_step;
            previous_norm = norm;
            return mixing_step;
        }
    };
    std::array<Relaxation, 2> relaxation;
    double integrated_c = std::numeric_limits<double>::quiet_NaN();

    void project_all(const HContainer<double> &density, const HContainer<double> *down);
    void reduce_packed();
    void symmetrize();
    void mix_collinear_step(Charge_Mixing *mixer, int history_before, double beta, double beta_mag);
    void integrate_owned();
    double one_center_gradient() const;
    void scatter_all(HContainer<double> &h, int spin);
    void scatter_all(HContainer<std::complex<double>> &h, int spin);
    template <class T>
    void contribute(HContainer<T> &h, int spin);
};
} // namespace hamilt
#endif
