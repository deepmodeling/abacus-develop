#include "tb09_augmentation_internal.h"

#include "source_base/module_external/lapack_connector.h"
#include "source_base/parallel_common.h"
#include "source_base/tool_quit.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_mix.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace hamilt
{
using tb09::Site;

bool TB09Augmentation::Impl::positive_spin_occupations(const std::vector<double> &projected) const
{
    // For an occupied density operator each B^T D_spin B is positive
    // semidefinite, including linearly dependent local projectors.
    std::vector<double> block;
    for (size_t a = 0; a < sites.size(); ++a)
    {
        const int n = elements[sites[a].type].nproj;
        for (int s = 0; s < 2; ++s)
        {
            const std::vector<double>::const_iterator first = projected.begin() + offsets[a] + s * n * n;
            block.assign(first, first + n * n);
            double scale = 1.0;
            for (double x : block)
            {
                if (!std::isfinite(x))
                {
                    return false;
                }
                scale = std::max(scale, std::abs(x));
            }
            const double tol = 64.0 * n * std::numeric_limits<double>::epsilon() * scale;
            for (int i = 0; i < n; ++i)
            {
                block[i * n + i] += tol;
            }
            int info = 0;
            dpotrf_("L", &n, block.data(), &n, &info);
            if (info != 0)
            {
                return false;
            }
        }
    }
    return true;
}

void TB09Augmentation::update_density(
    const HContainer<double> &density,
    const HContainer<double> *down,
    double mixing,
    double magnetic_mixing,
    bool use_history)
{
    if (impl_->sites.empty())
    {
        return;
    }
    impl_->integrated_c = std::numeric_limits<double>::quiet_NaN();
    impl_->project_all(density, down);
    impl_->reduce_packed();
    const int nspin = impl_->charge->nspin;
    tb09::symmetrize_site_fields(
        impl_->magnetic_group, impl_->sites, impl_->elements, impl_->offsets, nspin, impl_->packed_site_fields);
    std::vector<double> &previous = impl_->previous_projector_residual;
    if (previous.empty())
    {
        previous.assign(impl_->packed_site_fields.size(), 0.0);
    }
    std::array<double, 2> norm{};
    std::array<double, 2> dot{};
    std::array<double, 2> delta2{};
    std::array<double, 2> old2{};
    double residual = 0.0;
    for (size_t a = 0; a < impl_->sites.size(); ++a)
    {
        Site &site = impl_->sites[a];
        const int np = impl_->elements[site.type].nproj;
        const int plane = np * np;
        double *next = impl_->packed_site_fields.data() + impl_->offsets[a];
        for (int s = 0; s < nspin; ++s)
        {
            for (int p = 0; p < np; ++p)
            {
                for (int q = 0; q < p; ++q)
                {
                    double &pq = next[s * plane + p * np + q];
                    double &qp = next[s * plane + q * np + p];
                    pq = qp = 0.5 * (pq + qp);
                }
            }
        }
        if (site.occupation.empty())
        {
            site.occupation.assign(next, next + nspin * plane);
        }
        for (int k = 0; k < plane; ++k)
        {
            std::array<double, 4> r{};
            for (int s = 0; s < nspin; ++s)
            {
                r[s] = next[s * plane + k] - site.occupation[s * plane + k];
                residual = std::max(residual, std::abs(r[s]));
            }
            if (nspin == 2)
            {
                const double up = r[0];
                r[0] = 0.5 * (up + r[1]);
                r[1] = up - r[0];
            }
            norm[0] = std::max(norm[0], std::abs(r[0]));
            const double spin_norm = std::sqrt(r[1] * r[1] + r[2] * r[2] + r[3] * r[3]);
            norm[1] = std::max(norm[1], spin_norm);
            for (int s = 0; s < nspin; ++s)
            {
                const int group = s == 0 ? 0 : 1;
                double &old = previous[impl_->offsets[a] + s * plane + k];
                const double change = r[s] - old;
                dot[group] += old * change;
                delta2[group] += change * change;
                old2[group] += old * old;
                old = r[s];
            }
        }
    }
    double beta = mixing;
    double beta_m = magnetic_mixing;
    if (use_history)
    {
        beta = impl_->relaxation[0].step(mixing, norm[0], dot[0], delta2[0], old2[0]);
        beta_m = impl_->relaxation[1].step(magnetic_mixing, norm[1], dot[1], delta2[1], old2[1]);
    }
    for (size_t a = 0; a < impl_->sites.size(); ++a)
    {
        std::vector<double> &occ = impl_->sites[a].occupation;
        const size_t plane = occ.size() / nspin;
        const double *r = previous.data() + impl_->offsets[a];
        for (size_t k = 0; k < plane; ++k)
        {
            if (nspin == 2)
            {
                occ[k] += beta * r[k] + beta_m * r[plane + k];
                occ[plane + k] += beta * r[k] - beta_m * r[plane + k];
            }
            else
            {
                occ[k] += beta * r[k];
                for (int s = 1; s < nspin; ++s)
                {
                    occ[s * plane + k] += beta_m * r[s * plane + k];
                }
            }
        }
    }
    if (impl_->rank == 0 && nspin > 1)
    {
        std::cout << " TB09 projected residual charge " << norm[0] << " spin " << norm[1] << " mixing " << beta << ' '
                  << beta_m << '\n';
    }
    impl_->charge->tb09_projector_residual = residual;
    if (beta != 0.0 || beta_m != 0.0)
    {
        impl_->charge->tb09_one_center_gradient = impl_->one_center_gradient();
    }
}

void TB09Augmentation::mix_collinear_density(Charge_Mixing &charge_mixer, int history_before)
{
    // packed_site_fields still contains the unmixed output of project_all. Use the actual
    // charge mixer's affine weights before the new local potential is built.
    Impl &state = *impl_;
    std::string mixing_error;
    if (state.rank == 0)
    {
        try
        {
            const int step = charge_mixer.charge_history_length();
            if (step != history_before)
            {
                Base_Mixing::Mixing_Data &history = state.collinear_history;
                const MixingConfig &config = charge_mixer.get_mixing_config();
                Base_Mixing::Mixing &mixer = *charge_mixer.get_mixing();
                const int size = static_cast<int>(state.packed_site_fields.size());
                if (!history.data)
                {
                    mixer.init_mixing_data(history, size, sizeof(double));
                }
                if (step == 1)
                {
                    history.reset();
                }
                if (history.ndim_history + 1 != step)
                {
                    throw std::runtime_error("Charge and projector histories are out of sync.");
                }
                // Save a convex spin-density step in case extrapolation leaves
                // the cone of physical density matrices.
                std::vector<double> feasible(size);
                const double beta = std::max(0.0, std::min({1.0, config.mixing_beta, config.mixing_beta_mag}));
                for (size_t a = 0; a < state.sites.size(); ++a)
                {
                    const std::vector<double> &input = state.sites[a].occupation;
                    const size_t plane = input.size() / 2;
                    const size_t offset = state.offsets[a];
                    for (size_t k = 0; k < plane; ++k)
                    {
                        const double q = state.previous_projector_residual[offset + k];
                        const double m = state.previous_projector_residual[offset + plane + k];
                        const double charge_step = config.mixing_beta * q;
                        const double spin_step = config.mixing_beta_mag * m;
                        state.packed_site_fields[offset + k] = input[k] + charge_step + spin_step;
                        state.packed_site_fields[offset + plane + k] = input[plane + k] + charge_step - spin_step;
                        feasible[offset + k] = input[k] + beta * (q + m);
                        feasible[offset + plane + k] = input[plane + k] + beta * (q - m);
                    }
                }
                history.push(state.packed_site_fields.data());
                mixer.mix_data(history, state.packed_site_fields.data());
                if (!state.positive_spin_occupations(state.packed_site_fields))
                {
                    if (!state.positive_spin_occupations(feasible))
                    {
                        throw std::runtime_error("Projected input and output have no physical linear mixing step.");
                    }
                    double fraction = 1.0;
                    while (!state.positive_spin_occupations(state.packed_site_fields) && fraction > 1e-12)
                    {
                        fraction *= 0.5;
                        for (int k = 0; k < size; ++k)
                        {
                            state.packed_site_fields[k] = 0.5 * (state.packed_site_fields[k] + feasible[k]);
                        }
                    }
                    if (!state.positive_spin_occupations(state.packed_site_fields))
                    {
                        state.packed_site_fields = feasible;
                    }
                    std::cout << " TB09 onsite density positivity line search, fraction " << fraction << '\n';
                }
                if (step == 1)
                {
                    std::cout << " TB09 collinear onsite occupations share charge-mixing history.\n";
                }
            }
        }
        catch (const std::exception &error)
        {
            mixing_error = error.what();
        }
    }
#ifdef __MPI
    // All ranks must learn of a root-side failure before the data broadcast.
    Parallel_Common::bcast_string(mixing_error);
#endif
    if (!mixing_error.empty())
    {
        ModuleBase::WARNING_QUIT("TB09 collinear mixing", mixing_error);
        return;
    }
#ifdef __MPI
    const int packed_size = static_cast<int>(state.packed_site_fields.size());
    Parallel_Common::bcast_double(state.packed_site_fields.data(), packed_size);
#endif
    for (size_t a = 0; a < state.sites.size(); ++a)
    {
        std::copy(
            state.packed_site_fields.begin() + state.offsets[a],
            state.packed_site_fields.begin() + state.offsets[a + 1], state.sites[a].occupation.begin());
    }
    state.charge->tb09_one_center_gradient = state.one_center_gradient();
}

} // namespace hamilt
