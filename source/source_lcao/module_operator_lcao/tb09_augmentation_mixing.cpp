#include "tb09_augmentation_internal.h"
#include "tb09_blas_matrix.h"
#include "tb09_spin_symmetry.h"

#include "source_base/constants.h"
#include "source_base/module_math/math_integral.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/parallel_common.h"
#include "source_base/tool_quit.h"
#include "source_base/ylm.h"
#include "source_cell/module_symmetry/symm_rot_spin.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_mix.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>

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
    impl_->symmetrize();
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
    if (use_history && impl_->rank == 0)
    {
        beta = impl_->relaxation[0].step(mixing, norm[0], dot[0], delta2[0], old2[0]);
        beta_m = impl_->relaxation[1].step(magnetic_mixing, norm[1], dot[1], delta2[1], old2[1]);
    }
#ifdef __MPI
    Parallel_Common::bcast_double(residual);
    if (use_history)
    {
        Parallel_Common::bcast_double(beta);
        Parallel_Common::bcast_double(beta_m);
    }
#endif
    if (impl_->rank == 0 && nspin > 1)
    {
        std::cout << " TB09 projected residual charge " << norm[0] << " spin " << norm[1] << " mixing " << beta << ' '
                  << beta_m << '\n';
    }
    impl_->charge->tb09_projector_residual = residual;
    if (beta == 0.0 && beta_m == 0.0)
    {
        return; // The shared charge history will be applied after grid mixing.
    }
    if (nspin == 2)
    {
        impl_->mix_collinear_step(nullptr, 0, beta, beta_m);
        return;
    }
    for (size_t a = 0; a < impl_->sites.size(); ++a)
    {
        std::vector<double> &occ = impl_->sites[a].occupation;
        const size_t plane = occ.size() / nspin;
        const double *r = previous.data() + impl_->offsets[a];
        for (size_t k = 0; k < occ.size(); ++k)
        {
            const double step = k < plane ? beta : beta_m;
            occ[k] += step * r[k];
        }
    }
    impl_->charge->tb09_one_center_gradient = impl_->one_center_gradient();
}

void TB09Augmentation::mix_collinear_density(Charge_Mixing &charge_mixer, int history_before)
{
    const MixingConfig &config = charge_mixer.get_mixing_config();
    impl_->mix_collinear_step(&charge_mixer, history_before, config.mixing_beta, config.mixing_beta_mag);
}

// Plain and history mixing share the same positivity check and rank-zero decision.
void TB09Augmentation::Impl::mix_collinear_step(
    Charge_Mixing *charge_mixer, int history_before, double charge_beta, double spin_beta)
{
    std::string mixing_error;
    if (rank == 0)
    {
        try
        {
            const int step = charge_mixer ? charge_mixer->charge_history_length() : 0;
            if (!charge_mixer || step != history_before)
            {
                const int size = static_cast<int>(packed_site_fields.size());
                // Save a convex spin-density step in case extrapolation leaves
                // the cone of physical density matrices.
                std::vector<double> feasible(size);
                const double beta = std::max(0.0, std::min({1.0, charge_beta, spin_beta}));
                for (size_t a = 0; a < sites.size(); ++a)
                {
                    const std::vector<double> &input = sites[a].occupation;
                    const size_t plane = input.size() / 2;
                    const size_t offset = offsets[a];
                    for (size_t k = 0; k < plane; ++k)
                    {
                        const double q = previous_projector_residual[offset + k];
                        const double m = previous_projector_residual[offset + plane + k];
                        const double charge_step = charge_beta * q;
                        const double spin_step = spin_beta * m;
                        packed_site_fields[offset + k] = input[k] + charge_step + spin_step;
                        packed_site_fields[offset + plane + k] = input[plane + k] + charge_step - spin_step;
                        feasible[offset + k] = input[k] + beta * (q + m);
                        feasible[offset + plane + k] = input[plane + k] + beta * (q - m);
                    }
                }
                if (charge_mixer)
                {
                    Base_Mixing::Mixing_Data &history = collinear_history;
                    Base_Mixing::Mixing &mixer = *charge_mixer->get_mixing();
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
                    history.push(packed_site_fields.data());
                    mixer.mix_data(history, packed_site_fields.data());
                }
                if (!positive_spin_occupations(packed_site_fields))
                {
                    if (!positive_spin_occupations(feasible))
                    {
                        throw std::runtime_error("Projected input and output have no physical linear mixing step.");
                    }
                    double fraction = 1.0;
                    while (!positive_spin_occupations(packed_site_fields) && fraction > 1e-12)
                    {
                        fraction *= 0.5;
                        for (int k = 0; k < size; ++k)
                        {
                            packed_site_fields[k] = 0.5 * (packed_site_fields[k] + feasible[k]);
                        }
                    }
                    if (!positive_spin_occupations(packed_site_fields))
                    {
                        packed_site_fields = feasible;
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
    const int packed_size = static_cast<int>(packed_site_fields.size());
    Parallel_Common::bcast_double(packed_site_fields.data(), packed_size);
#endif
    for (size_t a = 0; a < sites.size(); ++a)
    {
        std::copy(
            packed_site_fields.begin() + offsets[a],
            packed_site_fields.begin() + offsets[a + 1], sites[a].occupation.begin());
    }
    charge->tb09_one_center_gradient = one_center_gradient();
}

namespace tb09
{
namespace
{
using Vec = ModuleBase::Vector3<double>;
// Active spatial rotation on V4 real harmonics: Y(R*u)=T(R)Y(u).
// A Gauss/product rule exactly integrates the products of two harmonics up to lmax.
std::vector<double> projector_rotation(const ElementData &element, const ModuleBase::Matrix3 &spatial)
{
    const int lmax = *std::max_element(element.l.begin(), element.l.end());
    const int ntheta = std::max(4, lmax + 2);
    const int nphi = 4 * ntheta;
    std::vector<double> z(ntheta);
    std::vector<double> w(ntheta);
    std::vector<double> harmonics;
    std::vector<double> rotated_harmonics;
    ModuleBase::Integral::Gauss_Legendre_grid_and_weight(ntheta, z.data(), w.data());
    const int projector_count = element.nproj;
    std::vector<double> transform(projector_count * projector_count, 0.0);
    for (int i = 0; i < ntheta; ++i)
    {
        for (int j = 0; j < nphi; ++j)
        {
            const double azimuth = ModuleBase::TWO_PI * j / nphi;
            const double s = std::sqrt(1. - z[i] * z[i]);
            const Vec u(s * std::cos(azimuth), s * std::sin(azimuth), z[i]);
            const Vec v = u * spatial;
            ModuleBase::Ylm::rl_sph_harm(lmax, u.x, u.y, u.z, harmonics);
            ModuleBase::Ylm::rl_sph_harm(lmax, v.x, v.y, v.z, rotated_harmonics);
            int start = 0;
            for (int l : element.l)
            {
                const int dim = 2 * l + 1;
                for (int m = 0; m < dim; ++m)
                {
                    for (int n = 0; n < dim; ++n)
                    {
                        transform[(start + m) * projector_count + start + n] +=
                            (w[i] * ModuleBase::TWO_PI / nphi) * rotated_harmonics[l * l + m] * harmonics[l * l + n];
                    }
                }
                start += dim;
            }
        }
    }
    std::vector<double> orthogonality_check(projector_count * projector_count);
    multiply(
        'N', 'T', projector_count, projector_count, projector_count, transform.data(), projector_count,
        transform.data(), projector_count, 0.0, orthogonality_check.data());
    for (int i = 0; i < projector_count; ++i)
    {
        for (int j = 0; j < projector_count; ++j)
        {
            if (std::abs(orthogonality_check[i * projector_count + j] - double(i == j)) > 2.e-8)
            {
                throw std::runtime_error("Nonorthogonal real-harmonic symmetry transformation");
            }
        }
    }
    return transform;
}

} // namespace

std::vector<Tb09SiteOperation> tb09_magnetic_operations(
    const UnitCell &cell, const std::vector<ElementData> &elements, int nspin)
{
    const ModuleSymmetry::Symmetry &sym = cell.symm;
    const int operation_count = sym.nrotk + (nspin == 4 && sym.magnetic_nspin4 ? sym.nrotk_anti : 0);
    if (operation_count < 1)
    {
        throw std::runtime_error("Empty onsite magnetic symmetry group");
    }
    std::vector<Tb09SiteOperation> operations;
    for (int g = 0; g < operation_count; ++g)
    {
        const bool antiunitary = g >= sym.nrotk;
        const ModuleBase::Matrix3 &lattice_rotation = antiunitary ? sym.gmatrix_anti[g - sym.nrotk] : sym.gmatrix[g];
        ModuleBase::Matrix3 cartesian_rotation = cell.latvec.Inverse() * lattice_rotation * cell.latvec;
        // A rounded lattice can pass the space-group tolerance with a small
        // metric defect. Harmonics and axial spins require an orthogonal map.
        const ModuleBase::Matrix3 rotation_metric = cartesian_rotation * cartesian_rotation.Transpose();
        const double defect = std::max(
            {std::abs(rotation_metric.e11 - 1.), std::abs(rotation_metric.e22 - 1.), std::abs(rotation_metric.e33 - 1.),
                std::abs(rotation_metric.e12), std::abs(rotation_metric.e13), std::abs(rotation_metric.e23)});
        if (defect > std::max(1.e-12, 10. * sym.epsilon))
        {
            throw std::runtime_error("Lattice rotation exceeds the detected space-group tolerance");
        }
        for (int step = 0; step < 3; ++step)
        {
            cartesian_rotation = (cartesian_rotation + cartesian_rotation.Inverse().Transpose()) * 0.5;
        }
        Tb09SiteOperation operation;
        operation.spin[0][0] = 1.;
        if (nspin == 2)
        {
            // The collinear magnetic group preserves the initial signed sublattices.
            // Without SOC, each spin channel is a spatial scalar on that group.
            operation.spin[1][1] = 1.;
        }
        else
        {
            const ModuleBase::Matrix3 axial = ModuleSymmetry::SpinRotation::spin_so3(cartesian_rotation);
            for (int j = 0; j < 3; ++j)
            {
                Vec e;
                e[j] = 1.;
                const Vec direction = (axial * e) * (antiunitary ? -1. : 1.);
                for (int i = 0; i < 3; ++i)
                {
                    operation.spin[i + 1][j + 1] = direction[i];
                }
            }
        }
        for (int i = 0; i < cell.nat; ++i)
        {
            const int mapped_atom =
                antiunitary ? sym.get_rotated_atom_anti(g - sym.nrotk, i) : sym.get_rotated_atom(g, i);
            if (mapped_atom < 0 || mapped_atom >= cell.nat || cell.iat2it[i] != cell.iat2it[mapped_atom])
            {
                throw std::runtime_error("Invalid atom map in the onsite magnetic symmetry group");
            }
            operation.target.push_back(mapped_atom);
        }
        for (const ElementData &element : elements)
        {
            operation.orbital.push_back(projector_rotation(element, cartesian_rotation));
        }
        operations.push_back(std::move(operation));
    }
    return operations;
}

// Use the same orbital and spin representation for densities and potentials.
void symmetrize_site_fields(
    const std::vector<Tb09SiteOperation> &group,
    const std::vector<Site> &sites,
    const std::vector<ElementData> &elements,
    const std::vector<size_t> &offsets,
    int nspin,
    std::vector<double> &field)
{
    if (group.empty())
    {
        return;
    }
    std::vector<double> symmetrized_field(field.size(), 0.);
    std::vector<double> left_product;
    std::vector<double> rotated;
    for (const Tb09SiteOperation &operation : group)
    {
        for (size_t atom = 0; atom < sites.size(); ++atom)
        {
            const int type = sites[atom].type;
            const int projector_count = elements[type].nproj;
            const size_t count = projector_count * projector_count;
            left_product.resize(count);
            rotated.resize(count);
            const std::vector<double> &orbital_rotation = operation.orbital[type];
            double *target = symmetrized_field.data() + offsets[operation.target[atom]];
            for (int s = 0; s < nspin; ++s)
            {
                multiply(
                    'N', 'N', projector_count, projector_count, projector_count, orbital_rotation.data(),
                    projector_count, field.data() + offsets[atom] + s * count, projector_count, 0.,
                    left_product.data());
                multiply(
                    'N', 'T', projector_count, projector_count, projector_count, left_product.data(), projector_count,
                    orbital_rotation.data(), projector_count, 0., rotated.data());
                for (int d = 0; d < nspin; ++d)
                {
                    const double factor = operation.spin[d][s] / group.size();
                    if (factor == 0.)
                    {
                        continue;
                    }
                    for (size_t k = 0; k < count; ++k)
                    {
                        target[d * count + k] += factor * rotated[k];
                    }
                }
            }
        }
    }
    field.swap(symmetrized_field);
}
} // namespace tb09

} // namespace hamilt
