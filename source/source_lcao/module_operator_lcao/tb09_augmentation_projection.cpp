#include "tb09_augmentation_internal.h"
#include "tb09_blas_matrix.h"

#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_estate/module_charge/charge.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace hamilt
{
void tb09::BlockPlan::prepare(const HContainer<double> &container, const std::vector<Site> &sites)
{
    if (owner == &container && wrapper == container.get_wrapper() && pairs == container.size_atom_pairs() &&
        wrapper != nullptr)
    {
        return;
    }
    owner = &container;
    wrapper = container.get_wrapper();
    pairs = container.size_atom_pairs();
    rows.clear();
    rows.resize(sites.size());
    for (size_t a = 0; a < sites.size(); ++a)
    {
        const std::vector<Neighbor> &neighbors = sites[a].neighbors;
        rows[a].resize(neighbors.size());
        for (size_t i = 0; i < neighbors.size(); ++i)
        {
            if (neighbors[i].row.empty())
            {
                continue;
            }
            for (size_t j = 0; j < neighbors.size(); ++j)
            {
                if (neighbors[j].col.empty())
                {
                    continue;
                }
                const ModuleBase::Vector3<int> translation = neighbors[j].cell - neighbors[i].cell;
                const BaseMatrix<double> *matrix_block =
                    container.find_matrix(neighbors[i].atom, neighbors[j].atom, translation);
                if (matrix_block == nullptr)
                {
                    continue;
                }
                const std::ptrdiff_t block_offset = wrapper ? matrix_block->get_pointer() - wrapper : 0;
                rows[a][i].push_back({j, block_offset});
            }
        }
    }
}

namespace
{
using tb09::multiply;
using tb09::Neighbor;
using tb09::PairEntry;
using tb09::Site;

void project_density(
    const HContainer<double> &density,
    const Site &site,
    int np,
    const std::vector<std::vector<PairEntry>> &pairs_by_row,
    double *projected_density,
    std::vector<double> &density_times_projectors)
{
    for (size_t i = 0; i < pairs_by_row.size(); ++i)
    {
        if (pairs_by_row[i].empty())
        {
            continue;
        }
        const Neighbor &row = site.neighbors[i];
        const int nr = row.row.size() / np;
        density_times_projectors.assign(nr * np, 0.0);
        for (const PairEntry &pair_entry : pairs_by_row[i])
        {
            const Neighbor &col = site.neighbors[pair_entry.col];
            const ModuleBase::Vector3<int> translation = col.cell - row.cell;
            const double *base = density.get_wrapper();
            const double *density_block =
                base ? base + pair_entry.offset : density.find_matrix(row.atom, col.atom, translation)->get_pointer();
            const int nc = col.col.size() / np;
            multiply('N', 'N', nr, np, nc, density_block, nc, col.col.data(), np, 1.0, density_times_projectors.data());
        }
        multiply('T', 'N', np, np, nr, row.row.data(), np, density_times_projectors.data(), np, 1.0, projected_density);
    }
}

void add_projector_matrix(
    const Site &site,
    const double *correction,
    int np,
    HContainer<double> &h,
    const std::vector<std::vector<PairEntry>> &pairs_by_row,
    std::vector<double> &projectors_times_correction)
{
    for (size_t i = 0; i < pairs_by_row.size(); ++i)
    {
        if (pairs_by_row[i].empty())
        {
            continue;
        }
        const Neighbor &row = site.neighbors[i];
        const int nr = row.row.size() / np;
        projectors_times_correction.resize(nr * np);
        multiply('N', 'N', nr, np, np, row.row.data(), np, correction, np, 0.0, projectors_times_correction.data());
        for (const PairEntry &pair_entry : pairs_by_row[i])
        {
            const Neighbor &col = site.neighbors[pair_entry.col];
            const ModuleBase::Vector3<int> translation = col.cell - row.cell;
            double *base = h.get_wrapper();
            double *hamiltonian_block =
                base ? base + pair_entry.offset : h.find_matrix(row.atom, col.atom, translation)->get_pointer();
            const int nc = col.col.size() / np;
            multiply(
                'N', 'T', nr, nc, np, projectors_times_correction.data(), np, col.col.data(), np, 1.0,
                hamiltonian_block);
        }
    }
}
} // namespace

using tb09::ElementData;

void TB09Augmentation::Impl::project_all(const HContainer<double> &density, const HContainer<double> *down)
{
    ModuleBase::timer::start("TB09Aug", "project_all");
    density_blocks.prepare(density, sites);
    if (charge->nspin == 2 && !down)
    {
        throw std::runtime_error("Missing spin-down density matrix");
    }
    if (down)
    {
        spin_down_blocks.prepare(*down, sites);
    }
    packed_site_fields.assign(offsets.back(), 0.0);
    for (size_t a = 0; a < sites.size(); ++a)
    {
        const Site &site = sites[a];
        const int np = elements[site.type].nproj;
        double *destination = packed_site_fields.data() + offsets[a];
        if (charge->nspin == 4)
        {
            tb09::project_pauli(density, site.neighbors, np, density_blocks.rows[a], destination, projection_buffer);
            // Match the spin components kept by the grid for collinear-density SOC.
            if (!transverse)
            {
                std::fill(destination + np * np, destination + 3 * np * np, 0.0);
            }
        }
        else
        {
            project_density(density, site, np, density_blocks.rows[a], destination, projection_buffer);
            if (down)
            {
                project_density(*down, site, np, spin_down_blocks.rows[a], destination + np * np, projection_buffer);
            }
        }
    }
    ModuleBase::timer::end("TB09Aug", "project_all");
}

void TB09Augmentation::Impl::reduce_packed()
{
    ModuleBase::timer::start("TB09Aug", "reduce_packed");
    const int count = static_cast<int>(packed_site_fields.size());
    Parallel_Reduce::reduce_all(packed_site_fields.data(), count);
    ModuleBase::timer::end("TB09Aug", "reduce_packed");
}

void TB09Augmentation::Impl::integrate_owned()
{
    ModuleBase::timer::start("TB09Aug", "integrate_owned");
#ifdef __LIBXC
    std::vector<double> matrix;
    for (size_t a = rank; a < sites.size(); a += ranks)
    {
        const Site &site = sites[a];
        const ElementData &element = elements[site.type];
        matrix.assign(charge->nspin * element.nproj * element.nproj, 0.0);
        try
        {
            tb09::add_sphere_correction(
                element.spheres[0], element.spheres[1], site.occupation, element.nproj, charge->nspin,
                charge->tb09_applied_c, matrix);
            std::copy(matrix.begin(), matrix.end(), packed_site_fields.begin() + offsets[a]);
        }
        catch (const std::exception &err)
        {
            std::cerr << "TB09 sphere " << a << ": " << err.what() << std::endl;
            packed_site_fields[offsets[a]] = std::numeric_limits<double>::quiet_NaN();
        }
    }
#endif
    ModuleBase::timer::end("TB09Aug", "integrate_owned");
}

double TB09Augmentation::Impl::one_center_gradient() const
{
    double integral = 0.0;
#ifdef __LIBXC
    // Each site's occupation has already been summed over all MPI ranks.
    for (size_t a = rank; a < sites.size(); a += ranks)
    {
        const Site &site = sites[a];
        const ElementData &element = elements[site.type];
        const int plane = element.nproj * element.nproj;
        std::vector<double> total(site.occupation.begin(), site.occupation.begin() + plane);
        if (charge->nspin == 2)
        {
            for (int k = 0; k < plane; ++k)
            {
                total[k] += site.occupation[plane + k];
            }
        }
        // In the four-component representation the first plane is already the charge.
        integral += tb09::sphere_gradient_correction(element.spheres[0], element.spheres[1], total, element.nproj);
    }
    Parallel_Reduce::reduce_all(integral);
#endif
    return integral;
}

void TB09Augmentation::Impl::scatter_all(HContainer<double> &h, int spin)
{
    ModuleBase::timer::start("TB09Aug", "scatter_all");
    hamiltonian_blocks.prepare(h, sites);
    for (size_t a = 0; a < sites.size(); ++a)
    {
        const Site &site = sites[a];
        const int np = elements[site.type].nproj;
        add_projector_matrix(
            site, packed_site_fields.data() + offsets[a] + spin * np * np, np, h, hamiltonian_blocks.rows[a],
            projection_buffer);
    }
    ModuleBase::timer::end("TB09Aug", "scatter_all");
}

void TB09Augmentation::Impl::scatter_all(HContainer<std::complex<double>> &h, int)
{
    for (size_t a = 0; a < sites.size(); ++a)
    {
        const Site &site = sites[a];
        const double *correction = packed_site_fields.data() + offsets[a];
        const int np = elements[site.type].nproj;
        tb09::add_spinor_matrix(site.neighbors, correction, np, h);
    }
}

template <class T>
void TB09Augmentation::Impl::contribute(HContainer<T> &h, int spin)
{
    if (sites.empty())
    {
        return;
    }
    // packed_site_fields holds both collinear spin Hamiltonians until project_all
    // overwrites it on the next occupation update. The c check also covers
    // rebuilding the potential at fixed occupations.
    if (charge->nspin != 2 || integrated_c != charge->tb09_applied_c)
    {
        packed_site_fields.assign(offsets.back(), 0.0);
        integrate_owned();
        reduce_packed();
        if (!std::all_of(
                packed_site_fields.begin(), packed_site_fields.end(), [](double x) { return std::isfinite(x); }))
        {
            throw std::runtime_error("Nonfinite TB09 sphere correction");
        }
        tb09::symmetrize_site_fields(magnetic_group, sites, elements, offsets, charge->nspin, packed_site_fields);
        integrated_c = charge->tb09_applied_c;
    }
    scatter_all(h, spin);
}

void TB09Augmentation::contribute(HContainer<double> &hamiltonian, int spin) const
{
    try
    {
        impl_->contribute(hamiltonian, spin);
    }
    catch (const std::exception &error)
    {
        ModuleBase::WARNING_QUIT("TB09Augmentation", error.what());
    }
}

void TB09Augmentation::contribute(HContainer<std::complex<double>> &hamiltonian, int spin) const
{
    try
    {
        impl_->contribute(hamiltonian, spin);
    }
    catch (const std::exception &error)
    {
        ModuleBase::WARNING_QUIT("TB09Augmentation", error.what());
    }
}
} // namespace hamilt
