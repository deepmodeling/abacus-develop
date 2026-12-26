#include "tb09_augmentation_internal.h"
#include "tb09_blas_matrix.h"
#include "tb09_radial_data.h"

#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/charge.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_io/module_parameter/tb09_augmentation_mode.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <utility>

namespace hamilt
{
namespace
{
using Vec = ModuleBase::Vector3<double>;
using tb09::Neighbor;

Neighbor make_neighbor(
    const UnitCell &cell,
    const Parallel_Orbitals &orbitals,
    const TwoCenterIntegrator &integrator,
    const AdjacentAtomInfo &nearby,
    int neighbor,
    int center,
    int type,
    const tb09::ElementData &element)
{
    const int near_type = nearby.ntype[neighbor];
    const int near_atom = cell.itia2iat(near_type, nearby.natom[neighbor]);
    const Atom &atom = cell.atoms[near_type];
    const Vec delta = (cell.get_tau(center) - nearby.adjacent_tau[neighbor]) * cell.lat0;
    Neighbor out{near_atom, nearby.box[neighbor], {}, {}, {}, {}};
    const int npol = cell.get_npol();
    const std::vector<int> &row = orbitals.get_indexes_row(near_atom);
    const std::vector<int> &col = orbitals.get_indexes_col(near_atom);
    std::vector<int> indexes = row;
    indexes.insert(indexes.end(), col.begin(), col.end());
    for (int &slot : indexes)
    {
        slot /= npol;
    }
    std::sort(indexes.begin(), indexes.end());
    indexes.erase(std::unique(indexes.begin(), indexes.end()), indexes.end());
    std::vector<std::vector<double>> overlaps(atom.nw);
    for (const int ao : indexes)
    {
        std::vector<std::vector<double>> values;
        const int m = atom.iw2m[ao];
        const int signed_m = m % 2 == 0 ? -m / 2 : (m + 1) / 2;
        integrator.snap(near_type, atom.iw2l[ao], atom.iw2n[ao], signed_m, type, delta, false, values);
        if (values.empty() || values[0].size() != static_cast<std::size_t>(element.raw_harmonics))
        {
            throw std::runtime_error("LCAO and TB09 projector dimensions disagree");
        }
        for (int j : element.beta_harmonics)
        {
            overlaps[ao].push_back(values[0][j]);
        }
    }
    for (const int ao : row)
    {
        out.row.insert(out.row.end(), overlaps[ao / npol].begin(), overlaps[ao / npol].end());
        out.row_spin.push_back(ao % npol);
    }
    for (const int ao : col)
    {
        out.col.insert(out.col.end(), overlaps[ao / npol].begin(), overlaps[ao / npol].end());
        out.col_spin.push_back(ao % npol);
    }
    return out;
}
} // namespace

using tb09::ElementData;
using tb09::Site;

TB09Augmentation::TB09Augmentation(
    const UnitCell &cell,
    const std::string &pseudo_dir,
    const std::string &mode,
    bool transverse,
    const std::vector<AdjacentAtomInfo> &neighbors,
    const TwoCenterIntegrator &integrator,
    const Parallel_Orbitals &orbitals,
    Charge &charge,
    std::ostream &log)
{
    const bool one_center = TB09::has_one_center(mode);
    impl_.reset(new Impl);
    impl_->charge = &charge;
    impl_->transverse = transverse;
#ifdef __MPI
    MPICommGroup world(MPI_COMM_WORLD);
    impl_->rank = world.grank;
    impl_->ranks = world.gsize;
#endif
    charge.tb09_core_tau.assign(charge.rhopw->nrxx, 0.0);
    charge.tb09_projector_residual = 0.0;
    charge.tb09_one_center_gradient = 0.0;
    try
    {
        for (int type = 0; type < cell.ntype; ++type)
        {
            const std::string path = tb09::pseudo_path(pseudo_dir, cell.pseudo_fn[type]);
            impl_->elements.push_back(tb09::read_element(path, cell.atoms[type], mode, log));
        }
        for (int center = 0; center < cell.nat; ++center)
        {
            int type;
            int atom;
            cell.iat2iait(center, &atom, &type);
            const ElementData &element = impl_->elements[type];
            std::vector<double> &tau = charge.tb09_core_tau;
            tb09::add_core_tau(cell, *charge.rhopw, cell.atoms[type].taud[atom], element, tau);
            if (one_center)
            {
                Site site{type, {}, {}};
                const AdjacentAtomInfo &nearby = neighbors[center];
                for (int index = 0; index <= nearby.adj_num; ++index)
                {
                    site.neighbors.push_back(
                        make_neighbor(cell, orbitals, integrator, nearby, index, center, type, element));
                }
                impl_->sites.push_back(std::move(site));
                impl_->offsets.push_back(impl_->offsets.back() + charge.nspin * element.nproj * element.nproj);
                if (impl_->offsets.back() > std::numeric_limits<int>::max())
                {
                    throw std::runtime_error("TB09 packed_site_fields projector count exceeds collective limit");
                }
            }
        }
        if (one_center && charge.nspin > 1 && ModuleSymmetry::Symmetry::symm_flag == 1)
        {
            impl_->magnetic_group = tb09::tb09_magnetic_operations(cell, impl_->elements, charge.nspin);
            log << " TB09 onsite magnetic symmetry operations = " << impl_->magnetic_group.size() << '\n';
        }
    }
    catch (const std::exception &error)
    {
        ModuleBase::WARNING_QUIT("TB09Augmentation", error.what());
    }
}

TB09Augmentation::~TB09Augmentation() = default;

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

void TB09Augmentation::Impl::symmetrize()
{
    tb09::symmetrize_site_fields(magnetic_group, sites, elements, offsets, charge->nspin, packed_site_fields);
    // Axial rotations can rotate z into x or y. Restrict both occupations and H to
    // the collinear-density subspace after the magnetic group average.
    if (charge->nspin == 4 && !transverse)
    {
        for (size_t a = 0; a < sites.size(); ++a)
        {
            const size_t plane = (offsets[a + 1] - offsets[a]) / 4;
            double *field = packed_site_fields.data() + offsets[a];
            std::fill(field + plane, field + 3 * plane, 0.0);
        }
    }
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
        symmetrize();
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
