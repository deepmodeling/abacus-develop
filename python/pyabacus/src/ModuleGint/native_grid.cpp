#include "native_grid.h"

#include "../utils/integral_cell.h"

#include "source_base/matrix.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_hamilt/module_gint/gint_dm_layout.h"
#include "source_hamilt/module_gint/gint_interface.h"
#include "source_hamilt/module_gint/phi_operator.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <numeric>
#include <stdexcept>

#ifdef __CUDA
#include <cuda_runtime_api.h>
#endif

namespace pyabacus
{
using ModuleGint::Vec3d;
using ModuleGint::Vec3i;

bool gint_cuda_available()
{
#ifdef __CUDA
    int count = 0;
    return cudaGetDeviceCount(&count) == cudaSuccess && count > 0;
#else
    return false;
#endif
}

namespace
{
void init_orbitals(const RadialSet &radial, Atom &atom, Numerical_Orbital &orbitals)
{
    if (radial.nzeta(0) == 0 || radial.nchi() > 500)
    {
        throw std::invalid_argument("grid orbitals require an s channel and at most 500 radial functions per species");
    }
    atom.nwl = radial.lmax();
    for (int l = 0; l <= atom.nwl; ++l)
    {
        const int nzeta = radial.nzeta(l);
        atom.l_nchi.push_back(nzeta);
        atom.nw += (2 * l + 1) * nzeta;
        for (int n = 0; n < nzeta; ++n)
        {
            const NumericalRadial &chi = radial.chi(l, n);
            const double *r = chi.rgrid();
            if (!r || !chi.rvalue() || chi.nr() < 3 || chi.pr() != 0 || r[0] != 0.0)
            {
                throw std::invalid_argument(
                    "grid orbitals require real-space radial values on a mesh starting at zero");
            }
            const double dr = r[1];
            if (!std::isfinite(dr) || dr <= 0.0 || chi.rcut() <= 0.0 || chi.rcut() != radial.rcut_max())
            {
                throw std::invalid_argument("ABACUS grid orbitals must have a common positive cutoff per species");
            }
            for (int ir = 1; ir < chi.nr(); ++ir)
            {
                const double expected = ir * dr;
                if (!std::isfinite(r[ir]) || std::abs(r[ir] - expected) > 1e-12 * std::max(1.0, expected))
                {
                    throw std::invalid_argument("ABACUS grid orbitals require uniformly spaced radial samples");
                }
            }
        }
    }
    atom.set_index();
    // Only the real-space spline tables are used. Three is the minimum legal odd reciprocal mesh.
    radial.to_numerical_orbital(orbitals, 3, 0.01, false, false);
    atom.Rcut = orbitals.getRcut();
    atom.label = radial.symbol();
}

std::array<int, 3> biggrid_counts(const std::array<int, 3> &mesh)
{
    int total = 1;
    std::array<int, 3> counts;
    for (int axis = 0; axis < 3; ++axis)
    {
        const int n = mesh[axis];
        if (n < 1 || n > std::numeric_limits<int>::max() / total)
        {
            throw std::invalid_argument("grid mesh outside the native integer indexing range");
        }
        total *= n;
        int width = std::min(4, n);
        while (n % width != 0)
        {
            --width;
        }
        counts[axis] = n / width;
    }
    return counts;
}
Vec3d wrap_site(const Vec3d &fractional, Vec3i &image)
{
    image = lattice_image(fractional);
    Vec3d wrapped = fractional;
    for (int axis = 0; axis < 3; ++axis)
    {
        wrapped[axis] -= image[axis];
        // Adding one to a tiny negative fraction can round to exactly one.
        // Gint requires [0, 1), and the image must track the same representative.
        if (wrapped[axis] == 1.0)
        {
            wrapped[axis] = 0.0;
            ++image[axis];
        }
    }
    return wrapped;
}
} // namespace

NativeGrid::NativeGrid(
    const std::array<double, 9> &lattice,
    const std::vector<Vec3d> &fractional_positions,
    const std::vector<int> &species,
    const RadialCollection &orbitals,
    const std::array<int, 3> &mesh,
    bool use_gpu)
    : NativeGrid(lattice, fractional_positions, species, orbitals, mesh, use_gpu, {0, 0, 0}, mesh)
{
}

NativeGrid::NativeGrid(
    const std::array<double, 9> &lattice,
    const std::vector<Vec3d> &fractional_positions,
    const std::vector<int> &species,
    const RadialCollection &orbitals,
    const std::array<int, 3> &mesh,
    bool use_gpu,
    const std::array<int, 3> &origin,
    const std::array<int, 3> &extent)
    : mesh_(mesh), origin_(origin), extent_(extent)
{
    if (species.empty() || species.size() != fractional_positions.size())
    {
        throw std::invalid_argument("one species and fractional position per atom are required");
    }
    if (use_gpu && !gint_cuda_available())
    {
        throw std::runtime_error("CUDA grid integration requires a CUDA-enabled pyabacus build and a CUDA device");
    }
    std::array<int, 3> nb = biggrid_counts(mesh);
    for (int axis = 0; axis < 3; ++axis)
    {
        if (origin[axis] < 0 || extent[axis] <= 0 || origin[axis] > mesh[axis] - extent[axis])
        {
            throw std::invalid_argument("local grid box outside the global mesh");
        }
        int width = mesh[axis] / nb[axis];
        while (mesh[axis] % width || origin[axis] % width || extent[axis] % width)
        {
            --width;
        }
        nb[axis] = mesh[axis] / width;
    }
    shifts_.resize(species.size());
    const std::vector<Numerical_Orbital> tables =
        init_species(lattice, orbitals, species, fractional_positions, use_gpu);
    init_indices();
    init_context(tables, nb, use_gpu);
    init_layout();
}

std::vector<Numerical_Orbital> NativeGrid::init_species(
    const std::array<double, 9> &lattice,
    const RadialCollection &orbitals,
    const std::vector<int> &species,
    const std::vector<Vec3d> &fractional_positions,
    bool use_gpu)
{
    std::vector<std::vector<int>> grouped(orbitals.ntype());
    for (std::size_t i = 0; i < species.size(); ++i)
    {
        if (species[i] < 0 || species[i] >= orbitals.ntype())
        {
            throw std::invalid_argument("species index outside the radial collection");
        }
        grouped[species[i]].push_back(i);
    }
    const std::ptrdiff_t used =
        std::count_if(grouped.begin(), grouped.end(), [](const std::vector<int> &a) { return !a.empty(); });
    atoms_.resize(used);
    init_integral_cell(cell_, atoms_, species.size(), lattice);
    std::vector<Numerical_Orbital> tables(cell_.ntype);
    ao_offsets_.resize(species.size() + 1, 0);
    int it = 0;
    for (int file = 0; file < orbitals.ntype(); ++file)
    {
        const std::vector<int> &indices = grouped[file];
        if (indices.empty())
        {
            continue;
        }
        Atom &atom = atoms_[it];
        const RadialSet &radial = orbitals(file);
        if (use_gpu && radial.lmax() > 5)
        {
            throw std::invalid_argument("CUDA Gint supports angular momenta up to l=5");
        }
        init_orbitals(radial, atom, tables[it]);
        atom.na = static_cast<int>(indices.size());
        atom.type = it;
        cell_.namax = std::max(cell_.namax, atom.na);
        cell_.nwmax = std::max(cell_.nwmax, atom.nw);
        for (const int i : indices)
        {
            ao_offsets_[i + 1] = atom.nw;
            original_atoms_.push_back(i);
            const Vec3d wrapped = wrap_site(fractional_positions[i], shifts_[i]);
            atom.taud.push_back(wrapped);
            const Vec3d cartesian = wrapped * cell_.latvec;
            atom.tau.push_back(cartesian);
        }
        ++it;
    }
    std::partial_sum(ao_offsets_.begin(), ao_offsets_.end(), ao_offsets_.begin());
    return tables;
}

void NativeGrid::init_indices()
{
    cell_.set_iat2itia();
    cell_.set_iat2iwt(1);
    cell_.itia2iat.create(cell_.ntype, cell_.namax);
    for (int i = 0; i < cell_.nat; ++i)
    {
        cell_.itia2iat(cell_.iat2it[i], cell_.iat2ia[i]) = i;
    }
}

void NativeGrid::init_context(const std::vector<Numerical_Orbital> &tables, const std::array<int, 3> &nb, bool use_gpu)
{
    double max_cutoff = 0.0;
    for (const Atom &atom : atoms_)
    {
        max_cutoff = std::max(max_cutoff, atom.Rcut);
    }
    Grid_Driver neighbors;
    std::ofstream log;
    const double radius = 2 * max_cutoff;
    neighbors.init(log, cell_, radius, true);
    std::array<int, 3> start;
    std::array<int, 3> count;
    for (int axis = 0; axis < 3; ++axis)
    {
        const int width = mesh_[axis] / nb[axis];
        start[axis] = origin_[axis] / width;
        count[axis] = extent_[axis] / width;
    }
    info_.reset(new ModuleGint::GintInfo(
        nb[0], nb[1], nb[2], mesh_[0], mesh_[1], mesh_[2], start[0], start[1], start[2], count[0], count[1], count[2], tables.data(), cell_,
        neighbors, 1, false, false, use_gpu, 4));
}

void NativeGrid::init_layout()
{
    matrix_ = info_->get_hr_shape<double>(1);
    pair_offsets_.reserve(matrix_.size_atom_pairs() + 1);
    std::size_t offset = 0;
    for (std::size_t ip = 0; ip < matrix_.size_atom_pairs(); ++ip)
    {
        const hamilt::AtomPair<double> &pair = matrix_.get_atom_pair(ip);
        const int i = original_atoms_[pair.get_atom_i()];
        const int j = original_atoms_[pair.get_atom_j()];
        pair_offsets_.push_back(offset);
        const int rows = pair.get_row_size();
        const int cols = pair.get_col_size();
        const std::size_t block_size = static_cast<std::size_t>(rows) * cols;
        for (std::size_t ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const Vec3i native_translation = pair.get_R_index(ir);
            const Vec3i translation = input_translation(native_translation, shifts_[i], shifts_[j]);
            blocks_.push_back({i, j, translation, offset, rows, cols});
            offset += block_size;
        }
    }
    pair_offsets_.push_back(offset);
}

hamilt::HContainer<double> &NativeGrid::matrix_workspace()
{
    std::call_once(workspace_once_, [this] {
        if (size() != 0)
        {
            matrix_.allocate(nullptr, true);
        }
    });
    return matrix_;
}

NativeGrid::ImageMap NativeGrid::sampling_images() const
{
    ImageMap images;
    for (int iat = 0; iat < cell_.nat; ++iat)
    {
        const int i = original_atoms_[iat];
        for (const std::pair<const Vec3i, ModuleGint::GintAtom> &entry : info_->get_atom_images(iat))
        {
            // Gint labels the cell of the grid relative to the wrapped atom.
            const Vec3i translation = -entry.first - shifts_[i];
            images.emplace(std::make_pair(i, translation), &entry.second);
        }
    }
    return images;
}

std::vector<bool> NativeGrid::sampled_blocks() const
{
    std::vector<bool> sampled(blocks_.size(), false);
    const ModuleGint::GridDmLayout dm_layout(matrix_, pair_offsets_);
    ModuleGint::PhiOperator op;
    for (const std::shared_ptr<ModuleGint::BigGrid> &grid : info_->get_biggrids())
    {
        const std::vector<const ModuleGint::GintAtom *> &atoms = grid->get_atoms();
        if (atoms.empty())
        {
            continue;
        }
        op.set_bgrid(grid);
        for (std::size_t i = 0; i < atoms.size(); ++i)
        {
            for (std::size_t j = 0; j < atoms.size(); ++j)
            {
                if (!op.has_grid_overlap(i, j))
                {
                    continue;
                }
                const Vec3i r = atoms[i]->get_R() - atoms[j]->get_R();
                const int iat = atoms[i]->get_iat();
                const int jat = atoms[j]->get_iat();
                const std::ptrdiff_t offset = dm_layout.find_matrix_offset(iat, jat, r);
                if (offset >= 0)
                {
                    const std::vector<GridBlock>::const_iterator iter = std::lower_bound(
                        blocks_.cbegin(), blocks_.cend(), offset,
                        [](const GridBlock &block, std::size_t start) { return block.offset < start; });
                    sampled[iter - blocks_.cbegin()] = true;
                }
            }
        }
    }
    return sampled;
}

void NativeGrid::vl(const double *potential, double *values)
{
    hamilt::HContainer<double> &workspace = matrix_workspace();
    ModuleGint::cal_gint_vl_local(*info_, potential, workspace, values);
}

void NativeGrid::rho(const double *values, double *density, bool symmetric) const
{
    densities(values, 1, symmetric, density, nullptr);
}

void NativeGrid::densities(const double *values, int nspin, bool symmetric, double *density, double *kinetic) const
{
    const std::size_t nrxx = info_->get_local_mgrid_num();
    std::vector<double *> rho;
    std::vector<double *> tau;
    for (int is = 0; is < nspin; ++is)
    {
        if (density)
        {
            rho.push_back(density + is * nrxx);
            std::fill_n(rho.back(), nrxx, 0.0);
        }
        if (kinetic)
        {
            tau.push_back(kinetic + is * nrxx);
            std::fill_n(tau.back(), nrxx, 0.0);
        }
    }
    if (size() == 0)
    {
        return;
    }
    std::vector<const double *> dm;
    for (int is = 0; is < nspin; ++is)
    {
        dm.push_back(values + is * size());
    }
    const ModuleGint::GridDmLayout layout(matrix_, pair_offsets_);
    if (density && kinetic)
    {
        ModuleGint::cal_gint_rho_tau_local(*info_, layout, dm, rho.data(), tau.data(), symmetric);
    }
    else if (kinetic)
    {
        ModuleGint::cal_gint_tau_local(*info_, layout, dm, tau.data(), symmetric);
    }
    else
    {
        ModuleGint::cal_gint_rho_local(*info_, layout, dm, rho.data(), symmetric);
    }
}

void NativeGrid::dvlocal(const double *potential, double *values)
{
    if (size() == 0)
    {
        return;
    }
    const std::array<double *, 3> axes{values, values + size(), values + 2 * size()};
    hamilt::HContainer<double> &workspace = matrix_workspace();
    ModuleGint::cal_gint_dvlocal_local(*info_, potential, workspace, axes, true);
}

void NativeGrid::fvl(const double *potential, const double *values, int nspin, double *forces) const
{
    if (nspin != 1 && nspin != 2)
    {
        throw std::invalid_argument("local forces require one or two spin channels");
    }
    if (size() == 0)
    {
        std::fill_n(forces, original_atoms_.size() * 3, 0.0);
        return;
    }
    std::vector<const double *> fields{potential};
    std::vector<const double *> dm{values};
    if (nspin == 2)
    {
        fields.push_back(potential + info_->get_local_mgrid_num());
        dm.push_back(values + size());
    }
    ModuleBase::matrix native_forces(cell_.nat, 3);
    const ModuleGint::GridDmLayout dm_layout(matrix_, pair_offsets_);
    ModuleGint::cal_gint_fvl_local(*info_, dm_layout, fields, dm, true, false, &native_forces, nullptr);
    for (int i = 0; i < cell_.nat; ++i)
    {
        const int atom = original_atoms_[i];
        for (int axis = 0; axis < 3; ++axis)
        {
            forces[3 * static_cast<std::size_t>(atom) + axis] = native_forces(i, axis);
        }
    }
}

void NativeGrid::gamma_vl(const double *potential, double *values)
{
    const std::size_t n = nao();
    std::fill_n(values, n * n, 0.0);
    if (size() == 0)
    {
        return;
    }
    double *packed = matrix_workspace().get_wrapper();
    vl(potential, packed);
    for (const GridBlock &block : blocks_)
    {
        for (int i = 0; i < block.rows; ++i)
        {
            double *row = values + n * (ao_offsets_[block.i] + i) + ao_offsets_[block.j];
            const double *source = packed + block.offset + i * block.cols;
            for (int j = 0; j < block.cols; ++j)
            {
                row[j] += source[j];
            }
        }
    }
}

void NativeGrid::gamma_rho(const double *dm, double *density, bool symmetric)
{
    gamma_densities(dm, symmetric, density, nullptr);
}

void NativeGrid::gamma_densities(const double *dm, bool symmetric, double *density, double *kinetic)
{
    double *packed = matrix_workspace().get_wrapper();
    const std::size_t n = nao();
    for (const GridBlock &block : blocks_)
    {
        for (int i = 0; i < block.rows; ++i)
        {
            const double *row = dm + n * (ao_offsets_[block.i] + i) + ao_offsets_[block.j];
            double *destination = packed + block.offset + i * block.cols;
            std::copy_n(row, block.cols, destination);
        }
    }
    densities(packed, 1, symmetric, density, kinetic);
}
} // namespace pyabacus
