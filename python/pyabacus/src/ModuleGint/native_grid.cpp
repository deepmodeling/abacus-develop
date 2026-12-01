#include "native_grid.h"

#include "source_base/matrix.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_hamilt/module_gint/gint_interface.h"
#include "source_hamilt/module_gint/gint_dvlocal.h"
#include "source_hamilt/module_gint/phi_operator.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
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
void init_lattice(UnitCell &cell, const std::array<double, 9> &lattice)
{
    cell.lat0 = 1.0;
    cell.latvec = ModuleBase::Matrix3(
        lattice[0], lattice[1], lattice[2], lattice[3], lattice[4], lattice[5], lattice[6], lattice[7], lattice[8]);
    cell.omega = std::abs(cell.latvec.Det());
    if (!std::isfinite(cell.omega) || cell.omega == 0)
    {
        throw std::invalid_argument("lattice must be finite and nonsingular");
    }
    cell.a1 = Vec3d(lattice[0], lattice[1], lattice[2]);
    cell.a2 = Vec3d(lattice[3], lattice[4], lattice[5]);
    cell.a3 = Vec3d(lattice[6], lattice[7], lattice[8]);
}

Vec3d wrap_site(const Vec3d &fractional, Vec3i &image)
{
    Vec3d wrapped = fractional;
    for (int axis = 0; axis < 3; ++axis)
    {
        const double shift = std::floor(wrapped[axis]);
        if (!std::isfinite(shift) || std::abs(shift) > std::numeric_limits<int>::max() / 4)
        {
            throw std::invalid_argument("atom translation outside the native integer indexing range");
        }
        image[axis] = static_cast<int>(shift);
        wrapped[axis] -= shift;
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
    : mesh_(mesh)
{
    if (species.empty() || species.size() != fractional_positions.size())
    {
        throw std::invalid_argument("one species and fractional position per atom are required");
    }
    if (use_gpu && !gint_cuda_available())
    {
        throw std::runtime_error("CUDA grid integration requires a CUDA-enabled pyabacus build and a CUDA device");
    }
    const auto nb = biggrid_counts(mesh);
    init_lattice(cell_, lattice);
    std::vector<Vec3i> shifts(species.size());
    const auto tables = init_species(orbitals, species, fractional_positions, use_gpu, shifts);
    init_indices();
    init_context(tables, nb, use_gpu);
    init_layout(shifts);
}

std::vector<Numerical_Orbital> NativeGrid::init_species(
    const RadialCollection &orbitals,
    const std::vector<int> &species,
    const std::vector<Vec3d> &fractional_positions,
    bool use_gpu,
    std::vector<Vec3i> &shifts)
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
    const auto used =
        std::count_if(grouped.begin(), grouped.end(), [](const std::vector<int> &a) { return !a.empty(); });
    cell_.ntype = static_cast<int>(used);
    cell_.nat = static_cast<int>(species.size());
    atoms_.resize(cell_.ntype);
    cell_.atoms = atoms_.data();
    std::vector<Numerical_Orbital> tables(cell_.ntype);
    atom_types_.resize(cell_.nat);
    int it = 0;
    for (int file = 0; file < orbitals.ntype(); ++file)
    {
        const auto &indices = grouped[file];
        if (indices.empty())
        {
            continue;
        }
        Atom &atom = atoms_[it];
        const auto &radial = orbitals(file);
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
            atom_types_[i] = it;
            original_atoms_.push_back(i);
            const Vec3d wrapped = wrap_site(fractional_positions[i], shifts[i]);
            atom.taud.push_back(wrapped);
            const auto cartesian = wrapped * cell_.latvec;
            atom.tau.push_back(cartesian);
        }
        ++it;
    }
    return tables;
}

void NativeGrid::init_indices()
{
    cell_.set_iat2itia();
    cell_.set_iat2iwt(1);
    ao_offsets_.push_back(0);
    for (const int type : atom_types_)
    {
        const int end = ao_offsets_.back() + atoms_[type].nw;
        ao_offsets_.push_back(end);
    }
    cell_.itia2iat.create(cell_.ntype, cell_.namax);
    for (int i = 0; i < cell_.nat; ++i)
    {
        cell_.itia2iat(cell_.iat2it[i], cell_.iat2ia[i]) = i;
    }
}

void NativeGrid::init_context(const std::vector<Numerical_Orbital> &tables, const std::array<int, 3> &nb, bool use_gpu)
{
    double max_cutoff = 0.0;
    for (const auto &atom : atoms_)
    {
        max_cutoff = std::max(max_cutoff, atom.Rcut);
    }
    Grid_Driver neighbors;
    std::ofstream log;
    const double radius = 2 * max_cutoff;
    neighbors.init(log, cell_, radius, true);
    // Single-process mesh, scalar density, retain all translations. ABACUS's
    // full-cell local indexing coincides with a C-order (nx, ny, nz) array.
    info_.reset(new ModuleGint::GintInfo(
        nb[0], nb[1], nb[2], mesh_[0], mesh_[1], mesh_[2], 0, 0, 0, nb[0], nb[1], nb[2], tables.data(), cell_,
        neighbors, 1, false, false, use_gpu, 4));
    const Vec3i zero_index;
    const Vec3d origin;
    for (int it = 0; it < cell_.ntype; ++it)
    {
        const auto &orbital = info_->get_orbitals(it);
        evaluators_.emplace_back(
            new ModuleGint::GintAtom(&atoms_[it], it, 0, 0, zero_index, zero_index, origin, &orbital, &cell_));
    }
}

void NativeGrid::init_layout(const std::vector<Vec3i> &shifts)
{
    matrix_ = info_->get_hr<double>();
    size_ = matrix_.get_nnr();
    for (std::size_t ip = 0; ip < matrix_.size_atom_pairs(); ++ip)
    {
        const auto &pair = matrix_.get_atom_pair(ip);
        const int i = original_atoms_[pair.get_atom_i()];
        const int j = original_atoms_[pair.get_atom_j()];
        for (std::size_t ir = 0; ir < pair.get_R_size(); ++ir)
        {
            const auto translation = pair.get_R_index(ir) + shifts[i] - shifts[j];
            const auto offset = pair.get_HR_values(ir).get_pointer() - matrix_.get_wrapper();
            blocks_.push_back(
                {i, j, translation, static_cast<std::size_t>(offset), pair.get_row_size(), pair.get_col_size()});
        }
    }
}

const ModuleGint::GintAtom &NativeGrid::evaluator(std::size_t atom) const { return *evaluators_[atom_types_.at(atom)]; }

std::vector<bool> NativeGrid::sampled_blocks() const
{
    std::vector<std::size_t> offsets;
    for (const auto &block : blocks_)
    {
        offsets.push_back(block.offset);
    }
    std::vector<bool> sampled(blocks_.size(), false);
    ModuleGint::PhiOperator op;
    for (const auto &grid : info_->get_biggrids())
    {
        const auto &atoms = grid->get_atoms();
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
                const auto r = atoms[i]->get_R() - atoms[j]->get_R();
                const auto *block = matrix_.find_matrix(atoms[i]->get_iat(), atoms[j]->get_iat(), r);
                if (block)
                {
                    const auto offset = block->get_pointer() - matrix_.get_wrapper();
                    const auto iter = std::lower_bound(offsets.begin(), offsets.end(), offset);
                    sampled[iter - offsets.begin()] = true;
                }
            }
        }
    }
    return sampled;
}

void NativeGrid::vl(const double *potential, double *values)
{
    if (size_ == 0)
    {
        return;
    }
    matrix_.set_zero();
    ModuleGint::cal_gint_vl(*info_, potential, &matrix_);
    std::copy_n(matrix_.get_wrapper(), size_, values);
}

void NativeGrid::rho(const double *values, double *density, bool symmetric)
{
    std::fill_n(density, info_->get_local_mgrid_num(), 0.0);
    if (size_ == 0)
    {
        return;
    }
    std::copy_n(values, size_, matrix_.get_wrapper());
    const std::vector<hamilt::HContainer<double> *> dm{&matrix_};
    ModuleGint::cal_gint_rho(*info_, dm, 1, &density, symmetric);
}

void NativeGrid::dvlocal(const double *potential, double *values) const
{
    if (size_ == 0)
    {
        return;
    }
    ModuleGint::Gint_dvlocal op(*info_, potential, true);
    op.cal_dvlocal();
    std::copy_n(op.get_pvdpRx()->get_wrapper(), size_, values);
    std::copy_n(op.get_pvdpRy()->get_wrapper(), size_, values + size_);
    std::copy_n(op.get_pvdpRz()->get_wrapper(), size_, values + 2 * size_);
}

void NativeGrid::fvl(const double *potential, const double *values, int nspin, double *forces)
{
    if (nspin != 1 && nspin != 2)
    {
        throw std::invalid_argument("local forces require one or two spin channels");
    }
    if (size_ == 0)
    {
        std::fill_n(forces, original_atoms_.size() * 3, 0.0);
        return;
    }
    std::vector<const double *> fields{potential};
    std::vector<hamilt::HContainer<double> *> dm{&matrix_};
    std::copy_n(values, size_, matrix_.get_wrapper());
    if (nspin == 2)
    {
        if (spin_down_.get_wrapper() == nullptr)
        {
            spin_down_ = info_->get_hr<double>();
        }
        std::copy_n(values + size_, size_, spin_down_.get_wrapper());
        fields.push_back(potential + info_->get_local_mgrid_num());
        dm.push_back(&spin_down_);
    }
    ModuleBase::matrix native_forces(cell_.nat, 3);
    ModuleGint::cal_gint_fvl(*info_, nspin, fields, dm, true, false, &native_forces, nullptr);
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
    std::vector<double> packed(size_);
    vl(potential, packed.data());
    const std::size_t n = nao();
    std::fill_n(values, n * n, 0.0);
    for (const auto &block : blocks_)
    {
        for (int i = 0; i < block.rows; ++i)
        {
            double *row = values + n * (ao_offsets_[block.i] + i) + ao_offsets_[block.j];
            const double *source = packed.data() + block.offset + i * block.cols;
            for (int j = 0; j < block.cols; ++j)
            {
                row[j] += source[j];
            }
        }
    }
}

void NativeGrid::gamma_rho(const double *dm, double *density)
{
    std::vector<double> packed(size_);
    const std::size_t n = nao();
    for (const auto &block : blocks_)
    {
        for (int i = 0; i < block.rows; ++i)
        {
            const double *row = dm + n * (ao_offsets_[block.i] + i) + ao_offsets_[block.j];
            double *destination = packed.data() + block.offset + i * block.cols;
            std::copy_n(row, block.cols, destination);
        }
    }
    rho(packed.data(), density, false);
}
} // namespace pyabacus
