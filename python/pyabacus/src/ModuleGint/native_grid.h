#ifndef PYABACUS_MODULEGINT_NATIVE_GRID_H
#define PYABACUS_MODULEGINT_NATIVE_GRID_H

#include "source_basis/module_ao/orb_atomic.h"
#include "source_basis/module_nao/radial_collection.h"
#include "source_cell/atom_spec.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_gint/gint_atom.h"
#include "source_hamilt/module_gint/gint_info.h"
#include "source_hamilt/module_gint/gint_type.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"

#include <array>
#include <cstddef>
#include <map>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

namespace pyabacus
{
bool gint_cuda_available();

struct GridBlock
{
    int i;
    int j;
    ModuleGint::Vec3i translation;
    std::size_t offset;
    int rows;
    int cols;
};

// Rank-local, scalar, periodic ABACUS grid. Values follow the HContainer's
// contiguous, row-major atom blocks. Atom indices and translations in the
// public layout refer to the caller's original sites, including unwrapped ones.
class NativeGrid
{
  public:
    NativeGrid(
        const std::array<double, 9> &lattice,
        const std::vector<ModuleGint::Vec3d> &fractional_positions,
        const std::vector<int> &species,
        const RadialCollection &orbitals,
        const std::array<int, 3> &mesh,
        bool use_gpu);

    NativeGrid(
        const std::array<double, 9> &lattice,
        const std::vector<ModuleGint::Vec3d> &fractional_positions,
        const std::vector<int> &species,
        const RadialCollection &orbitals,
        const std::array<int, 3> &mesh,
        bool use_gpu,
        const std::array<int, 3> &origin,
        const std::array<int, 3> &extent);

    NativeGrid(const NativeGrid &) = delete;
    NativeGrid &operator=(const NativeGrid &) = delete;
    NativeGrid(NativeGrid &&) = delete;
    NativeGrid &operator=(NativeGrid &&) = delete;

    void vl(const double *potential, double *values);
    void rho(const double *values, double *density, bool symmetric) const;
    void densities(const double *values, int nspin, bool symmetric, double *density, double *kinetic) const;
    void dvlocal(const double *potential, double *values);
    void fvl(const double *potential, const double *values, int nspin, double *forces) const;
    int nat() const { return cell_.nat; }
    void gamma_vl(const double *potential, double *values);
    void gamma_rho(const double *dm, double *density, bool symmetric);
    void gamma_densities(const double *dm, bool symmetric, double *density, double *kinetic);
    int nao() const { return ao_offsets_.back(); }
    std::size_t size() const { return pair_offsets_.back(); }
    const std::array<int, 3> &mesh() const { return extent_; }
    const std::vector<GridBlock> &blocks() const { return blocks_; }
    const ModuleGint::GintInfo &info() const { return *info_; }
    using ImageMap = std::map<std::pair<int, ModuleGint::Vec3i>, const ModuleGint::GintAtom *>;
    ImageMap sampling_images() const;
    const std::vector<int> &ao_offsets() const { return ao_offsets_; }
    std::vector<bool> sampled_blocks() const;

  private:
    std::vector<Numerical_Orbital> init_species(
        const std::array<double, 9> &lattice,
        const RadialCollection &orbitals,
        const std::vector<int> &species,
        const std::vector<ModuleGint::Vec3d> &fractional_positions,
        bool use_gpu);
    void init_indices();
    void init_context(const std::vector<Numerical_Orbital> &tables, const std::array<int, 3> &nb, bool use_gpu);
    void init_layout();
    hamilt::HContainer<double> &matrix_workspace();

    std::vector<Atom> atoms_;
    UnitCell cell_;
    std::vector<int> original_atoms_; // native (species-grouped) index to input index
    std::vector<int> ao_offsets_;
    std::unique_ptr<ModuleGint::GintInfo> info_;
    std::vector<ModuleGint::Vec3i> shifts_; // home-cell translations of the input atoms
    hamilt::HContainer<double> matrix_;
    std::vector<std::size_t> pair_offsets_; // includes the final packed size
    std::once_flag workspace_once_;
    std::vector<GridBlock> blocks_;
    std::array<int, 3> mesh_;
    std::array<int, 3> origin_;
    std::array<int, 3> extent_;
};
} // namespace pyabacus

#endif
