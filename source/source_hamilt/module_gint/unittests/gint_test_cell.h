#ifndef ABACUS_GINT_TEST_CELL_H
#define ABACUS_GINT_TEST_CELL_H

#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_hamilt/module_gint/gint.h"
#ifdef __CUDA
#include "source_base/module_device/device.h"
#include "source_base/parallel_reduce.h"
#endif
#include <fstream>
#include <gtest/gtest.h>
#include <memory>
#include <vector>

namespace gint_test
{
#ifdef __CUDA
inline bool gpu_available()
{
    int available = base_device::information::probe_gpu_availability();
    Parallel_Reduce::reduce_min(available);
    return available != 0;
}
#endif

class GridTest : public ::testing::Test
{
  protected:
    void SetUp() override
    {
        // Two overlapping s orbitals in an 8-bohr cubic cell. At the midpoint
        // the values are equal and their x derivatives have opposite signs.
        const double dr = 1.0 / 32.0;
        const int nr = 65;
        std::vector<double> radius(nr);
        std::vector<double> spacing(nr, dr);
        std::vector<double> radial(nr);
        for (int i = 0; i < nr; ++i)
        {
            radius[i] = i * dr;
            const double envelope = 1.0 - radius[i] * radius[i] / 4.0;
            radial[i] = envelope * envelope;
        }
        orbital.chi().resize(1);
        orbital.chi()[0].set_orbital_info(
            "X", 0, 0, 0, nr, spacing.data(), radius.data(), Numerical_Orbital_Lm::Psi_Type::Psi, radial.data(), 3, 0.1,
            dr, false, false, true);
        species.l_nchi = {1};
        orbital.set_orbital_info(0, "X", 0, species.l_nchi.data(), 1);
        species.na = 2;
        species.nw = 1;
        species.nwl = 0;
        species.Rcut = orbital.getRcut();
        species.set_index();
        species.tau = {{3, 4, 4}, {5, 4, 4}};
        species.taud = {{0.375, 0.5, 0.5}, {0.625, 0.5, 0.5}};
        cell.lat0 = 1.0;
        cell.latvec = ModuleBase::Matrix3(8, 0, 0, 0, 8, 0, 0, 0, 8);
        cell.a1 = {8, 0, 0};
        cell.a2 = {0, 8, 0};
        cell.a3 = {0, 0, 8};
        cell.omega = 512.0;
        cell.ntype = 1;
        cell.nat = 2;
        cell.nwmax = 1;
        cell.namax = 2;
        cell.atoms = &species;
        cell.set_iat2itia();
        cell.set_iat2iwt(1);
        cell.itia2iat.create(1, 2);
        cell.itia2iat(0, 0) = 0;
        cell.itia2iat(0, 1) = 1;
        std::ofstream log;
        const double search_radius = 2 * species.Rcut;
        neighbors.init(log, cell, search_radius, true);
    }

    void TearDown() override { ModuleGint::Gint::set_gint_info(nullptr); }

    std::unique_ptr<ModuleGint::GintInfo> make_grid(int side, bool use_gpu)
    {
        return std::unique_ptr<ModuleGint::GintInfo>(new ModuleGint::GintInfo(
            side, 1, 1, side, side, side, 0, 0, 0, side, 1, 1, &orbital, cell, neighbors, 2, false, false, use_gpu, 1));
    }

    Atom species;
    UnitCell cell;
    Numerical_Orbital orbital;
    Grid_Driver neighbors;
};

class DensityMatrixTest : public GridTest
{
  protected:
    void SetUp() override
    {
        GridTest::SetUp();
#ifdef __MPI
        distribution.para_2d().init(2, 2, 1, MPI_COMM_WORLD, false);
        distribution.set_atomic_trace(cell.get_iat2iwt(), 2, 2);
        layout = &distribution;
#endif
    }

    // Each atom has one orbital and only the R=0 blocks overlap.
    void fill_dm(hamilt::HContainer<double> &dm, int spin) const
    {
        for (int i = 0; i < dm.size_atom_pairs(); ++i)
        {
            hamilt::AtomPair<double> &pair = dm.get_atom_pair(i);
            pair.get_pointer(0)[0] = coefficients[spin][pair.get_atom_i()][pair.get_atom_j()];
        }
    }

    const double coefficients[2][2][2] = {{{1.0, 0.25}, {0.25, 0.5}}, {{0.25, -0.125}, {-0.125, 0.75}}};
#ifdef __MPI
    Parallel_Orbitals distribution;
#endif
    const Parallel_Orbitals *layout = nullptr;
};
} // namespace gint_test

#endif // ABACUS_GINT_TEST_CELL_H
