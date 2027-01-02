#include "source_lcao/module_operator_lcao/tb09_spin_projectors.h"

#include "source_hamilt/module_hcontainer/atom_pair.h"
#include "source_hamilt/module_hcontainer/base_matrix.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <complex>
#include <cstddef>
#include <vector>

namespace
{
using hamilt::AtomPair;
using hamilt::BaseMatrix;
using hamilt::HContainer;
using hamilt::tb09::Neighbor;
using hamilt::tb09::PairEntry;

const ModuleBase::Vector3<int> origin(0, 0, 0);
const ModuleBase::Vector3<int> image(1, 0, 0);

// One center and one projector. The local AO row and column lists belong to
// different images of the same atom and have different spin orders.
const std::vector<Neighbor> neighbors = {
    {0, origin, {2.0, 3.0}, {}, {1, 0}, {}},
    {0, image, {}, {5.0, 7.0}, {}, {0, 1}},
};

template <typename T>
void insert_blocks(HContainer<T> &container)
{
    AtomPair<T> pair(0, 0);
    pair.set_size(2, 2);
    pair.get_HR_values(0, 0, 0);
    pair.get_HR_values(1, 0, 0);
    container.insert_pair(pair);
}
} // namespace

TEST(Tb09SpinProjectors, ContractsPauliComponentsWithSeparateSpinMasks)
{
    // AO rows are (down, up), columns are (up, down). The entries
    // therefore represent (y, z; 0, x) in the stored density block.
    const std::array<double, 4> dm = {{-0.25, 0.125, 0.5, 0.1875}};
    const std::array<double, 4> expected = {{7.5, 3.9375, -2.5, 1.75}};
    const int nprojectors = 1;
    for (const bool contiguous : {false, true})
    {
        SCOPED_TRACE(contiguous);
        HContainer<double> density(1);
        insert_blocks(density);
        if (contiguous)
        {
            density.allocate();
        }
        BaseMatrix<double> *block = density.find_matrix(0, 0, image);
        ASSERT_NE(block, nullptr);
        double *values = block->get_pointer();
        std::copy(dm.begin(), dm.end(), values);
        const double *wrapper = density.get_wrapper();
        const std::ptrdiff_t offset = wrapper ? values - wrapper : 0;
        if (contiguous)
        {
            ASSERT_GT(offset, 0);
        }
        const std::vector<std::vector<PairEntry>> pairs_by_row_neighbor = {{{1, offset}}, {}};
        std::array<double, 4> projected = {};
        std::vector<double> row_projection_workspace;
        hamilt::tb09::project_pauli(
            density, neighbors, nprojectors, pairs_by_row_neighbor, projected.data(), row_projection_workspace);
        for (std::size_t i = 0; i < expected.size(); ++i)
        {
            EXPECT_DOUBLE_EQ(projected[i], expected[i]) << "Pauli component " << i;
        }
    }
}

TEST(Tb09SpinProjectors, ScattersTheComplexSpinorCorrectionToTheImageBlock)
{
    using Complex = std::complex<double>;
    HContainer<Complex> hamiltonian(1);
    insert_blocks(hamiltonian);
    BaseMatrix<Complex> *block = hamiltonian.find_matrix(0, 0, image);
    ASSERT_NE(block, nullptr);
    Complex *values = block->get_pointer();
    const Complex initial(0.5, -0.125);
    std::fill_n(values, 4, initial);

    const int nprojectors = 1;
    const std::array<double, 4> correction = {{1.5, -0.25, 0.75, 0.5}};
    // v0 +/- vz on same-spin elements, vx +/- i*vy on spin-flip elements,
    // scaled by the row and column overlaps above.
    const std::array<Complex, 4> expected = {
        {Complex(-2.5, 7.5), Complex(14.0, 0.0), Complex(30.0, 0.0), Complex(-5.25, -15.75)}};
    hamilt::tb09::add_spinor_matrix(neighbors, correction.data(), nprojectors, hamiltonian);
    for (std::size_t i = 0; i < expected.size(); ++i)
    {
        EXPECT_EQ(values[i], initial + expected[i]) << "Spinor element " << i;
    }
    const BaseMatrix<Complex> *untouched = hamiltonian.find_matrix(0, 0, origin);
    ASSERT_NE(untouched, nullptr);
    for (int i = 0; i < 4; ++i)
    {
        EXPECT_EQ(untouched->get_pointer()[i], Complex{});
    }
}
