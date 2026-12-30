#include "source_lcao/module_rt/selected_bands.h"
#include "source_lcao/module_rt/solve_propagation.h"
#include "source_base/parallel_global.h"
#include "source_base/constants.h"
#include "source_io/module_parameter/input_parameter.h"

#include <algorithm>
#include <gtest/gtest.h>

TEST(SelectedBands, FullOutputNeedsEmptyOrbitals)
{
    Input_para input;
    EXPECT_FALSE(module_rt::needs_full_bands(input));
    input.out_wfc_lcao = 2;
    EXPECT_TRUE(module_rt::needs_full_bands(input));
    input.out_wfc_lcao = 0;
    input.td_print_eij = 0.0;
    EXPECT_TRUE(module_rt::needs_full_bands(input));
}

TEST(SelectedBands, BandResolvedOutputsNeedOrbitalsEvenBetweenOutputSteps)
{
    Input_para input;
    input.out_freq_ion = 5;
    input.out_current = 1;
    EXPECT_FALSE(module_rt::needs_full_bands(input));
    input.out_current = 2;
    EXPECT_FALSE(module_rt::needs_full_bands(input));

    input.out_eband = true;
    EXPECT_TRUE(module_rt::needs_full_bands(input));
    input.out_eband = false;
    input.out_mat_xc[0] = 1;
    EXPECT_TRUE(module_rt::needs_full_bands(input));
    input.out_mat_xc[0] = 0;
    input.rpa = true;
    EXPECT_TRUE(module_rt::needs_full_bands(input));
    input.rpa = false;
    input.deepks_out_labels = 1;
    EXPECT_FALSE(module_rt::needs_full_bands(input));
    input.deepks_bandgap = 1;
    EXPECT_TRUE(module_rt::needs_full_bands(input));
}

TEST(SelectedBands, CompactSolveMatchesFullForChangingWidths)
{
    using Complex = std::complex<double>;
    Parallel_Blkcyclic matrix;
    Parallel_Blkcyclic full;
    const int n = 8;
    matrix.init(n, n, 2, MPI_COMM_WORLD, false);
    full.set(n, 6, 2, matrix.ictxt());
    std::vector<Complex> s(matrix.size());
    std::vector<Complex> h(matrix.size());
    std::vector<Complex> previous(full.size());
    std::vector<Complex> current(full.size());
    std::vector<Complex> reference(full.size());
    for (int j = 0; j < matrix.ncloc(); ++j)
    {
        for (int i = 0; i < matrix.nrloc(); ++i)
        {
            if (matrix.irglb(i) == matrix.icglb(j))
            {
                s[i + j * matrix.nrloc()] = 1.0;
                h[i + j * matrix.nrloc()] = matrix.irglb(i) + 1.0;
            }
        }
    }
    for (int j = 0; j < full.ncloc(); ++j)
    {
        for (int i = 0; i < full.nrloc(); ++i)
        {
            previous[i + j * full.nrloc()] = Complex(full.irglb(i) + 1, full.icglb(j) + 1);
        }
    }
    module_rt::solve_propagation(matrix, full, 6, n, 0.01, s.data(), h.data(), previous.data(), reference.data());
    std::vector<Complex> weighted;
    std::vector<Complex> density(matrix.size());
    const std::vector<std::vector<int>> sets{{0}, {0, 1, 2}, {1, 3, 4, 5}, {}, {0, 2}};
    for (const std::vector<int>& indices : sets)
    {
        module_rt::OccupiedBands active;
        active.indices = indices;
        module_rt::SelectedBands batch;
        for (int band : indices)
        {
            active.weights.push_back(0.125 * (band + 1));
        }
        std::vector<Complex> history(previous);
        batch.bind(active, full, history.data());
        const std::vector<Complex> frozen(history);
        std::vector<double> energies(6, 0.0);
        for (int attempt = 0; attempt < 2; ++attempt)
        {
            batch.bind(active, full, history.data());
            if (!indices.empty())
            {
                const int width = indices.size();
                EXPECT_EQ(batch.wfc.ncglb(), width);
                module_rt::solve_propagation(matrix, batch.wfc, width, n, 0.01, s.data(), h.data(),
                                             history.data(), batch.trial(current.data()));
                std::fill_n(batch.energies(energies.data()), width, 3.0);
            }
            batch.finish_energies(active, energies.data());
            batch.density(active, matrix, current.data(), density.data(), weighted);
            EXPECT_EQ(history, frozen);
            if (attempt == 0 && !indices.empty())
            {
                std::fill_n(batch.trial(current.data()), batch.wfc.size(), Complex(-100));
            }
        }
        batch.accept(active, full, current.data(), history.data());
        // The next interval must reuse the compact history, even for a gapped set.
        batch.bind(active, full, history.data());
        for (int j = 0; j < batch.wfc.ncloc(); ++j)
        {
            const int band = indices[batch.wfc.icglb(j)];
            for (int i = 0; i < batch.wfc.nrloc(); ++i)
            {
                const int row = batch.wfc.irglb(i);
                const Complex phase(0, 0.0025 * (row + 1) / ModuleBase::AU_to_FS);
                const Complex value = Complex(row + 1, band + 1) * (1.0 - phase) / (1.0 + phase);
                EXPECT_NEAR(std::abs(history[i + j * batch.wfc.nrloc()] - value), 0.0, 1e-13);
            }
        }
        for (int j = 0; j < matrix.ncloc(); ++j)
        {
            const int col = matrix.icglb(j);
            for (int i = 0; i < matrix.nrloc(); ++i)
            {
                const int row = matrix.irglb(i);
                Complex expected = 0.0;
                for (int band : indices)
                {
                    const double dt = 0.0025 / ModuleBase::AU_to_FS;
                    const Complex r(0, dt * (row + 1));
                    const Complex c(0, dt * (col + 1));
                    const Complex left = Complex(row + 1, band + 1) * (1.0 - r) / (1.0 + r);
                    const Complex right = Complex(col + 1, band + 1) * (1.0 - c) / (1.0 + c);
                    expected += 0.125 * (band + 1) * left * std::conj(right);
                }
                EXPECT_NEAR(std::abs(density[i + j * matrix.nrloc()] - expected), 0.0, 1e-12);
            }
        }
        for (int j = 0; j < full.ncloc(); ++j)
        {
            const int band = full.icglb(j);
            const bool kept = std::find(indices.begin(), indices.end(), band) != indices.end();
            const double energy = kept ? 3.0 : 0.0;
            EXPECT_EQ(energies[band], energy);
            for (int i = 0; i < full.nrloc(); ++i)
            {
                const int pos = i + j * full.nrloc();
                const Complex expected = kept ? reference[pos] : Complex(0);
                EXPECT_NEAR(std::abs(current[pos] - expected), 0.0, 1e-13);
            }
        }
    }
}

int main(int argc, char** argv)
{
    int nproc = 1;
    int nthread = 1;
    int rank = 0;
    Parallel_Global::read_pal_param(argc, argv, nproc, nthread, rank);
#ifdef __MPI
    // This numerical test creates no application pools; the shared finalizer owns these handles.
    POOL_WORLD = MPI_COMM_NULL;
    KP_WORLD = MPI_COMM_NULL;
    INT_BGROUP = MPI_COMM_NULL;
    BP_WORLD = MPI_COMM_NULL;
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return result;
}
