#include "source_estate/module_dm/edm_tddft.h"
#include "source_base/module_external/ddla_context.h"
#include "source_base/parallel_reduce.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <complex>
#include <utility>
#include <vector>
#include <vector>

namespace
{
using Complex = std::complex<double>;

class MatrixHamiltonian
{
  public:
    explicit MatrixHamiltonian(const Parallel_Blkcyclic& distribution) : dist_(distribution)
    {
        h_.resize(dist_.size());
        s_.resize(dist_.size());
    }

    void updateHk(const int ik)
    {
        for (int col = 0; col < dist_.ncloc(); ++col)
        {
            for (int row = 0; row < dist_.nrloc(); ++row)
            {
                const int i = dist_.irglb(row);
                const int j = dist_.icglb(col);
                const int index = col * dist_.nrloc() + row;
                h_[index] = Complex(0.1 * std::cos(i + j + ik), 0.01 * (i - j) * (ik + 1));
                s_[index] = Complex(0.001 * std::cos(i + j + ik), 0.0001 * (i - j));
                if (i == j)
                {
                    s_[index] += 2.0 + 0.1 * ik;
                }
            }
        }
    }

    void matrix(ModuleBase::MatrixBlock<Complex>& h, ModuleBase::MatrixBlock<Complex>& s)
    {
        h.p = h_.data();
        h.row = dist_.nrloc();
        h.col = dist_.ncloc();
        h.desc = dist_.desc();
        s = h;
        s.p = s_.data();
    }

  private:
    const Parallel_Blkcyclic& dist_;
    std::vector<Complex> h_;
    std::vector<Complex> s_;
};

class EdmTddftTest : public testing::TestWithParam<std::pair<bool, bool>>
{
};

TEST_P(EdmTddftTest, MatchesNativeAcrossKPoints)
{
    const bool use_gpu = GetParam().first;
    const bool swapped = GetParam().second;
    const int n = 13;
    const int nk = 3;
    Parallel_Blkcyclic dist;
    dist.init(n, n, 2, MPI_COMM_WORLD, swapped);
    ModuleBase::DdlaContext context;
    context.bind(dist, use_gpu);
    MatrixHamiltonian hamiltonian(dist);
    double error = 0.0;
    double magnitude = 0.0;
    for (int k = 0; k < nk; ++k)
    {
        std::vector<Complex> dmk(std::max<std::size_t>(dist.size(), 1));
        for (int col = 0; col < dist.ncloc(); ++col)
        {
            for (int row = 0; row < dist.nrloc(); ++row)
            {
                const int i = dist.irglb(row);
                const int j = dist.icglb(col);
                const int index = col * dist.nrloc() + row;
                dmk[index] = Complex(0.03 * std::cos(i + j + k), 0.002 * (i - j));
            }
        }
        const std::vector<Complex> original = dmk;
        hamiltonian.updateHk(k);
        ModuleBase::MatrixBlock<Complex> h;
        ModuleBase::MatrixBlock<Complex> overlap;
        hamiltonian.matrix(h, overlap);
        ModuleBase::ComplexMatrix native;
        ModuleBase::ComplexMatrix selected;
        module_dm::edm_tddft(dist, h, overlap, dmk.data(), native);
        module_dm::edm_tddft(dist, h, overlap, dmk.data(), selected, &context);
        for (std::size_t i = 0; i < dist.size(); ++i)
        {
            error = std::max(error, std::abs(selected.c[i] - native.c[i]));
            magnitude = std::max(magnitude, std::abs(native.c[i]));
        }
        EXPECT_EQ(dmk, original);
    }
    Parallel_Reduce::reduce_max(error);
    Parallel_Reduce::reduce_max(magnitude);
    ASSERT_GT(magnitude, 1.0e-6);
    EXPECT_LT(error, 1.0e-12 * n);
}

#if DDLA_HAS_GPU
const auto modes = testing::Values(std::make_pair(false, false), std::make_pair(false, true),
                                  std::make_pair(true, false), std::make_pair(true, true));
#else
const auto modes = testing::Values(std::make_pair(false, false), std::make_pair(false, true));
#endif
INSTANTIATE_TEST_SUITE_P(Backends, EdmTddftTest, modes);
} // namespace
