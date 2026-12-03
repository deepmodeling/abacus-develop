#include <limits>
#include <stdexcept>

#include <gtest/gtest.h>

#include "source_base/matrix.h"

// Issue #8342: NLOCAL = 377884 makes NLOCAL^2 about 1.4e11, far above
// INT_MAX.  The helper must keep the product in size_t.
TEST(MatrixSize, LargeLcaoDimensionsDoNotOverflow)
{
    const std::size_t size = ModuleBase::matrix_size(377884, 377884);
    const std::size_t expected = static_cast<std::size_t>(377884) * 377884;
    EXPECT_EQ(size, expected);
    EXPECT_GT(size, static_cast<std::size_t>(std::numeric_limits<int>::max()));
}

TEST(MatrixSize, ZeroDimension)
{
    EXPECT_EQ(ModuleBase::matrix_size(0, 123), 0u);
    EXPECT_EQ(ModuleBase::matrix_size(123, 0), 0u);
}

TEST(MatrixSize, NegativeDimensionThrows)
{
    EXPECT_THROW(ModuleBase::matrix_size(-1, 10), std::length_error);
    EXPECT_THROW(ModuleBase::matrix_size(10, -1), std::length_error);
}

// A row-major index can overflow int even when the total element count is
// still small enough for some allocators, so indexing is separate from sizing.
TEST(MatrixIndex, LargeRowIndexDoesNotOverflow)
{
    const std::size_t index = ModuleBase::matrix_index(100000, 200000, 377884);
    const std::size_t expected = static_cast<std::size_t>(100000) * 377884 + 200000;
    EXPECT_EQ(index, expected);
}

TEST(MatrixIndex, RowMajorOrder)
{
    EXPECT_EQ(ModuleBase::matrix_index(0, 0, 4), 0u);
    EXPECT_EQ(ModuleBase::matrix_index(0, 3, 4), 3u);
    EXPECT_EQ(ModuleBase::matrix_index(2, 1, 4), 9u);
}

TEST(Matrix, ElementAccessUsesSizeTIndex)
{
    ModuleBase::matrix m(3, 4, true);
    m(2, 3) = 5.0;
    EXPECT_DOUBLE_EQ(m(2, 3), 5.0);
}

TEST(Matrix, NegativeConstructorThrows)
{
    EXPECT_THROW(ModuleBase::matrix m(-1, 4), std::length_error);
}

TEST(Matrix, CreateNegativeThrows)
{
    ModuleBase::matrix m;
    EXPECT_THROW(m.create(-1, 4), std::length_error);
}

TEST(Matrix, EmptyMatrixHasNoStorage)
{
    ModuleBase::matrix m(0, 4);
    EXPECT_EQ(m.nr, 0);
    EXPECT_EQ(m.nc, 4);
    EXPECT_EQ(m.c, nullptr);
}

// Squaring 1e200 overflows and squaring 1e-200 underflows to zero, so the
// norm must be accumulated without forming the squares directly.
TEST(MatrixNorm, LargeMagnitudeDoesNotOverflow)
{
    ModuleBase::matrix m(1, 1, true);
    m(0, 0) = 1.0e200;

    EXPECT_DOUBLE_EQ(m.norm(), 1.0e200);
}

TEST(MatrixNorm, SmallMagnitudeDoesNotUnderflow)
{
    ModuleBase::matrix m(1, 1, true);
    m(0, 0) = 1.0e-200;

    EXPECT_DOUBLE_EQ(m.norm(), 1.0e-200);
}

TEST(MatrixNorm, MixedMagnitudesKeepTheLargerOne)
{
    ModuleBase::matrix m(1, 2, true);
    m(0, 0) = 1.0e200;
    m(0, 1) = 1.0e-200;

    EXPECT_DOUBLE_EQ(m.norm(), 1.0e200);
}

namespace
{
void fill_pattern(ModuleBase::matrix& m, const double scale, const int modulus)
{
    const std::size_t size = ModuleBase::matrix_size(m.nr, m.nc);
    for (std::size_t i = 0; i < size; ++i)
    {
        m.c[i] = static_cast<double>(i % modulus) * scale;
    }
}
} // namespace

// Elementwise accumulation is bit-identical regardless of thread count, so
// the parallel path must match the serial operator+= exactly.
TEST(MatrixAddOpenmp, LargeMatrixMatchesSerial)
{
    const int nr = 1024;
    const int nc = 2048; // 2^21 elements, typical potential-matrix scale
    ModuleBase::matrix dst(nr, nc, false);
    ModuleBase::matrix src(nr, nc, false);
    ModuleBase::matrix reference(nr, nc, false);
    fill_pattern(dst, 0.25, 97);
    fill_pattern(src, 0.125, 89);
    fill_pattern(reference, 0.25, 97);

    reference += src;
    ModuleBase::matrix::add_openmp(dst, src);

    const std::size_t size = ModuleBase::matrix_size(nr, nc);
    for (std::size_t i = 0; i < size; ++i)
    {
        EXPECT_DOUBLE_EQ(dst.c[i], reference.c[i]);
    }
}

TEST(MatrixAddOpenmp, SmallMatrixMatchesSerial)
{
    ModuleBase::matrix dst(3, 4, false);
    ModuleBase::matrix src(3, 4, false);
    ModuleBase::matrix reference(3, 4, false);
    fill_pattern(dst, 0.25, 7);
    fill_pattern(src, 0.125, 5);
    fill_pattern(reference, 0.25, 7);

    reference += src;
    ModuleBase::matrix::add_openmp(dst, src);

    const std::size_t size = ModuleBase::matrix_size(3, 4);
    for (std::size_t i = 0; i < size; ++i)
    {
        EXPECT_DOUBLE_EQ(dst.c[i], reference.c[i]);
    }
}

TEST(MatrixAddOpenmp, EmptyDestinationIsNoOp)
{
    ModuleBase::matrix dst;
    ModuleBase::matrix src(2, 2, true);
    ModuleBase::matrix::add_openmp(dst, src);
    EXPECT_EQ(dst.c, nullptr);
}
