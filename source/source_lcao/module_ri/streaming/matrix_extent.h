#ifndef ABACUS_RIRS_MATRIX_EXTENT_H
#define ABACUS_RIRS_MATRIX_EXTENT_H

#include <algorithm>
#include <climits>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace rirs
{
static_assert(sizeof(std::size_t) >= 8, "RI-RS requires 64-bit matrix indexing");

// Multiply independent extents before allocating a buffer or converting to bytes.
inline std::size_t checked_product(std::size_t count, std::size_t stride)
{
    if (stride && count > std::numeric_limits<std::size_t>::max() / stride)
        throw std::overflow_error("RI-RS buffer size exceeds address space");
    return count * stride;
}

// Check a single axis at LP64 BLACS, local solver and quadrature boundaries.
inline int dimension(std::size_t length)
{
    if (length > INT_MAX) throw std::overflow_error("RI-RS matrix dimension exceeds INT_MAX");
    return static_cast<int>(length);
}

// Split consecutive elements without narrowing a total count or splitting a complex pair.
template<class Operation>
void matrix_chunks(std::size_t count, int components, Operation operation)
{
    if (components <= 0) throw std::invalid_argument("RI-RS invalid component count");
    const std::size_t limit = INT_MAX / components;
    for (std::size_t first = 0; first < count;)
    {
        const int length = static_cast<int>(std::min(limit, count - first));
        operation(first, length);
        first += length;
    }
}
} // namespace rirs
#endif
