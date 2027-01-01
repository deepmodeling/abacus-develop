#ifndef HSOLVER_ORB_BUFFER_H
#define HSOLVER_ORB_BUFFER_H

#include "source_base/module_container/ATen/core/tensor.h"

namespace hsolver
{
/** @brief Column-major orbitals; spin components have ld/npol rows each. */
struct OrbLayout
{
    int ld;
    int npw;
    int npol;
    int bands;
};

//! Rows per orbital in dense algebra. Spinors include both zero-padded component blocks.
inline int orb_dim(const OrbLayout &layout) { return layout.npol == 2 ? layout.ld : layout.npw; }

/** @brief Clear all spin-component tails, including scalar-orbital padding. */
template <typename T, typename Device>
void zero_pad(T *data, const OrbLayout &layout);

/** @brief Borrow scalar orbitals and unpadded spinors directly.
 *  For padded spinors, copy ld * bands coefficients into scratch and clear the component tails.
 */
template <typename T, typename Device>
const T *clean_orbs(const T *input, const OrbLayout &layout, ct::Tensor *scratch);
} // namespace hsolver
#endif
