#ifndef EXX_ROTATE_OP_H
#define EXX_ROTATE_OP_H

//! @file exx_rotate_op.h
//! @brief CPU and CUDA kernels for real-space complex conjugation and crystal-symmetry
//!        rotation of PW EXX source orbitals from IBZ representatives to full-BZ k-points.

#include "source_base/matrix3.h"
#include "source_base/vector3.h"

#include <cstddef>

namespace hamilt
{
//! Real-space symmetry operation parameters mapping a representative IBZ state to a full-BZ state.
struct ExxRotateParams
{
    ModuleBase::Matrix3 gmatrix;
    ModuleBase::Vector3<double> gtrans;
    ModuleBase::Vector3<double> rep_kvec_d;
    ModuleBase::Vector3<double> full_kvec_d;
    bool time_reversal = false;
};

//! Complex-conjugate one local 3D real-space orbital box (supports in-place in == out).
template <typename T, typename Device>
void exx_conj_real(const T* in, T* out, std::size_t nxyz);

//! Rotate one local 3D real-space orbital box (nx, ny, nz) from representative to full-BZ state.
//! Requires in != out and a symmetry-compatible (nx, ny, nz) grid.
template <typename T, typename Device>
void exx_rot_real(
    int nx,
    int ny,
    int nz,
    const ExxRotateParams& params,
    const T* in,
    T* out);

} // namespace hamilt

#endif // EXX_ROTATE_OP_H
