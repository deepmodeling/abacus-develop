#ifndef ELECOND_CONTRACT_H
#define ELECOND_CONTRACT_H

#include "source_base/kernels/math_kernel_op.h"

#include <complex>
#include <cstddef>

namespace elecond
{
//! Contract <levc | v_psi_dir> over all spinor components into a column-major nbands x nbands matrix.
//! Both levc and v_psi_dir use row stride nbasis = npol * npwk_max with component s at offset s * npwk_max.
template <typename FPTYPE, typename Device>
inline void contract_velocity_direction(
    const int nbands,
    const int npol,
    const int npw,
    const int npwk_max,
    const std::complex<FPTYPE> *levc,
    const std::complex<FPTYPE> *v_psi_dir,
    std::complex<FPTYPE> *pij_d)
{
    const int nbasis = npol * npwk_max;
    const std::complex<FPTYPE> one(1.0, 0.0);
    const std::complex<FPTYPE> zero(0.0, 0.0);
    for (int s = 0; s < npol; ++s)
    {
        const std::size_t offset = static_cast<std::size_t>(s) * npwk_max;
        const std::complex<FPTYPE> *bra = levc + offset;
        const std::complex<FPTYPE> *ket = v_psi_dir + offset;
        const std::complex<FPTYPE> *beta = s == 0 ? &zero : &one;
        ModuleBase::gemm_op<std::complex<FPTYPE>, Device>()(
            'C', 'N', nbands, nbands, npw, &one, bra, nbasis, ket, nbasis, beta, pij_d, nbands);
    }
}
} // namespace elecond

#endif // ELECOND_CONTRACT_H
