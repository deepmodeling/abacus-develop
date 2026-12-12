#include "source_base/parallel_comm.h"
#include "source_base/parallel_device.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_pw/module_pwdft/op_pw_exx.h"

#include <limits>

namespace hamilt
{
namespace
{
// The BLAS vector length and MPI reduction count are both signed integers.
int ace_matrix_size(const int rows, const int cols)
{
    const std::size_t count = static_cast<std::size_t>(rows) * cols;
    if (count > std::numeric_limits<int>::max())
    {
        ModuleBase::WARNING_QUIT("OperatorEXXPW", "ACE matrix exceeds the BLAS or MPI element count limit");
    }
    return static_cast<int>(count);
}
} // namespace

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::act_op_ace(
    const int ik,
    const int nbands,
    const int nbasis,
    const T *tmpsi_in,
    T *tmhpsi) const
{
    ModuleBase::timer::start("OperatorEXXPW", "act_op_ace");
    const int nsrc = source_wg_.nc;
    const std::size_t offset = static_cast<std::size_t>(ik) * nsrc * wfcpw->npwk_max;
    const T *xi = ace_xi_.data<T>() + offset;
    if (xi_psi_.shape().dim_size(0) != nbands || xi_psi_.shape().dim_size(1) != nsrc)
    {
        xi_psi_.resize({nbands, nsrc});
    }
    T *xi_psi = xi_psi_.data<T>();
    const T one = 1.0;
    const T zero = 0.0;
    const T minus_one = -1.0;

    // Project each target wavefunction onto the ACE orbitals, C = Ξ† Ψ_tgt.
    // Sum the plane-wave contributions across the pool for each (projector, target band) pair.
    gemm_complex_op()('N', 'N', nsrc, nbands, nbasis, &one, xi, nsrc, tmpsi_in, nbasis, &zero, xi_psi, nsrc);
#ifdef __MPI
    Parallel_Common::reduce_dev<T, Device>(xi_psi, ace_matrix_size(nsrc, nbands), POOL_WORLD);
#endif
    // Add the separable exchange contribution H_ACE Ψ_tgt = -Ξ C to HΨ_tgt (Eq. 15).
    // The conjugate transpose recovers the projector kets from the stored bras.
    gemm_complex_op()('C', 'N', nbasis, nbands, nsrc, &minus_one, xi, nsrc, xi_psi, nsrc, &one, tmhpsi, nbasis);

    ModuleBase::timer::end("OperatorEXXPW", "act_op_ace");
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::construct_ace()
{
    ModuleBase::timer::start("OperatorEXXPW", "construct_ace");
    const int nbands = source_wg_.nc;
    const int nbasis = wfcpw->npwk_max;
    const int matrix_size = ace_matrix_size(nbands, nbands);
    ace_xi_.resize({wfcpw->nks, nbasis, nbands});
    hpsi_.resize({nbands, nbasis});
    ace_m_.resize({nbands, nbands});
    ace_l_.resize({nbands, nbands});
    T *hpsi = hpsi_.data<T>();
    T *m = ace_m_.data<T>();
    T *l = ace_l_.data<T>();
    const T one = 1.0;
    const T zero = 0.0;
    const T minus_one = -1.0;

    // Clear inactive spin channels and padding beyond each k point's plane waves.
    setmem_complex_op()(ace_xi_.data<T>(), 0, ace_xi_.NumElements());

    const int nk_max = kv->para_k.get_max_nks_pool();
    const int nspin_fac = nspin_ == 2 ? 2 : 1;
    for (int ispin = 0; ispin < nspin_fac; ispin++)
    {
        const int nks_per_spin = wfcpw->nks / nspin_fac;
        int has_source = 0;
        for (int iq = 0; iq < nks_per_spin; ++iq)
        {
            const int iq_spin = iq + ispin * nks_per_spin;
            for (int ib = 0; ib < nbands; ++ib)
            {
                if (source_wg_(iq_spin, ib) >= 1e-12)
                {
                    has_source = 1;
                }
            }
        }
        Parallel_Reduce::reduce_max(has_source);
        // An empty spin channel has zero exchange; keep its cleared ACE orbitals.
        // All pools must agree before entering the source-orbital collectives.
        if (has_source == 0)
        {
            continue;
        }

        for (int ik0 = 0; ik0 < nk_max; ik0++)
        {
            const bool has_kpoint = ik0 < nks_per_spin;
            // Use an out-of-range sentinel on idle pools. They still enter the
            // same q-point collectives, but never access local k-point data.
            const int ik = has_kpoint ? ik0 + ispin * nks_per_spin : wfcpw->nks;
            const T *p_psi = has_kpoint ? get_pw(ik, 0) : nullptr;
            // Apply exact exchange to the source orbitals at this k point, H_EXX Ψ_src = W (Eq. 10).
            // ACE must reproduce this action on their span, H_ACE Ψ_src = W (Eq. 11).
            setmem_complex_op()(hpsi, 0, hpsi_.NumElements());
            act_op_kpar(ik, nbands, nbasis, p_psi, hpsi, ispin, has_kpoint);
            if (!has_kpoint)
            {
                continue;
            }

            const int npwk = wfcpw->npwk[ik];
            // Project exchange into the source orbital basis, Ψ_src† W = M (after Eq. 13).
            gemm_complex_op()('C', 'N', nbands, nbands, npwk, &one, p_psi, nbasis, hpsi, nbasis, &zero, m, nbands);
#ifdef __MPI
            Parallel_Common::reduce_dev<T, Device>(m, matrix_size, POOL_WORLD);
#endif
            // Exchange is negative semidefinite. Factor -M = L L† on the construction subspace.
            setmem_complex_op()(l, 0, matrix_size);
            axpy_complex_op()(matrix_size, &minus_one, m, 1, l, 1);
            lapack_potrf()('L', nbands, l, nbands);
            // Clear the unused upper triangle before inverting L in place for the dense GEMM below.
            for (int i = 0; i < nbands; ++i)
            {
                setmem_complex_op()(l + i * nbands, 0, i);
            }
            lapack_trtri()('L', 'N', nbands, l, nbands);

            // The ACE projector kets are Ξ = W (L^(-1))† (Eq. 14).
            // Store their bras as rows of Ξ† = L^(-1) W†.
            T *xi = ace_xi_.data<T>() + static_cast<std::size_t>(ik) * nbands * nbasis;
            gemm_complex_op()('N', 'C', nbands, npwk, nbands, &one, l, nbands, hpsi, nbasis, &zero, xi, nbands);
        }
    }

    ModuleBase::timer::end("OperatorEXXPW", "construct_ace");
}

// Explicit instantiation for members defined in this translation unit.
template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif

} // namespace hamilt
