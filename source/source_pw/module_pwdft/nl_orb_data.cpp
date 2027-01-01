#include "source_pw/module_pwdft/nl_orb_data.h"
#include "source_base/module_container/ATen/core/tensor_reserve.h"
#include "source_base/module_device/memory_op.h"

#include <utility>

namespace hamilt
{
NLOrbData NLOrbData::sample(const NLCoupling &coupling, const Vec &a, std::vector<Vec> velocities)
{
    NLOrbData data;
    data.shift_ = coupling.hamilt_shift(a);
    data.force_shift_ = coupling.force_shift(a);
    data.velocities_ = std::move(velocities);
    return data;
}

bool NLOrbData::reuse_for_force() const
{
    // Position forces act on double-precision orbitals, even for single-precision propagation.
    return has_overlaps() && shift_ == force_shift_ && coeff_.front().data_type() == ct::DataType::DT_COMPLEX_DOUBLE;
}

template <typename Real, typename Device>
std::complex<Real> *NLOrbProjector<Real, Device>::project_k(
    const UnitCell &cell,
    NLProjPW<Real, Device> &projectors,
    int spin,
    const psi::Psi<Complex, Device> &wave,
    const Complex *overlap,
    int order,
    NLOrbData *result)
{
    const int ik = wave.get_current_k();
    const int ld = basis_.npwk_max;
    const int cols = wave.get_nbands() * wave.get_npol();
    const int ngrad = order > 0 ? 3 : 0;
    if (!result->has_overlaps())
    {
        result->ld_ = ld;
        result->cols_ = cols;
        result->nkb_ = pp_.nkb;
        result->ngrad_ = ngrad;
        result->coeff_.resize(basis_.nks);
        result->beta_.resize(basis_.nks);
    }

    const ct::Tensor &beta = projectors.beta(ik);
    Complex *grad = nullptr;
    if (order > 0)
    {
        // Three gradients followed by six Hessians for the velocity-dependent force.
        const int64_t size = static_cast<int64_t>(ld) * pp_.nkb * (order == 2 ? 9 : 3);
        ct::reserve_buffer<Complex, Device>(&deriv_, size);
        grad = deriv_.data<Complex>();
        gradients_.cal_deriv_phase(
            &pp_, cell, basis_, ik, result->shift_, result->velocities_, order, projectors.phases(ik), grad);
    }

    // H psi optionally supplies the reduced beta overlaps. Only the pool root contracts with D.
    const int ncomp = basis_.poolrank == 0 ? 1 + ngrad : 0;
    Complex *coeff = work_.project(
        beta.data<Complex>(), grad, wave.get_pointer(), basis_.npwk[ik], ld, pp_.nkb, cols, ngrad, ncomp, overlap);
    work_.contract(cell, pp_, spin, cols, wave.get_npol(), ngrad, ncomp, Real(0.5), basis_, coeff, overlap != nullptr);

    const int64_t count = (1 + ngrad + ncomp) * result->block_size();
    ct::Tensor &buffer = result->coeff_.at(ik);
    ct::reserve_buffer<Complex, Device>(&buffer, count);
    base_device::memory::synchronize_memory_op<Complex, Device, Device>()(buffer.data<Complex>(), coeff, count);
    result->beta_.at(ik).CopyFrom(beta);
    return grad;
}

template class NLOrbProjector<float, base_device::DEVICE_CPU>;
template class NLOrbProjector<double, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class NLOrbProjector<float, base_device::DEVICE_GPU>;
template class NLOrbProjector<double, base_device::DEVICE_GPU>;
#endif
} // namespace hamilt
