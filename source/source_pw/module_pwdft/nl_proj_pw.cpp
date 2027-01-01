#include "source_pw/module_pwdft/nl_proj_pw.h"

#include "source_base/module_container/ATen/core/tensor_reserve.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include <algorithm>
#include <limits>

namespace hamilt
{
template <typename Real, typename Device>
NLProjPW<Real, Device>::NLProjPW(const UnitCell &cell, const ModulePW::PW_Basis_K &basis, const pseudopot_cell_vnl &pp)
    : cell_(cell), basis_(basis), pp_(pp)
{
}

template <typename Real, typename Device>
void NLProjPW<Real, Device>::select(
    const std::vector<ModuleBase::Vector3<double>> &tau, const std::vector<ModuleBase::Vector3<double>> &vel,
    const ModuleBase::Vector3<double> &a)
{
    if (tau.size() != static_cast<size_t>(cell_.nat) || (!vel.empty() && vel.size() != tau.size()))
    {
        ModuleBase::WARNING_QUIT("NLProjPW", "Sample positions and velocities must match the atom count.");
    }

    // Reuse an exact physical sample and move it to the most recently used end of the cache.
    for (size_t next = samples_.size(); next > 0; --next)
    {
        const size_t i = next - 1;
        const std::unique_ptr<Sample> &sample = samples_[i];
        if (sample->a == a && sample->tau == tau && sample->vel == vel)
        {
            std::rotate(samples_.begin() + i, samples_.begin() + i + 1, samples_.end());
            return;
        }
    }

    std::unique_ptr<Sample> sample;
    constexpr size_t capacity = 4;
    if (samples_.size() < capacity)
    {
        sample.reset(new Sample);
    }
    else
    {
        // Selection keeps the active sample last. Recycle the least recently used slot.
        sample = std::move(samples_.front());
        samples_.erase(samples_.begin());
    }

    // A reused slot keeps its buffers but invalidates projectors for every k point.
    sample->tau = tau;
    sample->vel = vel;
    sample->a = a;
    sample->phase.prep(cell_, pp_.psf->phase_grid(), tau);
    sample->beta.resize(basis_.nks);
    sample->version.assign(basis_.nks, std::numeric_limits<size_t>::max());
    samples_.push_back(std::move(sample));
}

template <typename Real, typename Device>
const std::complex<Real> *NLProjPW<Real, Device>::phases(const int &ik)
{
    if (samples_.empty())
    {
        ModuleBase::WARNING_QUIT("NLProjPW", "Select an atomic sample before evaluating projectors.");
    }
    const int64_t size = static_cast<int64_t>(cell_.nat) * basis_.npwk[ik];
    ct::reserve_buffer<Complex, Device>(&sk_, size);
    Complex *sk = sk_.template data<Complex>();
    samples_.back()->phase.cal_sk(basis_, ik, sk);
    return sk;
}

template <typename Real, typename Device>
const ct::Tensor &NLProjPW<Real, Device>::beta(int ik)
{
    if (samples_.empty())
    {
        ModuleBase::WARNING_QUIT("NLProjPW", "Select an atomic sample before evaluating projectors.");
    }
    Sample &active = *samples_.back();
    ct::Tensor &buffer = active.beta.at(ik);
    if (active.version[ik] != pp_.table_version())
    {
        // A previous endpoint can still use this block when the slot or the radial table changes.
        if (!buffer.buffer().ref_count_is_one())
        {
            buffer = ct::Tensor();
        }
        const int64_t size = static_cast<int64_t>(pp_.nkb) * basis_.npwk_max;
        ct::reserve_buffer<Complex, Device>(&buffer, size);
        const Complex *sk = phases(ik);
        pp_.build_vnl(
            static_cast<Device *>(nullptr), cell_, ik, active.a, active.vel, sk, buffer.data<Complex>(),
            basis_.npwk_max);
        active.version[ik] = pp_.table_version();
    }
    return buffer;
}

template class NLProjPW<float, base_device::DEVICE_CPU>;
template class NLProjPW<double, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class NLProjPW<float, base_device::DEVICE_GPU>;
template class NLProjPW<double, base_device::DEVICE_GPU>;
#endif
} // namespace hamilt
