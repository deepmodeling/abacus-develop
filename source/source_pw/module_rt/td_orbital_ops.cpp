#include "source_pw/module_rt/td_orbital_ops.h"
#include "source_base/module_container/ATen/core/tensor_reserve.h"

#include "source_base/parallel_device.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_hsolver/module_linalg/kernels/linear_op.h"
#include "source_hsolver/module_linalg/orb_buffer.h"
#include "source_pw/module_rt/pt_common.h"

#include <iomanip>
#include <iostream>
#include <sstream>

namespace hsolver
{
template <typename T, typename Device>
TDOrbOps<T, Device>::TDOrbOps(
    int npol,
    OrthMethod orth_method,
    bool out_stat,
    const std::vector<int> &global_k,
    const diag_comm_info &comm,
    std::ostream &log)
    : comm_(comm), npol_(npol), orth_method_(orth_method), out_stat_(out_stat), global_k_(global_k), algebra_(comm),
      orthonormal_(comm, algebra_), log_(log), band_products_(comm, 9)
{
    log_ << " PW RT-TDDFT orthonormalization: " << orth_method_name(orth_method_) << '\n';
}

template <typename T, typename Device>
void TDOrbOps<T, Device>::prepare_buffers(int nbands, int nbasis)
{
    const int64_t size = static_cast<int64_t>(nbands) * nbasis;
    ct::reserve_buffer<T, Device>(&clean_, size);
    ct::reserve_buffer<T, Device>(&hpsi_, size);
}

template <typename T, typename Device>
bool TDOrbOps<T, Device>::correct(
    psi::Psi<T, Device> *current,
    int step,
    int iter,
    bool detailed_output)
{
    if (out_stat_)
    {
        // Initial diagnostics describe only the latest SCF state.
        if (step == 0)
        {
            orth_stats_ = TDOrthStats();
        }
        orth_norms_.resize(current->get_nk());
    }
    zero_padding(current);
    const int ld = current->get_nbasis();
    const int bands = current->get_nbands();
    bool changed = false;
    for (int ik = 0; ik < current->get_nk(); ++ik)
    {
        current->fix_k(ik);
        const int dim = orb_dim({ld, current->get_ngk(ik), npol_, bands});
        ModuleBase::timer::Scope timer("TDOrbOps", "correct_orbitals");
        const OrthResult result = orthonormal_.apply(current->get_pointer(), ld, dim, bands, orth_method_, out_stat_);
        record_orth(result, ik, step, iter);
        changed = changed || result.status == OrthStatus::accepted;
        if (detailed_output && result.gram_checked)
        {
            const int evolution_step = step + 1;
            std::ostringstream record;
            record << std::scientific << std::setprecision(6) << " PW RT-TDDFT orth: evolution_step=" << evolution_step
                   << " scf_iter=" << iter << " global_k=" << global_k_.at(ik) + 1
                   << " requested=" << orth_method_name(orth_method_) << " orth_before=" << result.before
                   << " orth_after=" << result.after << '\n';
            log_ << record.str();
        }
    }
    return changed;
}

template <typename T, typename Device>
void TDOrbOps<T, Device>::cal_band_energy(
    HSOperator<T, Device> &op, const psi::Psi<T, Device> &current, ModuleBase::matrix *energies)
{
    ModuleBase::timer::start("TDOrbOps", "cal_band_energy");
    for (int ik = 0; ik < current.get_nk(); ++ik)
    {
        cal_band_k(op, current, ik, energies);
    }
    ModuleBase::timer::end("TDOrbOps", "cal_band_energy");
}

template <typename T, typename Device>
T *TDOrbOps<T, Device>::cal_band_k(
    HSOperator<T, Device> &op,
    const psi::Psi<T, Device> &current,
    int ik,
    ModuleBase::matrix *energies)
{
    const int ld = current.get_nbasis();
    const int bands = current.get_nbands();
    const OrbLayout layout{ld, current.get_ngk(ik), npol_, bands};
    prepare_buffers(bands, ld);
    op.update_k(ik);
    current.fix_k(ik);
    const T *wave = clean_orbs<T, Device>(current.get_pointer(), layout, &clean_);
    T *image = hpsi_.template data<T>();
    op.hpsi(wave, image, ld, bands);
    if (npol_ == 2)
    {
        zero_pad<T, Device>(image, layout);
    }
    if (energies != nullptr)
    {
        band_dots_.resize(bands);
        band_products_.dot(ld, orb_dim(layout), bands, wave, image, band_dots_.data());
        for (int band = 0; band < bands; ++band)
        {
            (*energies)(ik, band) = std::real(band_dots_[band]);
        }
    }
    return image;
}

template <typename T, typename Device>
void TDOrbOps<T, Device>::accum_deriv_k(
    const psi::Psi<T, Device> &current,
    const ModuleBase::matrix &wg,
    T *image,
    std::array<double, 2> *deriv)
{
    ModuleBase::timer::Scope timer("TDOrbOps", "accum_deriv_k");
    const int ik = current.get_current_k();
    const int ld = current.get_nbasis();
    const int bands = current.get_nbands();
    const OrbLayout layout{ld, current.get_ngk(ik), npol_, bands};
    const int dim = orb_dim(layout);
    const T *wave = clean_orbs<T, Device>(current.get_pointer(), layout, &clean_);

    // Reduce only the energy matrix within the pool. Both norms still refer to local plane waves.
    using Wide = std::complex<double>;
    ct::reserve_buffer<Wide, Device>(&deriv_dots_, 2 * bands);
    Wide *dots = deriv_dots_.data<Wide>();
    linear_op<T, Device> kernels;
    kernels.wide_dots(ld, dim, bands, 1, 0, image, image, dots);
    const ct::Tensor energy = algebra_.cross_tensor(ld, dim, bands, bands, wave, image);
    const pt::Groups groups = pt::group_bands(wg, ik);
    pt_project(algebra_, layout, groups, energy, wave, image);
    kernels.wide_dots(ld, dim, bands, 1, 0, image, image, dots + bands);

    const ct::Tensor host = deriv_dots_.to_device<ct::DEVICE_CPU>();
    const Wide *norms = host.data<Wide>();
    for (int ib = 0; ib < bands; ++ib)
    {
        // H psi is in Ry, so its squared norm carries a factor of 1/4 in Hartree units.
        const double weight = 0.25 * wg(ik, ib);
        (*deriv)[0] += weight * norms[ib].real();
        (*deriv)[1] += weight * norms[bands + ib].real();
    }
}

template <typename T, typename Device>
std::vector<std::complex<double>> TDOrbOps<T, Device>::cal_eij(
    HSOperator<T, Device> &op, const psi::Psi<T, Device> &current, const int ik)
{
    ModuleBase::timer::start("TDOrbOps", "cal_eij");
    const int nband = current.get_nbands();
    const int ld = current.get_nbasis();
    const int npw = current.get_ngk(ik);
    prepare_buffers(nband, ld);
    op.update_k(ik);
    current.fix_k(ik);
    const OrbLayout layout{ld, npw, npol_, nband};
    const T *psi = clean_orbs<T, Device>(current.get_pointer(), layout, &clean_);
    T *hpsi = hpsi_.template data<T>();
    const ct::Tensor energy = orbital_hmat(op, layout, algebra_, psi, hpsi);
    const std::complex<double> *values = energy.data<std::complex<double>>();
    std::vector<std::complex<double>> result(values, values + energy.NumElements());
    ModuleBase::timer::end("TDOrbOps", "cal_eij");
    return result;
}

template <typename T, typename Device>
void TDOrbOps<T, Device>::reset_orth_stats()
{
    if (out_stat_)
    {
        orth_stats_ = TDOrthStats();
    }
}

template <typename T, typename Device>
void TDOrbOps<T, Device>::record_orth(
    const OrthResult &result,
    int ik,
    int istep,
    int iter)
{
    if (result.status == OrthStatus::failed)
    {
        report_orth_failure(result, ik, istep, iter);
    }
    report_orth_warning(result, ik, istep, iter);
    if (out_stat_)
    {
        orth_norms_[ik] = result.norms;
        if (result.gram_checked)
        {
            orth_stats_.before = std::max(orth_stats_.before, result.before);
            orth_stats_.after = std::max(orth_stats_.after, result.after);
        }
    }
}

template <typename T, typename Device>
void TDOrbOps<T, Device>::report_orth_failure(
    const OrthResult &result,
    int ik,
    int istep,
    int iter) const
{
    const char *stage = istep == 0 ? "initialization" : "propagation";
    std::ostringstream message;
    const int evolution_step = istep + 1;
    message << std::setprecision(16) << " PW RT-TDDFT orbital validation failed (" << stage
            << "): evolution_step=" << evolution_step << " scf_iter=" << iter << " global_k=" << global_k_.at(ik) + 1
            << " requested=" << orth_method_name(orth_method_) << '\n'
            << "   last_attempted=" << orth_method_name(result.actual) << " passes=" << result.passes
            << " fallbacks=" << result.fallbacks << '\n'
            << "   " << orth_failure_name(result.failure) << "; " << result.reason;
    if (result.gram_checked)
    {
        message << '\n'
                << "   before=" << result.before << " after=" << result.after << " tolerance=" << orth_tolerance<T>();
    }
    // stdout is disabled on non-world-root ranks; a failing pool must still report its error.
    const std::string text = message.str();
    if (comm_.rank == 0)
    {
        std::cerr << text << std::endl;
    }
#ifdef __MPI
    // Let the pool root flush its diagnostic before another rank's exit stops the MPI job.
    double diagnostic_written = 1.0;
    Parallel_Common::bcast_data(&diagnostic_written, 1, comm_.comm, 0);
#endif
    ModuleBase::WARNING_QUIT("TDOrbOps", text);
}

template <typename T, typename Device>
void TDOrbOps<T, Device>::report_orth_warning(
    const OrthResult &result,
    int ik,
    int istep,
    int iter)
{
    unsigned int events = 0;
    if (result.fallbacks > 0)
    {
        events |= 1;
    }
    if (result.rejected > 0)
    {
        events |= 2;
    }
    const unsigned int fresh_events = events & ~warned_events_;
    if (fresh_events == 0)
    {
        return;
    }
    warned_events_ |= events;
    const int evolution_step = istep + 1;
    std::ostringstream message;
    message << std::setprecision(16) << " PW RT-TDDFT orbital warning: evolution_step=" << evolution_step
            << " scf_iter=" << iter;
    message << " global_k=" << global_k_.at(ik) + 1;
    message << " requested=" << orth_method_name(orth_method_) << '\n'
            << "   before=" << result.before << " after=" << result.after << " tolerance=" << orth_tolerance<T>()
            << '\n'
            << "   ";
    message << "last_attempted=" << orth_method_name(result.actual) << ". ";
    if (fresh_events & 1)
    {
        message << "A fallback was attempted. ";
    }
    if (fresh_events & 2)
    {
        message << "A candidate was rejected. ";
    }
    message << "The retained state satisfies the tolerance." << '\n'
            << "   " << result.reason << '\n'
            << "   Further events of these types in this pool are suppressed for this electronic evolution step.";
    const std::string text = message.str();
    // Each rank records its warning; the pool root writes the shared stderr once.
    if (comm_.rank == 0)
    {
        std::cerr << text << std::endl;
    }
    log_ << text << std::endl;
}

template <typename T, typename Device>
void TDOrbOps<T, Device>::zero_padding(psi::Psi<T, Device> *current)
{
    ModuleBase::timer::start("TDOrbOps", "zero_padding");
    if (npol_ != 2)
    {
        ModuleBase::timer::end("TDOrbOps", "zero_padding");
        return;
    }
    const int old_k = current->get_current_k();
    for (int ik = 0; ik < current->get_nk(); ++ik)
    {
        current->fix_k(ik);
        const int npw = current->get_ngk(ik);
        const int ld = current->get_nbasis();
        const int bands = current->get_nbands();
        const OrbLayout layout{ld, npw, npol_, bands};
        zero_pad<T, Device>(current->get_pointer(), layout);
    }
    current->fix_k(old_k);
    ModuleBase::timer::end("TDOrbOps", "zero_padding");
}

template <typename T, typename Device>
void TDOrbOps<T, Device>::check_initial(const psi::Psi<T, Device> &current, int iter)
{
    ModuleBase::timer::start("TDOrbOps", "check_initial");
    const bool full_gram = orth_enabled();
    const int ld = current.get_nbasis();
    const int bands = current.get_nbands();
    prepare_buffers(bands, ld);
    if (out_stat_)
    {
        orth_norms_.resize(current.get_nk());
    }
    for (int ik = 0; ik < current.get_nk(); ++ik)
    {
        current.fix_k(ik);
        const int npw = current.get_ngk(ik);
        const OrbLayout layout{ld, npw, npol_, bands};
        const int dim = orb_dim(layout);
        const T *data = clean_orbs<T, Device>(current.get_pointer(), layout, &clean_);
        const OrthResult result =
            orthonormal_.inspect(data, current.get_nbasis(), dim, current.get_nbands(), full_gram, out_stat_);
        record_orth(result, ik, 0, iter);
    }
    ModuleBase::timer::end("TDOrbOps", "check_initial");
}

template <typename T, typename Device>
double TDOrbOps<T, Device>::wave_electrons(const ModuleBase::matrix &occupations) const
{
    double electrons = 0.0;
    for (std::size_t ik = 0; ik < orth_norms_.size(); ++ik)
    {
        for (std::size_t band = 0; band < orth_norms_[ik].size(); ++band)
        {
            electrons += occupations(ik, band) * orth_norms_[ik][band];
        }
    }
    return electrons;
}

template class TDOrbOps<std::complex<float>, base_device::DEVICE_CPU>;
template class TDOrbOps<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class TDOrbOps<std::complex<float>, base_device::DEVICE_GPU>;
template class TDOrbOps<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace hsolver
