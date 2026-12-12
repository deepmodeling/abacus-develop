#include "source_pw/module_pwdft/exx_helper.h"
#include "source_base/global_variable.h"

#include <chrono>
#include <cmath>
#include <iostream>

template <typename T, typename Device>
void Exx_Helper<T, Device>::before_scf(
    const psi::Psi<T, Device> &psi, const ModuleBase::matrix &wg, hamilt::OperatorEXXPW<T, Device> *op_exx) const
{
    op_exx->first_iter = semilocal_stage_;
    op_exx->set_psi(psi, wg);
}

template <typename T, typename Device>
bool Exx_Helper<T, Device>::iter_finish(
    const psi::Psi<T, Device> &psi,
    const ModuleBase::matrix &wg,
    const int iter,
    const bool scf_converged,
    const bool separate_loop,
    const std::string &thr_type,
    const double ene_thr,
    const int hybrid_step,
    hamilt::OperatorEXXPW<T, Device> *op_exx)
{
    if (!separate_loop)
    {
        op_exx->set_psi(psi, wg);
        return false;
    }
    if (!scf_converged)
    {
        return false;
    }

    using Clock = std::chrono::steady_clock;
    const Clock::time_point start = Clock::now();
    const bool first_loop = semilocal_stage_;
    const bool use_energy = thr_type == "energy";
    const double old_exx = use_energy && !first_loop ? op_exx->cal_exx_energy(psi, wg) : 0.0;
    semilocal_stage_ = false;
    op_exx->first_iter = false;

    // Compare both operators on the same target orbitals and occupations.
    bool converged = thr_type == "density" && iter == 1;
    if (use_energy)
    {
        op_exx->set_psi(psi, wg);
        converged = std::abs(old_exx - op_exx->cal_exx_energy(psi, wg)) < ene_thr;
    }

    // The semilocal solution always starts a first hybrid SCF.
    if (!first_loop)
    {
        if (converged)
        {
            return false;
        }
        if (exx_iter_ >= hybrid_step)
        {
            GlobalV::ofs_running << " !!EXX IS NOT CONVERGED!!" << std::endl;
            std::cout << " !!EXX IS NOT CONVERGED!!" << std::endl;
            return false;
        }
        GlobalV::ofs_running << "Updating EXX and rerun SCF" << std::endl;
    }

    if (!use_energy)
    {
        op_exx->set_psi(psi, wg);
    }
    ++exx_iter_;
    const Clock::duration duration = Clock::now() - start;
    std::cout << " Setting Psi for EXX PW Inner Loop took "
              << std::chrono::duration_cast<std::chrono::milliseconds>(duration).count() / 1000.0 << "s" << std::endl;
    return true;
}

template class Exx_Helper<std::complex<float>, base_device::DEVICE_CPU>;
template class Exx_Helper<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class Exx_Helper<std::complex<float>, base_device::DEVICE_GPU>;
template class Exx_Helper<std::complex<double>, base_device::DEVICE_GPU>;
#endif
