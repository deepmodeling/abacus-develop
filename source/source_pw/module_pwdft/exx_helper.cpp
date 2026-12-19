#include "source_pw/module_pwdft/exx_helper.h"
#include "source_base/global_variable.h"
#include "source_base/tool_quit.h"

#include <chrono>
#include <cmath>
#include <iostream>

template <typename T, typename Device>
void Exx_Helper<T, Device>::before_scf(
    const psi::Psi<T, Device> &psi, const ModuleBase::matrix &wg, hamilt::OperatorEXXPW<T, Device> *op_exx)
{
    // SCF restarts within this ionic step share the same EXX outer-loop limit.
    exx_iter_ = 0;
    if (!preconverging_)
    {
        op_exx->update_source(psi, wg, nullptr);
    }
}

template <typename T, typename Device>
bool Exx_Helper<T, Device>::iter_finish(
    const psi::Psi<T, Device> &psi,
    const ModuleBase::matrix &wg,
    const double old_exx,
    const int iter,
    const bool scf_converged,
    const bool separate_loop,
    const std::string &thr_type,
    const double ene_thr,
    const int hybrid_step,
    const bool require_exx_convergence,
    hamilt::OperatorEXXPW<T, Device> *op_exx)
{
    if (!separate_loop)
    {
        op_exx->update_source(psi, wg, nullptr);
        return false;
    }
    if (!scf_converged)
    {
        return false;
    }

    using Clock = std::chrono::steady_clock;
    const Clock::time_point start = Clock::now();
    const bool was_preconverging = preconverging_;
    const bool check_energy = !was_preconverging && thr_type == "energy";
    preconverging_ = false;

    // Compare both operators on the same target orbitals and occupations.
    bool converged = thr_type == "density" && iter == 1;
    if (check_energy)
    {
        double new_exx = 0.0;
        op_exx->update_source(psi, wg, &new_exx);
        converged = std::abs(old_exx - new_exx) < ene_thr;
    }

    // The semilocal solution always starts a first hybrid SCF.
    if (!was_preconverging)
    {
        // A warm start can still carry occupations from the previous frame.
        if (converged && (!require_exx_convergence || exx_iter_ > 0))
        {
            return false;
        }
        if (exx_iter_ >= hybrid_step)
        {
            if (require_exx_convergence)
            {
                ModuleBase::WARNING_QUIT(
                    "Exx_Helper::iter_finish",
                    "constant-potential EXX outer loop did not converge; increase exx_hybrid_step");
            }
            GlobalV::ofs_running << " !!EXX IS NOT CONVERGED!!" << std::endl;
            std::cout << " !!EXX IS NOT CONVERGED!!" << std::endl;
            return false;
        }
        GlobalV::ofs_running << "Updating EXX and rerun SCF" << std::endl;
    }

    if (!check_energy)
    {
        op_exx->update_source(psi, wg, nullptr);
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
