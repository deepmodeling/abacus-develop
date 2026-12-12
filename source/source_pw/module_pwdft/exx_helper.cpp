#include "exx_helper.h"
#include "source_pw/module_pwdft/elecstate_pw.h"               // use ElecStatePW
#include "source_estate/module_charge/charge.h"       // use Charge
#include "source_estate/update_pot.h"                 // use elecstate::update_pot
#include "source_hamilt/module_xc/general_exx_info.h" // for General_Exx_Info type
#include "source_hamilt/module_xc/xc_functional.h"    // use XC_Functional
#include "source_io/module_parameter/parameter.h"
#include "source_pw/module_pwdft/hamilt_pw.h" // use HamiltPW
#include <chrono>                             // for timing

template <typename T, typename Device>
void Exx_Helper<T, Device>::init(
    const UnitCell &ucell,
    const Input_para &inp,
    const ModuleBase::matrix &wg,
    const General_Exx_Info &exx_info)
{
    if (inp.calculation != "scf" && inp.calculation != "relax" && inp.calculation != "cell-relax" &&
        inp.calculation != "md" && inp.calculation != "nscf")
    {
        return;
    }

    if (!exx_info.cal_exx)
    {
        return;
    }

    if (exx_info.separate_loop && inp.calculation != "nscf")
    {
        XC_Functional::set_xc_first_loop(ucell);
        this->set_firstiter();
    }

    this->set_wg(&wg);
}

template <typename T, typename Device>
void Exx_Helper<T, Device>::before_scf(
    void *p_hamilt,
    void *psi,
    const Input_para &inp,
    const General_Exx_Info &exx_info)
{
    /// Return if not a valid calculation type
    if (inp.calculation != "scf" && inp.calculation != "relax" && inp.calculation != "cell-relax" &&
        inp.calculation != "md" && inp.calculation != "nscf")
    {
        return;
    }

    /// Return if EXX is not enabled or not PW basis
    if (!exx_info.cal_exx || inp.basis_type != "pw")
    {
        return;
    }

    /// Set EXX helper to Hamiltonian
    hamilt::HamiltPW<T, Device> *hamilt_pw = reinterpret_cast<hamilt::HamiltPW<T, Device> *>(p_hamilt);
    hamilt_pw->set_exx_helper(*this);

    /// Set psi for EXX calculation
    this->set_psi(psi);
}

template <typename T, typename Device>
bool Exx_Helper<T, Device>::iter_finish(
    void *p_elec,
    Charge *p_charge,
    void *psi,
    UnitCell &ucell,
    const Input_para &inp,
    bool &conv_esolver,
    int iter)
{
    if (inp.calculation == "nscf")
    {
        return false;
    }

    /// Return if EXX is not enabled
    if (op_exx == nullptr)
    {
        return false;
    }

    /// Handle separate_loop mode
    if (inp.exx_separate_loop)
    {
        if (conv_esolver)
        {
            std::chrono::high_resolution_clock::time_point start = std::chrono::high_resolution_clock::now();

            const bool first_loop = this->op_exx->first_iter;
            double dexx = 0.0;
            if (inp.exx_thr_type == "energy" && !first_loop)
            {
                dexx = this->cal_exx_energy(psi);
            }

            // The initial semilocal loop has zero exchange for both operator choices.
            this->set_firstiter(false);
            this->op_exx->first_iter = false;
            if (inp.exx_thr_type == "energy")
            {
                this->set_psi(psi);
                dexx -= this->cal_exx_energy(psi);
            }
            bool conv_ene = std::abs(dexx) < inp.exx_ene_thr;

            conv_esolver = !first_loop && this->exx_after_converge(iter, conv_ene);

            if (!conv_esolver)
            {
                if (inp.exx_thr_type != "energy")
                {
                    this->set_psi(psi);
                }

                std::chrono::high_resolution_clock::duration duration =
                    std::chrono::high_resolution_clock::now() - start;
                std::cout << " Setting Psi for EXX PW Inner Loop took "
                          << std::chrono::duration_cast<std::chrono::milliseconds>(duration).count() / 1000.0 << "s"
                          << std::endl;

                this->op_exx->first_iter = false;
                XC_Functional::set_xc_type(ucell.atoms[0].ncpp.xc_func);

                elecstate::ElecState *pelec = reinterpret_cast<elecstate::ElecStatePW<T, Device> *>(p_elec);
                elecstate::update_pot(ucell, pelec, *p_charge, conv_esolver);

                this->iter_inc();
            }
        }
    }
    else
    {
        this->set_psi(psi);
    }

    return true;
}

template <typename T, typename Device>
double Exx_Helper<T, Device>::cal_exx_energy(void *psi_)
{
    const psi::Psi<T, Device> &target_psi = *static_cast<psi::Psi<T, Device> *>(psi_);
    return op_exx->cal_exx_energy(target_psi, *wg);
}

template <typename T, typename Device>
bool Exx_Helper<T, Device>::exx_after_converge(int iter, bool ene_conv)
{
    if (PARAM.inp.exx_thr_type == "energy" && ene_conv)
    {
        return true;
    }
    else if (PARAM.inp.exx_thr_type == "density" && iter == 1)
    {
        return true;
    }
    else if (exx_iter >= PARAM.inp.exx_hybrid_step)
    {
        GlobalV::ofs_running << " !!EXX IS NOT CONVERGED!!" << std::endl;
        std::cout << " !!EXX IS NOT CONVERGED!!" << std::endl;
        return true;
    }
    GlobalV::ofs_running << "Updating EXX and rerun SCF" << std::endl;
    // SCF rerun is now signaled by returning false (not converged). The
    // caller (ESolver_KS_PW::iter_finish) detects "SCF was converged but
    // EXX says rerun" and sets ESolver_KS::scf_rerun_, which makes
    // ESolver_KS::runner restart the loop at iter=1. The old trick of
    // writing iter=0 here is removed: it crashed DFT+U occupation-matrix
    // writers (append_ion_step_snapshot validates iter>=1) and broke the
    // 1-based iteration invariant for every downstream reader of iter.
    return false;
}

template <typename T, typename Device>
void Exx_Helper<T, Device>::set_psi(void *psi_)
{
    psi::Psi<T, Device> *psi = static_cast<psi::Psi<T, Device> *>(psi_);
    if (psi == nullptr)
    {
        return;
    }
    if (op_exx == nullptr)
    {
        return;
    }
    op_exx->set_psi(*psi, *wg);
}

template class Exx_Helper<std::complex<float>, base_device::DEVICE_CPU>;
template class Exx_Helper<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class Exx_Helper<std::complex<float>, base_device::DEVICE_GPU>;
template class Exx_Helper<std::complex<double>, base_device::DEVICE_GPU>;
#endif
