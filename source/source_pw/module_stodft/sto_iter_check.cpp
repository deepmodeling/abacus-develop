#include "sto_iter_check.h"

#include "source_base/kernels/math_kernel_op.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_io/module_parameter/parameter.h"

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::checkemm(const int& ik,
                                          const int istep,
                                          const int iter,
                                          Stochastic_WF<T, Device>& stowf)
{
    ModuleBase::TITLE("Stochastic_Iter", "checkemm");
    ModuleBase::timer::start("Stochastic_Iter", "checkemm");
    // iter = 1,2,...   istep = 0,1,2,...
    //  if( istep%PARAM.inp.initsto_freq != 0 )    return;
    const int npw = stowf.ngk[ik];
    const int nks = stowf.nks;
    if (istep == 0)
    {
        if (iter > 5)
        {
            ModuleBase::timer::end("Stochastic_Iter", "checkemm");
            return;
        }
    }
    else
    {
        if (iter > 1)
        {
            ModuleBase::timer::end("Stochastic_Iter", "checkemm");
            return;
        }
    }

    const int norder = p_che->norder;
    T* pchi = nullptr;
    int ntest = 1;

    if (nchip[ik] < ntest)
    {
        ntest = nchip[ik];
    }

    for (int ichi = 0; ichi < ntest; ++ichi)
    {
        if (PARAM.globalv.nbands_l > 0)
        {
            pchi = &stowf.chiortho->operator()(ik, ichi, 0);
        }
        else
        {
            pchi = &stowf.chi0->operator()(ik, ichi, 0);
        }
        while (true)
        {
            bool converge;
            auto hchi_norm = std::bind(&StoHamiltPW<T, Device>::hPsi_norm,
                                       p_hamilt_sto,
                                       std::placeholders::_1,
                                       std::placeholders::_2,
                                       std::placeholders::_3);
            converge
                = p_che->checkconverge(hchi_norm, pchi, npw, stowf.npwx, *p_hamilt_sto->emax, *p_hamilt_sto->emin, 5.0);

            if (!converge)
            {
                change = true;
            }
            else
            {
                break;
            }
        }
    }
    if (ik == nks - 1)
    {
#ifdef __MPI
        Parallel_Reduce::reduce_max(*p_hamilt_sto->emax);
        Parallel_Reduce::reduce_min(*p_hamilt_sto->emin);
        MPI_Allreduce(MPI_IN_PLACE, &change, 1, MPI_CHAR, MPI_LOR, MPI_COMM_WORLD);
#endif
        if (change)
        {
            GlobalV::ofs_running << "New Emax Ry" << *p_hamilt_sto->emax << " ; new Emin " << *p_hamilt_sto->emin
                                 << " Ry" << std::endl;
        }
        change = false;
    }
    ModuleBase::timer::end("Stochastic_Iter", "checkemm");
}

template <typename Device>
void check_precision(const double ref,
                     const double thr,
                     const std::string info,
                     const int method,
                     ModuleBase::Chebyshev<double, Device>* p_che,
                     const double* spolyv)
{
    using Real = double;
    using syncmem_var_d2h_op = base_device::memory::synchronize_memory_op<Real, base_device::DEVICE_CPU, Device>;
    //==============================
    // precision check
    //==============================
    double error = 0;
    if (method == 1)
    {
        Real last_coef = 0;
        Real last_spolyv = 0;
        syncmem_var_d2h_op()(&last_coef, &p_che->coef_real[p_che->norder - 1], 1);
        syncmem_var_d2h_op()(&last_spolyv, &spolyv[p_che->norder - 1], 1);
        error = last_coef * last_spolyv;
    }
    else
    {
        const int norder = p_che->norder;
        // double last_coef = p_che->coef_real[norder - 1];
        // double last_spolyv = spolyv[norder * norder - 1];
        Real last_coef = 0;
        Real last_spolyv = 0;
        syncmem_var_d2h_op()(&last_coef, &p_che->coef_real[norder - 1], 1);
        syncmem_var_d2h_op()(&last_spolyv, &spolyv[norder * norder - 1], 1);
        Real dot1 = 0, dot2 = 0;
        dot1 = BlasConnector::dot(norder, p_che->coef_real, 1, spolyv + norder * (norder - 1), 1);
        dot2 = BlasConnector::dot(norder, p_che->coef_real, 1, spolyv + norder - 1, norder);
        error = last_coef * (dot1 + dot2 - last_coef * last_spolyv);
    }

#ifdef __MPI
    Parallel_Reduce::reduce_all(error);
#endif
    double relative_error = std::abs(error / ref);
    GlobalV::ofs_running << info << "Relative Chebyshev Precision: " << relative_error * 1e9 << "E-09" << std::endl;
    if (relative_error > thr)
    {
        std::stringstream ss;
        ss << relative_error;
        std::string fractxt, tartxt;
        ss >> fractxt;
        ss.clear();
        ss << thr;
        ss >> tartxt;
        std::string warningtxt = "( " + info + " relative Chebyshev error = " + fractxt + " > threshold = " + tartxt
                                 + " ) Maybe you should increase the parameter \"nche_sto\" for more accuracy.";
        ModuleBase::WARNING("Stochastic_Chebychev", warningtxt);
    }
    //===============================
}

// Explicit instantiation keeps the consistency checks available for every
// device that Stochastic_Iter is instantiated for.
template void Stochastic_Iter<std::complex<double>, base_device::DEVICE_CPU>::checkemm(
    const int& ik,
    const int istep,
    const int iter,
    Stochastic_WF<std::complex<double>, base_device::DEVICE_CPU>& stowf);

template void check_precision<base_device::DEVICE_CPU>(
    const double ref,
    const double thr,
    const std::string info,
    const int method,
    ModuleBase::Chebyshev<double, base_device::DEVICE_CPU>* p_che,
    const double* spolyv);

#if defined(__CUDA) || defined(__ROCM)
template void Stochastic_Iter<std::complex<double>, base_device::DEVICE_GPU>::checkemm(
    const int& ik,
    const int istep,
    const int iter,
    Stochastic_WF<std::complex<double>, base_device::DEVICE_GPU>& stowf);

template void check_precision<base_device::DEVICE_GPU>(
    const double ref,
    const double thr,
    const std::string info,
    const int method,
    ModuleBase::Chebyshev<double, base_device::DEVICE_GPU>* p_che,
    const double* spolyv);
#endif
