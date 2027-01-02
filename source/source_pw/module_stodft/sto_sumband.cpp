#include <functional>

#include "source_base/kernels/math_kernel_op.h"
#include "source_base/para_gemm.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_estate/kernels/elecstate_op.h"
#include "source_estate/module_charge/chg_parallel.h"
#include "source_estate/occupy.h"
#include "source_hsolver/para_lin_tf.h"
#include "source_io/module_parameter/parameter.h"
#include "sto_iter_check.h"
#include "sto_sumband.h"
/**
 * @brief Sum the stochastic contribution of demet and eband.
 *
 * Free-function form of Stochastic_Iter::sum_stoeband: every piece of the
 * iteration state the sum needs is passed explicitly.
 */
template <typename T, typename Device>
void sum_stoeband(
    Stochastic_WF<T, Device> &stowf,
    elecstate::ElecStatePW<T, Device> *pes,
    hamilt::Hamilt<T, Device> *pHamilt,
    ModulePW::PW_Basis_K *wfc_basis,
    K_Vectors *pkv,
    const int *nchip,
    ModuleBase::Chebyshev<double, Device> *p_che,
    const Sto_Func<double> &stofunc,
    const int method,
    const typename GetTypeReal<T>::type *spolyv,
    StoHamiltPW<T, Device> *p_hamilt_sto,
    const int nbands_l,
    const bool all_ks_run,
    const int nproc_in_pool,
    const double gaussian_parameter,
    const double negative_trace_mass,
    std::ofstream &ofs_running)
{
    using Real = typename GetTypeReal<T>::type;
#ifdef __DSP
    using resmem_complex_op = base_device::memory::resize_memory_op_mt<T, Device>;
    using delmem_complex_op = base_device::memory::delete_memory_op_mt<T, Device>;
    using setmem_var_op = base_device::memory::set_memory_op_mt<Real, Device>;
#else
    using resmem_complex_op = base_device::memory::resize_memory_op<T, Device>;
    using delmem_complex_op = base_device::memory::delete_memory_op<T, Device>;
    using setmem_var_op = base_device::memory::set_memory_op<Real, Device>;
#endif
    ModuleBase::TITLE("Stochastic_Iter", "sum_stoeband");
    ModuleBase::timer::start("Stochastic_Iter", "sum_stoeband");
    const int npwx = wfc_basis->npwk_max;
    const int norder = p_che->norder;

    //---------------cal demet-----------------------
    Real stodemet;
    if (method == 1)
    {
        std::function<double(double)> nfdlnfd = std::bind(&Sto_Func<double>::nfdlnfd, &stofunc, std::placeholders::_1);
        p_che->calcoef_real(nfdlnfd);
        stodemet = sto_dot<Device>(norder, p_che->coef_real, 1, spolyv, 1);
    }
    else
    {
        std::function<double(double)> nroot_fdlnfd =
            std::bind(&Sto_Func<double>::n_root_fdlnfd, &stofunc, std::placeholders::_1);
        p_che->calcoef_real(nroot_fdlnfd);
        stodemet = -vTMv<Real, Device>(p_che->coef_real, spolyv, norder);
    }

    if (nbands_l > 0)
    {
        for (int ikk = 0; ikk < pkv->get_nks(); ++ikk)
        {
            double *enb = &pes->ekb(ikk, 0);
            // number of electrons in KS orbitals
            for (int iksb = 0; iksb < nbands_l; ++iksb)
            {
                pes->f_en.demet += stofunc.fdlnfd(enb[iksb]) * pkv->wk[ikk];
            }
        }
    }
    pes->f_en.demet /= nproc_in_pool;
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, &pes->f_en.demet, 1, MPI_DOUBLE, MPI_SUM, INT_BGROUP);
    if (all_ks_run)
    {
        MPI_Allreduce(MPI_IN_PLACE, &pes->f_en.demet, 1, MPI_DOUBLE, MPI_SUM, BP_WORLD);
    }
    Parallel_Reduce::reduce_all(stodemet);
#endif
    pes->f_en.demet += stodemet;
    check_precision(pes->f_en.demet, 1e-4, "TS", method, p_che, spolyv, ofs_running);
    report_scalar_precision(pes->f_en.demet, method, p_che, spolyv, negative_trace_mass, stofunc, true, ofs_running);
    pes->f_en.demet *= gaussian_parameter;

    //--------------------cal eband------------------------
    double sto_eband = 0;
    if (method == 1)
    {
        std::function<double(double)> nxfd = std::bind(&Sto_Func<double>::nxfd, &stofunc, std::placeholders::_1);
        p_che->calcoef_real(nxfd);
        sto_eband = sto_dot<Device>(norder, p_che->coef_real, 1, spolyv, 1);
    }
    else
    {
        for (int ik = 0; ik < pkv->get_nks(); ++ik)
        {
            const int nchip_ik = nchip[ik];
            if (pkv->get_nks() > 1)
            {
                pHamilt->updateHk(ik); // can be merged with calTnchi_ik, but it does not nearly cost time.
                stowf.shchi->fix_k(ik);
            }
            const int npw = pkv->ngk[ik];
            const double kweight = pkv->wk[ik];
            T *hshchi = nullptr;
            resmem_complex_op()(hshchi, nchip_ik * npwx);
            T *tmpin = stowf.shchi->get_pointer();
            T *tmpout = hshchi;
            p_hamilt_sto->hPsi(tmpin, tmpout, nchip_ik);
            for (int ichi = 0; ichi < nchip_ik; ++ichi)
            {
                sto_eband += kweight * p_che->ddot_real(tmpin, tmpout, npw);
                tmpin += npwx;
                tmpout += npwx;
            }
            delmem_complex_op()(hshchi);
        }
    }
#ifdef __MPI
    Parallel_Reduce::reduce_all(sto_eband);
#endif
    pes->f_en.eband += sto_eband;
    ModuleBase::timer::end("Stochastic_Iter", "sum_stoeband");
}

// Explicit instantiation: the definition lives here while the call stays in
// sto_iter.cpp, so every supported device needs its symbol.
template void sum_stoeband<std::complex<double>, base_device::DEVICE_CPU>(
    Stochastic_WF<std::complex<double>, base_device::DEVICE_CPU> &,
    elecstate::ElecStatePW<std::complex<double>, base_device::DEVICE_CPU> *,
    hamilt::Hamilt<std::complex<double>, base_device::DEVICE_CPU> *,
    ModulePW::PW_Basis_K *,
    K_Vectors *,
    const int *,
    ModuleBase::Chebyshev<double, base_device::DEVICE_CPU> *,
    const Sto_Func<double> &,
    const int,
    const double *,
    StoHamiltPW<std::complex<double>, base_device::DEVICE_CPU> *,
    const int,
    const bool,
    const int,
    const double,
    const double,
    std::ofstream &);

#if defined(__CUDA) || defined(__ROCM)
template void sum_stoeband<std::complex<double>, base_device::DEVICE_GPU>(
    Stochastic_WF<std::complex<double>, base_device::DEVICE_GPU> &,
    elecstate::ElecStatePW<std::complex<double>, base_device::DEVICE_GPU> *,
    hamilt::Hamilt<std::complex<double>, base_device::DEVICE_GPU> *,
    ModulePW::PW_Basis_K *,
    K_Vectors *,
    const int *,
    ModuleBase::Chebyshev<double, base_device::DEVICE_GPU> *,
    const Sto_Func<double> &,
    const int,
    const double *,
    StoHamiltPW<std::complex<double>, base_device::DEVICE_GPU> *,
    const int,
    const bool,
    const int,
    const double,
    const double,
    std::ofstream &);
#endif
