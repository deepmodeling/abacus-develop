#include <complex>
#include <type_traits>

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
#include "sto_calrho.h"
/**
 * @brief Accumulate the stochastic charge density into the elecstate.
 *
 * Free-function form of Stochastic_Iter::cal_storho; pes->rho is temporarily
 * redirected to stack storage on the CPU double path and restored afterwards.
 */
template <typename T, typename Device>
void cal_storho(
    const UnitCell &ucell,
    Stochastic_WF<T, Device> &stowf,
    elecstate::ElecStatePW<T, Device> *pes,
    ModulePW::PW_Basis_K *wfc_basis,
    K_Vectors *pkv,
    const int *nchip,
    const Device *ctx,
    const double targetne,
    const double KS_ne,
    const int nspin,
    const bool has_ks,
    const int kpar,
    const int bndpar,
    const bool all_ks_run,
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
    using castmem_var_d2h_op = base_device::memory::cast_memory_op<double, Real, base_device::DEVICE_CPU, Device>;
    ModuleBase::TITLE("Stochastic_Iter", "cal_storho");
    ModuleBase::timer::start("Stochastic_Iter", "cal_storho");
    //---------------------cal rho-------------------------
    const int nrxx = wfc_basis->nrxx;
    const int npwx = wfc_basis->npwk_max;
    // "cpu and double" is decided by the instantiation itself, not by re-reading the input
    const bool cpu_double =
        std::is_same<Device, base_device::DEVICE_CPU>::value && std::is_same<T, std::complex<double>>::value;

    T *porter = nullptr;
    resmem_complex_op()(porter, nrxx);

    std::vector<double *> sto_rho(nspin);
    std::vector<double> _tmprho;
    if (has_ks)
    {
        // If there are KS orbitals, we need to allocate another memory for sto_rho
        _tmprho.resize(nrxx * nspin);
        for (int is = 0; is < nspin; ++is)
        {
            sto_rho[is] = _tmprho.data() + is * nrxx;
        }
    }
    else
    {
        for (int is = 0; is < nspin; ++is)
        {
            sto_rho[is] = pes->charge->rho[is];
        }
    }

    // pes->rho is a device memory, and when using cpu and double, we donot need to allocate memory for pes->rho
    if (cpu_double)
    {
        pes->rho = reinterpret_cast<Real **>(sto_rho.data());
    }
    for (int is = 0; is < nspin; is++)
    {
        setmem_var_op()(pes->rho[is], 0, nrxx);
    }
    for (int ik = 0; ik < pkv->get_nks(); ++ik)
    {
        const int nchip_ik = nchip[ik];
        int current_spin = 0;
        if (nspin == 2)
        {
            current_spin = pkv->isk[ik];
        }
        stowf.shchi->fix_k(ik);
        T *tmpout = stowf.shchi->get_pointer();
        for (int ichi = 0; ichi < nchip_ik; ++ichi)
        {
            wfc_basis->recip_to_real(ctx, tmpout, porter, ik);
            const Real w1 = static_cast<Real>(pkv->wk[ik]);
            elecstate::elecstate_pw_op<Real, Device>()(
                ctx, current_spin, nrxx, pes->charge->nrxx, w1, pes->rho, porter);
            // for (int ir = 0; ir < nrxx; ++ir)
            // {
            //     pes->charge->rho[0][ir] += norm(porter[ir]) * pkv->wk[ik];
            // }
            tmpout += npwx;
        }
    }
    if (!cpu_double)
    {
        for (int is = 0; is < nspin; ++is)
        {
            castmem_var_d2h_op()(sto_rho[is], pes->rho[is], nrxx);
        }
    }
    else
    {
        // We need to set pes->rho back to the original value
        pes->rho = reinterpret_cast<Real **>(pes->charge->rho);
    }

    delmem_complex_op()(porter);
#ifdef __MPI
    if (kpar * bndpar > 1)
    {
        for (int is = 0; is < nspin; ++is)
        {
            module_charge::reduce_diff_pools(sto_rho[is], *pes->charge, kpar, all_ks_run, bndpar);
            if (!all_ks_run && bndpar > 1)
            {
                MPI_Allreduce(MPI_IN_PLACE, sto_rho[is], nrxx, MPI_DOUBLE, MPI_SUM, BP_WORLD);
            }
        }
    }
#endif

    double sto_ne = 0;
    for (int is = 0; is < nspin; ++is)
    {
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : sto_ne)
#endif
        for (int ir = 0; ir < nrxx; ++ir)
        {
            sto_rho[is][ir] /= ucell.omega;
            sto_ne += sto_rho[is][ir];
        }
    }

    sto_ne *= ucell.omega / wfc_basis->nxyz;

#ifdef __MPI
    Parallel_Reduce::reduce_pool(sto_ne);
#endif
    double factor = targetne / (KS_ne + sto_ne);
    if (std::abs(factor - 1) > 1e-10)
    {
        ofs_running << "Renormalize rho from ne = " << sto_ne + KS_ne << " to targetne = " << targetne << std::endl;
    }
    else
    {
        factor = 1;
    }

    for (int is = 0; is < 1; ++is)
    {
        if (has_ks)
        {
#ifdef _OPENMP
#pragma omp parallel for
#endif
            for (int ir = 0; ir < nrxx; ++ir)
            {
                pes->charge->rho[is][ir] += sto_rho[is][ir];
                pes->charge->rho[is][ir] *= factor;
            }
        }
        else
        {
#ifdef _OPENMP
#pragma omp parallel for
#endif
            for (int ir = 0; ir < nrxx; ++ir)
            {
                pes->charge->rho[is][ir] *= factor;
            }
        }
    }

    ModuleBase::timer::end("Stochastic_Iter", "cal_storho");
    return;
}

// Explicit instantiation: the definition lives here while the call stays in
// sto_iter.cpp, so every supported device needs its symbol.
template void cal_storho<std::complex<double>, base_device::DEVICE_CPU>(
    const UnitCell &,
    Stochastic_WF<std::complex<double>, base_device::DEVICE_CPU> &,
    elecstate::ElecStatePW<std::complex<double>, base_device::DEVICE_CPU> *,
    ModulePW::PW_Basis_K *,
    K_Vectors *,
    const int *,
    const base_device::DEVICE_CPU *,
    const double,
    const double,
    const int,
    const bool,
    const int,
    const int,
    const bool,
    std::ofstream &);

#if defined(__CUDA) || defined(__ROCM)
template void cal_storho<std::complex<double>, base_device::DEVICE_GPU>(
    const UnitCell &,
    Stochastic_WF<std::complex<double>, base_device::DEVICE_GPU> &,
    elecstate::ElecStatePW<std::complex<double>, base_device::DEVICE_GPU> *,
    ModulePW::PW_Basis_K *,
    K_Vectors *,
    const int *,
    const base_device::DEVICE_GPU *,
    const double,
    const double,
    const int,
    const bool,
    const int,
    const int,
    const bool,
    std::ofstream &);
#endif
