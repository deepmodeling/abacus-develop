#include <functional>
#include <cmath>
#include <limits>

#include "sto_iter_check.h"

#include "source_base/kernels/math_kernel_op.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_io/module_parameter/parameter.h"

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::checkemm(
    const int &ik,
    const int istep,
    const int iter,
    Stochastic_WF<T, Device> &stowf,
    const double lowest_ks,
    const double highest_ks)
{
    ModuleBase::TITLE("Stochastic_Iter", "checkemm");
    ModuleBase::timer::start("Stochastic_Iter", "checkemm");
    // iter = 1,2,...   istep = 0,1,2,...
    //  if( istep%PARAM.inp.initsto_freq != 0 )    return;
    const int npw = stowf.ngk[ik];
    const int nks = stowf.nks;
    const bool check_probe = istep == 0 ? iter <= 5 : iter <= 1;
    const int ntest = std::min(1, nchip[ik]);
    const std::function<void(T *, T *, const int)> hchi_norm = std::bind(
        &StoHamiltPW<T, Device>::hPsi_norm, p_hamilt_sto, std::placeholders::_1, std::placeholders::_2,
        std::placeholders::_3);
    for (int ichi = 0; check_probe && ichi < ntest; ++ichi)
    {
        T* pchi = PARAM.globalv.nbands_l > 0
            ? &stowf.chiortho->operator()(ik, ichi, 0)
            : &stowf.chi0->operator()(ik, ichi, 0);
        while (!p_che->checkconverge(hchi_norm, pchi, npw, stowf.npwx,
                                     *p_hamilt_sto->emax, *p_hamilt_sto->emin, 5.0))
        {
            change = true;
        }
    }
    // A finite-precision stochastic projection cannot justify deleting an
    // explicitly observed eigenvalue from the polynomial's interval.
    if (*p_hamilt_sto->emin > lowest_ks || *p_hamilt_sto->emax < highest_ks)
    {
        if (*p_hamilt_sto->emin > lowest_ks) { *p_hamilt_sto->emin = lowest_ks - 5.0; }
        if (*p_hamilt_sto->emax < highest_ks) { *p_hamilt_sto->emax = highest_ks + 5.0; }
        change = true;
        for (int ichi = 0; ichi < ntest; ++ichi)
        {
            T* pchi = &stowf.chi0->operator()(ik, ichi, 0);
            while (!p_che->checkconverge(hchi_norm, pchi, npw, stowf.npwx,
                                         *p_hamilt_sto->emax, *p_hamilt_sto->emin, 5.0))
            {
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
void check_precision(
    const double ref,
    const double thr,
    const std::string info,
    const int method,
    ModuleBase::Chebyshev<double, Device> *p_che,
    const double *spolyv,
    std::ofstream &ofs_running)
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
        dot1 = sto_dot<Device>(norder, p_che->coef_real, 1, spolyv + norder * (norder - 1), 1);
        dot2 = sto_dot<Device>(norder, p_che->coef_real, 1, spolyv + norder - 1, norder);
        error = last_coef * (dot1 + dot2 - last_coef * last_spolyv);
    }

#ifdef __MPI
    Parallel_Reduce::reduce_all(error);
#endif
    double relative_error = std::abs(error / ref);
    const std::ios::fmtflags previous_flags = ofs_running.flags();
    ofs_running << info << "Relative Chebyshev Precision: " << std::scientific << relative_error
                << " (last-order contribution)" << std::endl;
    ofs_running.flags(previous_flags);
    if (relative_error > thr)
    {
        std::stringstream ss;
        ss << relative_error;
        std::string fractxt, tartxt;
        ss >> fractxt;
        ss.clear();
        ss << thr;
        ss >> tartxt;
        std::string warningtxt = "( " + info + " relative last-order Chebyshev contribution = " + fractxt + " > threshold = " + tartxt +
                                 " ) Maybe you should increase the parameter \"nche_sto\" for more accuracy.";
        ModuleBase::WARNING("Stochastic_Chebychev", warningtxt);
    }
    //===============================
}

// Explicit instantiation keeps the consistency checks available for every
// device that Stochastic_Iter is instantiated for.
ChebyshevScalarError chebyshev_scalar_error(const double* coefficients, int order, int angular_order,
                                            const Sto_Func<double>& function, int method, bool entropy)
{
    if (!(function.tem > 0))
    {
        const double unavailable = std::numeric_limits<double>::quiet_NaN();
        return {unavailable, unavailable};
    }
    using Real = long double;
    const Real center = (Real(*function.Emax) + *function.Emin) / 2;
    const Real radius = (Real(*function.Emax) - *function.Emin) / 2;
    const Real a = std::abs(radius / function.tem);
    const Real step = std::acos(Real(-1)) / (angular_order / 2);
    Real A0 = 0, A1 = 0, A2 = 0;
    for (int j = 0; j < order; ++j)
    {
        const Real weight = std::abs(Real(coefficients[j]));
        A0 += weight;
        A1 += j * weight;
        A2 += Real(j) * j * weight;
    }
    Real sampled_max = 0;
    for (int i = 0; i <= angular_order / 2; ++i)
    {
        const Real x = std::cos(i * step);
        // Stable Clenshaw evaluation of the actual coefficients computed for H.
        Real next = 0, after_next = 0;
        for (int j = order - 1; j > 0; --j)
        {
            const Real value = 2 * x * next - after_next + coefficients[j];
            after_next = next;
            next = value;
        }
        const Real polynomial = x * next - after_next + coefficients[0];
        const Real approximation = method == 2 ? polynomial * polynomial
                                               : (entropy ? -polynomial : polynomial);
        const Real y = (center + radius * x - function.mu) / function.tem;
        const Real q = std::exp(-std::abs(y));
        const Real target = entropy ? (q == 0 ? 0 : std::log1p(q) + std::abs(y) * q / (1 + q))
                                    : (y >= 0 ? q / (1 + q) : 1 / (1 + q));
        sampled_max = std::max(sampled_max, std::abs(approximation - target));
    }
    // |P'| <= A1, |P''| <= A2 in angle theta. For the logistic Fermi
    // function, |f_y'| and |f_y''| <= 1/4. For binary entropy, the
    // corresponding bounds are 1/e and 1/4 + 1/e. Linear interpolation
    // on each angular interval adds at most step^2 sup|E''| / 8.
    // The same derivative inequalities can be tightened on the actual
    // energy interval. f(1-f) decreases with |y|, and |y| exp(-|y|)
    // reaches its maximum at |y|=1.
    const Real y_min = (center - radius - function.mu) / function.tem;
    const Real y_max = (center + radius - function.mu) / function.tem;
    const Real d = (y_min <= 0 && y_max >= 0) ? 0 : std::min(std::abs(y_min), std::abs(y_max));
    const Real z = std::exp(-d);
    const Real f_slope = z / ((1 + z) * (1 + z));
    const Real h_slope = std::max(Real(1), d) * std::exp(-std::max(Real(1), d));
    const Real L1 = entropy ? h_slope : f_slope;
    const Real L2 = entropy ? f_slope + h_slope : f_slope;
    const Real target_curvature = a * L1 + a * a * L2;
    const Real polynomial_curvature = method == 2 ? 2 * (A1 * A1 + A0 * A2) : A2;
    const Real bound = sampled_max + step * step * (target_curvature + polynomial_curvature) / 8;
    return {double(sampled_max), std::nextafter(double(bound), std::numeric_limits<double>::infinity())};
}

template <typename Device>
void report_scalar_precision(const double ref, const int method, ModuleBase::Chebyshev<double, Device>* p_che,
                             const double* spolyv, double negative_trace_mass,
                             const Sto_Func<double>& function, bool entropy,
                             std::ofstream& ofs_running)
{
    using syncmem_var_d2h_op = base_device::memory::synchronize_memory_op<double, base_device::DEVICE_CPU, Device>;
    double weight = 0;
    syncmem_var_d2h_op()(&weight, spolyv, 1); // Signed T0 trace or G00.
    // The scalar trace inequality uses total variation, not signed mass.
    weight += 2 * negative_trace_mass;
#ifdef __MPI
    Parallel_Reduce::reduce_all(weight);
#endif
    const ChebyshevScalarError residual = chebyshev_scalar_error(p_che->coefr_cpu, p_che->norder, p_che->norder2,
                                                               function, method, entropy);
    const std::ios::fmtflags flags = ofs_running.flags();
    const double scale = entropy ? function.tem : 1.0;
    const double trace_bound = weight * residual.uniform_bound;
    ofs_running << (entropy ? "TS" : "Ne") << " Chebyshev scalar sampled max error: " << std::scientific
                << residual.sampled_max << "; uniform analytic bound: " << residual.uniform_bound
                << "; conditional trace error bound: " << trace_bound * scale
                << (entropy ? " Ry" : " electrons") << " (if the spectrum is within the interval)";
    if (ref != 0) { ofs_running << "; relative to computed value: " << trace_bound / std::abs(ref); }
    ofs_running << std::endl;
    ofs_running.flags(flags);
}

template void Stochastic_Iter<std::complex<double>, base_device::DEVICE_CPU>::checkemm(
    const int &ik,
    const int istep,
    const int iter,
    Stochastic_WF<std::complex<double>, base_device::DEVICE_CPU> &stowf,
    const double lowest_ks,
    const double highest_ks);

template void check_precision<base_device::DEVICE_CPU>(
    const double ref,
    const double thr,
    const std::string info,
    const int method,
    ModuleBase::Chebyshev<double, base_device::DEVICE_CPU> *p_che,
    const double *spolyv,
    std::ofstream &ofs_running);

template void report_scalar_precision<base_device::DEVICE_CPU>(
    const double, const int, ModuleBase::Chebyshev<double, base_device::DEVICE_CPU>*,
    const double*, double, const Sto_Func<double>&, bool, std::ofstream&);

#if defined(__CUDA) || defined(__ROCM)
template void Stochastic_Iter<std::complex<double>, base_device::DEVICE_GPU>::checkemm(
    const int &ik,
    const int istep,
    const int iter,
    Stochastic_WF<std::complex<double>, base_device::DEVICE_GPU> &stowf,
    const double lowest_ks,
    const double highest_ks);

template void check_precision<base_device::DEVICE_GPU>(
    const double ref,
    const double thr,
    const std::string info,
    const int method,
    ModuleBase::Chebyshev<double, base_device::DEVICE_GPU> *p_che,
    const double *spolyv,
    std::ofstream &ofs_running);
template void report_scalar_precision<base_device::DEVICE_GPU>(
    const double, const int, ModuleBase::Chebyshev<double, base_device::DEVICE_GPU>*,
    const double*, double, const Sto_Func<double>&, bool, std::ofstream&);
#endif
