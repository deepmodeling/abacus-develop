#ifndef STO_ITER_CHECK_H
#define STO_ITER_CHECK_H

#include "sto_iter.h"

#include <fstream>

/**
 * @brief Report the relative error of the Chebyshev expansion.
 *
 * Free-function form of the former Stochastic_Iter::check_precision.
 */
template <typename Device>
void check_precision(
    const double ref,
    const double thr,
    const std::string info,
    const int method,
    ModuleBase::Chebyshev<double, Device> *p_che,
    const double *spolyv,
    std::ofstream &ofs_running);

// A scalar polynomial approximation diagnostic over the existing angular
// quadrature grid. The analytic bound is conditional on spectral containment;
// neither value is a stochastic sampling-error estimate.
struct ChebyshevScalarError
{
    double sampled_max;
    double uniform_bound;
};
ChebyshevScalarError chebyshev_scalar_error(const double* coefficients, int order, int angular_order,
                                            const Sto_Func<double>& function, int method, bool entropy);

template <typename Device>
void report_scalar_precision(const double ref, const int method, ModuleBase::Chebyshev<double, Device>* p_che,
                             const double* spolyv, double negative_trace_mass,
                             const Sto_Func<double>& function, bool entropy,
                             std::ofstream& ofs_running);

#endif // STO_ITER_CHECK_H
