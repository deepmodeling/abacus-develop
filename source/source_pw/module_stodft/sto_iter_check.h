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

#endif // STO_ITER_CHECK_H
