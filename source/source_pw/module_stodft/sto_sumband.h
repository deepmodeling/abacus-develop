#ifndef STO_SUMBAND_H
#define STO_SUMBAND_H

#include "sto_iter.h"

#include <fstream>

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
    std::ofstream &ofs_running);

#endif // STO_SUMBAND_H
