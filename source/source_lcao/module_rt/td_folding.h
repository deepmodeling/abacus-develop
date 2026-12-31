#ifndef TD_FOLDING_H
#define TD_FOLDING_H
#include "source_base/vector3.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"

#include <complex>
#include <map>

namespace module_rt
{

/// Hybrid-gauge phase for each lattice translation at the current field endpoint.
using HybridPhaseMap = std::map<ModuleBase::Vector3<int>, std::complex<double>>;

// folding HR to hk, for hybrid gauge
template<typename TR>
void folding_HR_td(const hamilt::HContainer<TR>& hR,
                std::complex<double>* hk,
                const ModuleBase::Vector3<double>& kvec_d_in,
                const HybridPhaseMap& phase_hybrid,
                const int ncol,
                const int hk_type);

// The propagation and force derivatives use the same translation phase as S(k).
inline void fold_derivative(const hamilt::HContainer<double> &derivative,
                            std::complex<double> *output,
                            const ModuleBase::Vector3<double> &kvec_d,
                            const int ld,
                            const HybridPhaseMap *hybrid)
{
    if (hybrid != nullptr)
    {
        folding_HR_td(derivative, output, kvec_d, *hybrid, ld, 1);
    }
    else
    {
        hamilt::folding_HR(derivative, output, kvec_d, ld, 1);
    }
}

template<typename TR>
void folding_partial_HR(const UnitCell& ucell,
                const hamilt::HContainer<TR>& hR,
                std::complex<double>* hk,
                const ModuleBase::Vector3<double>& kvec_d_in,
                const int ix,
                const int ncol,
                const int hk_type);
template<typename TR>
void folding_partial_HR_td(const UnitCell& ucell,
            const hamilt::HContainer<TR>& hR,
            std::complex<double>* hk,
            const ModuleBase::Vector3<double>& kvec_d_in,
            const ModuleBase::Vector3<double>& cart_At,
            const HybridPhaseMap& phase_hybrid,
            const int ix,
            const int ncol,
            const int hk_type);
void folding_partial_dot(const hamilt::HContainer<double>& dR,
            std::complex<double>* dk,
            const ModuleBase::Vector3<double>& kvec_d_in,
            const int ncol,
            const int hk_type,
            const UnitCell* ucell,
            const HybridPhaseMap& phase_hybrid,
            const ModuleBase::Vector3<double>& At,
            const ModuleBase::Vector3<double>& Et);
}// namespace module_rt

#endif