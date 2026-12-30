#ifndef DEEPKS_PAIR_EXX_H
#define DEEPKS_PAIR_EXX_H

#if defined(__EXX) && defined(__MLALGO)
#include "source_estate/module_dm/density_matrix.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_lcao/setup_exx.h"

#include <string>

namespace DeePKS_domain
{
// Independent exact exchange evaluation on the density used for paired labels.
template <typename TK>
class PairExx
{
  public:
    Exx_Info info;
    Exx_NAO<TK> evaluator;

    void init(
        const std::string &functional,
        const Input_para &inp,
        const Exx_Info &active_info,
        const Exx_NAO<TK> &active_exx,
        const UnitCell &ucell,
        const K_Vectors &kv);
    void set_xc_parameters() const;
    void prepare_exx_geometry(
        const UnitCell &ucell,
        const K_Vectors &kv,
        const LCAO_Orbitals &orb,
        const Parallel_Orbitals &pv,
        const Input_para &inp);
    double evaluate(
        const module_dm::DensityMatrix<TK, double> &dm,
        const UnitCell &ucell,
        const K_Vectors &kv,
        const Parallel_Orbitals &pv,
        const int nspin,
        hamilt::HContainer<double> &hr);

    Exx_NAO<TK> &prepare_force_stress(
        const module_dm::DensityMatrix<TK, double> &dm,
        const UnitCell &ucell,
        const K_Vectors &kv,
        const Parallel_Orbitals &pv,
        const int nspin);

  private:
    Exx_NAO<TK> derivatives_;
    const Exx_NAO<TK> *geometry_source_ = nullptr;
    XCFunctionalParameters xc_parameters_;
};
} // namespace DeePKS_domain
#endif
#endif
