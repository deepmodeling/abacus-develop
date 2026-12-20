#ifndef ESOLVER_DOUBLE_XC_H
#define ESOLVER_DOUBLE_XC_H

#include "source_esolver/esolver_ks_lcao.h"
#include "source_estate/elecstate_lcao.h"
#if defined(__EXX) && defined(__MLALGO)
#include "source_lcao/module_deepks/deepks_pair_exx.h"
#endif

#include <memory>
#include <string>
#include <vector>

namespace ModuleESolver
{
// Evaluate two functionals on the same LCAO density, sampled during SCF or read from DM(k).
template <typename TK, typename TR>
class ESolver_DoubleXC : public ESolver_KS_LCAO<TK, TR>
{
  public:
    ESolver_DoubleXC();
    ~ESolver_DoubleXC() override;
    void before_all_runners(BaseCell &basecell, const Input_para &inp) override;
    void runner(BaseCell &basecell, const int istep) override;
    void after_all_runners(BaseCell &basecell) override;
    void cal_force(BaseCell &basecell, ModuleBase::matrix &force) override;

  protected:
    void before_scf(UnitCell &ucell, const int istep) override;
    void iter_finish(
        UnitCell &ucell,
        const int istep,
        int &iter,
        bool &conv_esolver) override;
    void after_scf(UnitCell &ucell, const int istep, const bool conv_esolver) override;

  private:
#if defined(__EXX) && defined(__MLALGO)
    DeePKS_domain::PairExx<TK> pair_exx_[2];
#endif
    Charge chr_pair_;
    std::unique_ptr<elecstate::ElecStateLCAO<TK>> pelec_pair_;
    std::string kinetic_density_functional_;
    std::vector<std::string> functionals_;
};
} // namespace ModuleESolver
#endif
