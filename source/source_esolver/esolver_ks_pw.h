#ifndef ESOLVER_KS_PW_H
#define ESOLVER_KS_PW_H
#include "source_esolver/esolver_ks.h"
#include "source_psi/setup_psi_pw.h" // mohan add 20251012
#include "source_pw/module_pwdft/exx_helper.h"
#include "source_pw/module_pwdft/vsep_pw.h"

#include <memory>
#include <source_base/macros.h>

namespace ModuleESolver
{

template <typename T, typename Device = base_device::DEVICE_CPU>
class ESolver_KS_PW : public ESolver_KS
{
  private:
    using Real = typename GetTypeReal<T>::type;

  public:
    ESolver_KS_PW();

    ~ESolver_KS_PW();

    void before_all_runners(BaseCell &basecell, const Input_para &inp) override;

    double cal_energy() override;

    void cal_force(BaseCell &basecell, ModuleBase::matrix &force) override;

    void cal_stress(BaseCell &basecell, ModuleBase::matrix &stress) override;

    void after_all_runners(BaseCell &basecell) override;

  protected:
    virtual void before_scf(UnitCell &ucell, const int istep) override;

    virtual void iter_init(UnitCell &ucell, const int istep, const int iter) override;

    mixing_driver::MixingStatus prepare_mixing(UnitCell &ucell, int istep, int iter) override;

    virtual void iter_finish(
        UnitCell &ucell,
        const int istep,
        int &iter,
        bool &conv_esolver) override;

    virtual void after_scf(UnitCell &ucell, const int istep, const bool conv_esolver) override;

    virtual void others(BaseCell &basecell, const int istep) override;

    virtual void hamilt2rho_single(
        UnitCell &ucell,
        const int istep,
        const int iter,
        const double ethr) override;

    virtual void allocate_hamilt(const UnitCell &ucell);

    //! Let RT-TDDFT bind its endpoint field before wavefunction initialization uses H; ordinary DFT does nothing.
    virtual void prepare_init_hamilt(const UnitCell &ucell);

    //! Last completed output step, counted in electronic steps for RT-TDDFT.
    int istep_ = 0;

    //! Electronic wave function psi
    Setup_Psi_pw stp;

    //! DFT-1/2 method
    VSep *vsep_cell = nullptr;

  private:
    //! PW exchange loop state shared across successive Hamiltonians.
    Exx_Helper<T, Device> exx_helper_;
};
} // namespace ModuleESolver
#endif
