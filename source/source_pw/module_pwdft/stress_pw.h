#ifndef STRESS_PW_H
#define STRESS_PW_H

#include "source_estate/elecstate.h"
#include "source_pw/module_pwdft/vl_pw.h"
#include "stress_func.h"

namespace vdw
{
struct VdwResult;
}

template <typename FPTYPE, typename Device = base_device::DEVICE_CPU>
class Stress_PW : public Stress_Func<FPTYPE, Device>
{
  public:
    Stress_PW(const elecstate::ElecState *pelec_in) : pelec(pelec_in) {};

    // calculate the stress in PW basis
    void cal_stress(
        const int nspin,
        const bool domag,
        const bool domag_z,
        const int gga_grad,
        const bool gamma_only_pw,
        ModuleBase::matrix &smearing_sigmatot,
        UnitCell &ucell,
        const vdw::VdwResult *vdw_result,
        Plus_U_Base &dftu,
        const pseudopot_cell_vl &locpp,
        const pseudopot_cell_vnl &nlpp,
        ModulePW::PW_Basis *rho_basis,
        ModuleSymmetry::Symmetry *p_symm,
        Structure_Factor *p_sf,
        K_Vectors *p_kv,
        ModulePW::PW_Basis_K *wfc_basis,
        const ModuleBase::matrix *sigmaexx,
        const psi::Psi<std::complex<FPTYPE>, Device> *d_psi_in = nullptr);

  protected:
    // the stress from the non-local pseudopotentials in uspp
    // which is due to the dependence of the Q function on the atomic position
    void stress_us(
        ModuleBase::matrix &sigma,
        ModulePW::PW_Basis *rho_basis,
        const pseudopot_cell_vnl &nlpp,
        const UnitCell &ucell); // nonlocal part of uspp in PW basis

    const elecstate::ElecState *pelec = nullptr;
};
#endif
