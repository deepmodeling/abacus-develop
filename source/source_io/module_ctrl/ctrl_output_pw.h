#ifndef CTRL_OUTPUT_PW_H
#define CTRL_OUTPUT_PW_H

#include "source_base/module_device/device.h" // use Device
#include "source_estate/elecstate_lcao.h"     // use pelec
#include "source_psi/psi.h"                   // define psi
#include "source_psi/setup_psi_pw.h"          // use Setup_Psi class
#include "source_pw/module_pwdft/op_pw_exx.h"

#include <fstream>

class pseudopot_cell_vnl;

namespace ModuleIO
{

// print out information in 'iter_finish' in ESolver_KS_PW
void ctrl_iter_pw(const int istep,
                  const int iter,
                  const double& conv_esolver,
                  Setup_Psi_pw& stp,
                  const K_Vectors& kv,
                  const ModulePW::PW_Basis_K* pw_wfc,
                  const Input_para& inp,
                  bool final_output,
                  std::ofstream& ofs_running);

// print out information in 'after_scf' in ESolver_KS_PW
template <typename T, typename Device>
void ctrl_scf_pw(const int istep,
                 UnitCell& ucell,
                 elecstate::ElecState* pelec,
                 const Charge& chr,
                 const pseudopot_cell_vnl& ppcell,
                 const K_Vectors& kv,
                 const ModulePW::PW_Basis_K* pw_wfc,
                 const ModulePW::PW_Basis* pw_rho,
                 const ModulePW::PW_Basis* pw_rhod,
                 const ModulePW::PW_Basis_Big* pw_big,
                 Setup_Psi_pw& stp,
                 const Parallel_Grid& para_grid,
                 const Input_para& inp,
                 std::ofstream& ofs_running);

// print out information in 'after_all_runners' in ESolver_KS_PW
template <typename T, typename Device>
void ctrl_runner_pw(UnitCell& ucell,
                    elecstate::ElecState* pelec,
                    ModulePW::PW_Basis_K* pw_wfc,
                    ModulePW::PW_Basis* pw_rho,
                    ModulePW::PW_Basis* pw_rhod,
                    Charge& chr,
                    K_Vectors& kv,
                    Setup_Psi_pw& stp,
                    Structure_Factor& sf,
                    pseudopot_cell_vnl& ppcell,
                    surchem& solvent,
                    Parallel_Grid& para_grid,
                    const int istep,
                    const hamilt::OperatorEXXPW<T, Device>* op_exx,
                    const Input_para& inp,
                    std::ofstream& ofs_running);

// print out information in 'after_all_runners' in ESolver_KS_PW (runtime version)
template <typename T, typename Device>
void ctrl_runner_pw(UnitCell& ucell,
                    elecstate::ElecState* pelec,
                    ModulePW::PW_Basis_K* pw_wfc,
                    ModulePW::PW_Basis* pw_rho,
                    ModulePW::PW_Basis* pw_rhod,
                    Charge& chr,
                    K_Vectors& kv,
                    Setup_Psi_pw& stp,
                    Structure_Factor& sf,
                    pseudopot_cell_vnl& ppcell,
                    surchem& solvent,
                    const base_device::DeviceContext* ctx,
                    Parallel_Grid& para_grid,
                    const Input_para& inp,
                    std::ofstream& ofs_running);

} // namespace ModuleIO
#endif
