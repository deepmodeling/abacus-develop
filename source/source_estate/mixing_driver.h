#ifndef ESTATE_MIXING_DRIVER_H
#define ESTATE_MIXING_DRIVER_H

#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_mix.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_pw/module_pwdft/dftu_base.h"

#ifdef __LCAO
#include "source_estate/module_dm/density_matrix.h"
#endif

namespace mixing_driver
{
struct MixingStatus
{
    bool restarted = false;
    bool allow_u_advance = true;
    // Only solvers that previously scheduled U-ramping opt in.
    bool uramping_enabled = false;
};

MixingStatus prepare_mixing_pw(int iter, int istep, int iter_limit,
                               const UnitCell &ucell, Charge &charge,
                               Charge_Mixing &chgmix, Plus_U_Base &dftu,
                               bool allow_u_advance, const Input_para &inp);

#ifdef __LCAO
template <typename TK>
MixingStatus prepare_mixing_lcao(int iter, int iter_limit, Charge &charge,
                                 Charge_Mixing &chgmix,
                                 module_dm::DensityMatrix<TK, double> &dm,
                                 const Input_para &inp);

template <typename TK>
void finish_mixing_lcao(int iter, int iter_limit, bool converged,
                        Charge_Mixing &chgmix,
                        module_dm::DensityMatrix<TK, double> &dm,
                        const Input_para &inp);
#endif
} // namespace mixing_driver

#endif
