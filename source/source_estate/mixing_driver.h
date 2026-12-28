#ifndef ESTATE_MIXING_DRIVER_H
#define ESTATE_MIXING_DRIVER_H

#include "source_estate/module_charge/chg_mix.h"
#include "source_estate/occ_mixer.h"
#include "source_estate/u_ramping.h"
#include "source_io/module_parameter/input_parameter.h"

#ifdef __LCAO
#include "source_estate/module_dm/density_matrix.h"
#endif

namespace mixing_driver
{
/// Charge snapshot belongs to the caller's common iteration setup.
/// Reset charge before auxiliary histories, then advance/rearm U-ramping.
void prepare_mixing_pw(
    int iter,
    int istep,
    int iter_limit,
    const UnitCell &ucell,
    Charge_Mixing &chgmix,
    occupation_mixing::State occupation,
    u_ramping::State ramp,
    bool allow_u_advance,
    const Input_para &inp,
    std::ostream &notice);

#ifdef __LCAO
template <typename TK>
void prepare_mixing_lcao(
    int iter,
    int iter_limit,
    Charge_Mixing &chgmix,
    module_dm::DensityMatrix<TK, double> &dm,
    u_ramping::State ramp,
    const Input_para &inp,
    std::ostream &notice);

template <typename TK>
void finish_mixing_lcao(
    int iter,
    int iter_limit,
    bool converged,
    Charge_Mixing &chgmix,
    module_dm::DensityMatrix<TK, double> &dm,
    const Input_para &inp);
#endif
} // namespace mixing_driver

#endif
