#include "mixing_driver.h"

#include "source_estate/module_charge/chg_routine.h"

#ifdef __LCAO
#include "source_estate/module_dm/dmr_mixing_driver.h"
#endif

namespace mixing_driver
{
namespace
{
void prepare_uramping(
    const int iter,
    const int iter_limit,
    const bool restarted,
    const bool allow_advance,
    u_ramping::State ramp,
    Charge_Mixing &chgmix,
    const Input_para &inp,
    std::ostream &notice)
{
    if (inp.dft_plus_u)
    {
        const bool rearm = u_ramping::prepare(ramp, iter, restarted, allow_advance, notice);
        if (rearm)
        {
            chgmix.rearm_mixing_restart(iter_limit);
        }
    }
}
} // namespace

void prepare_mixing_pw(
    const int iter,
    const int istep,
    const int iter_limit,
    const UnitCell &ucell,
    Charge_Mixing &chgmix,
    occupation_mixing::State occupation,
    u_ramping::State ramp,
    const bool allow_u_advance,
    const Input_para &inp,
    std::ostream &notice)
{
    const bool restarted = module_charge::chgmixing_ks_pw(iter, iter_limit, &chgmix, inp);
    if (inp.dft_plus_u)
    {
        occupation_mixing::prepare(
            iter, istep, occupation.init_occ_mat, ucell, occupation.l_channel, occupation.occmat, occupation.mixer,
            chgmix.get_mixing(), chgmix.get_uom_mdata());
    }
    prepare_uramping(iter, iter_limit, restarted, allow_u_advance, ramp, chgmix, inp, notice);
}

#ifdef __LCAO
template <typename TK>
void prepare_mixing_lcao(
    const int iter,
    const int iter_limit,
    Charge_Mixing &chgmix,
    module_dm::DensityMatrix<TK, double> &dm,
    u_ramping::State ramp,
    const Input_para &inp,
    std::ostream &notice)
{
    const bool restarted = module_charge::chgmixing_ks_lcao(iter, iter_limit, &chgmix, inp);
    // Charge restart must update its counter before the DMR save gate is checked.
    module_dm::prepare_mixing_dmr(dm, chgmix, restarted, inp.mixing_restart, inp.mixing_dmr);
    prepare_uramping(iter, iter_limit, restarted, true, ramp, chgmix, inp, notice);
}

template <typename TK>
void finish_mixing_lcao(
    const int iter,
    const int iter_limit,
    const bool converged,
    Charge_Mixing &chgmix,
    module_dm::DensityMatrix<TK, double> &dm,
    const Input_para &inp)
{
    if (iter != iter_limit && !converged)
    {
        module_dm::finish_mixing_dmr(dm, chgmix, inp.mixing_restart, inp.mixing_dmr);
    }
}

template void prepare_mixing_lcao(
    int,
    int,
    Charge_Mixing &,
    module_dm::DensityMatrix<double, double> &,
    u_ramping::State,
    const Input_para &,
    std::ostream &);
template void prepare_mixing_lcao(
    int,
    int,
    Charge_Mixing &,
    module_dm::DensityMatrix<std::complex<double>, double> &,
    u_ramping::State,
    const Input_para &,
    std::ostream &);
template void finish_mixing_lcao(
    int,
    int,
    bool,
    Charge_Mixing &,
    module_dm::DensityMatrix<double, double> &,
    const Input_para &);
template void finish_mixing_lcao(
    int,
    int,
    bool,
    Charge_Mixing &,
    module_dm::DensityMatrix<std::complex<double>, double> &,
    const Input_para &);
#endif
} // namespace mixing_driver
