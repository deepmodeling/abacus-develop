#include "mixing_driver.h"

#include "source_estate/module_charge/chg_routine.h"

#ifdef __LCAO
#include "source_estate/module_dm/dmr_mixing_driver.h"
#endif

namespace mixing_driver
{
namespace
{
bool prepare_charge(int iter, int iter_limit, Charge &charge,
                    Charge_Mixing &chgmix, const Input_para &inp, bool pw_basis)
{
    charge.save_rho_before_sum_band();
    // Preserve PW init_mixing versus LCAO mix_reset on the first iteration.
    if (pw_basis)
    {
        return module_charge::chgmixing_ks_pw(iter, iter_limit, &chgmix, inp);
    }
    return module_charge::chgmixing_ks_lcao(iter, iter_limit, &chgmix, inp);
}
} // namespace

MixingStatus prepare_mixing_pw(const int iter, const int istep, const int iter_limit,
                               const UnitCell &ucell, Charge &charge,
                               Charge_Mixing &chgmix, Plus_U_Base &dftu,
                               const bool allow_u_advance, const Input_para &inp)
{
    MixingStatus status;
    status.restarted = prepare_charge(iter, iter_limit, charge, chgmix, inp, true);
    status.allow_u_advance = allow_u_advance;
    status.uramping_enabled = true;
    if (inp.dft_plus_u)
    {
        OccMatMixer* mixer = dftu.has_occ_mixer() ? &dftu.occ_mixer() : nullptr;
        occupation_mixing::prepare(iter, istep, dftu.get_init_occ_mat(), ucell,
                                   dftu.get_l_channel_vec(), dftu.occmat(), mixer,
                                   chgmix.get_mixing(), chgmix.get_uom_mdata());
    }
    return status;
}

#ifdef __LCAO
template <typename TK>
MixingStatus prepare_mixing_lcao(const int iter, const int iter_limit, Charge &charge,
                                 Charge_Mixing &chgmix,
                                 module_dm::DensityMatrix<TK, double> &dm,
                                 const Input_para &inp)
{
    MixingStatus status;
    status.restarted = prepare_charge(iter, iter_limit, charge, chgmix, inp, false);
    status.uramping_enabled = true;
    // Charge restart must update its counter before the DMR save gate is checked.
    module_dm::prepare_mixing_dmr(dm, chgmix, status.restarted, inp.mixing_restart, inp.mixing_dmr);
    return status;
}

template <typename TK>
void finish_mixing_lcao(const int iter, const int iter_limit, const bool converged,
                        Charge_Mixing &chgmix,
                        module_dm::DensityMatrix<TK, double> &dm,
                        const Input_para &inp)
{
    if (iter != iter_limit && !converged)
    {
        module_dm::finish_mixing_dmr(dm, chgmix, inp.mixing_restart, inp.mixing_dmr);
    }
}

template MixingStatus prepare_mixing_lcao(
    int, int, Charge &, Charge_Mixing &, module_dm::DensityMatrix<double, double> &, const Input_para &);
template MixingStatus prepare_mixing_lcao(
    int, int, Charge &, Charge_Mixing &, module_dm::DensityMatrix<std::complex<double>, double> &, const Input_para &);
template void finish_mixing_lcao(
    int, int, bool, Charge_Mixing &, module_dm::DensityMatrix<double, double> &, const Input_para &);
template void finish_mixing_lcao(
    int, int, bool, Charge_Mixing &, module_dm::DensityMatrix<std::complex<double>, double> &, const Input_para &);
#endif
} // namespace mixing_driver
