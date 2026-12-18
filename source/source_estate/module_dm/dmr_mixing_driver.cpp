#include "dmr_mixing_driver.h"

#include "dmr_mixing.h"
#include "source_base/tool_quit.h"

namespace module_dm
{
template <typename TK>
void prepare_mixing_dmr(
    DensityMatrix<TK, double> &dm,
    Charge_Mixing &chgmix,
    const bool mixing_restarted,
    const bool mixing_dmr)
{
    if (mixing_restarted && mixing_dmr)
    {
        const int nnr = dm.get_dmr_ptr(1)->get_nnr();
        init_mixing_dmr(chgmix.get_mixing(), chgmix.get_dmr_mdata(), nnr, chgmix.get_mixing_config());
    }
}

template <typename TK>
void save_mixing_dmr(
    DensityMatrix<TK, double> &dm,
    const Charge_Mixing &chgmix,
    const double mixing_restart,
    const bool mixing_dmr)
{
    if (mixing_restart > 0 && mixing_dmr && chgmix.mixing_restart_count > 0)
    {
        dm.save_dmr();
    }
}

template <typename TK>
void finish_mixing_dmr(
    DensityMatrix<TK, double> &dm,
    Charge_Mixing &chgmix,
    const double mixing_restart,
    const bool mixing_dmr)
{
    const bool enabled = mixing_restart > 0 && chgmix.mixing_restart_count > 0 && mixing_dmr;
    if (!enabled)
    {
        return;
    }
    Base_Mixing::Mixing_Data &history = chgmix.get_dmr_mdata();
    if (chgmix.has_fresh_coefficients(history))
    {
        const std::vector<hamilt::HContainer<double> *> &containers = dm.get_dmr_vec();
        const std::vector<std::vector<double>> &saved = dm.get_dmr_save();
        std::vector<double *> output;
        std::vector<const double *> input;
        for (std::size_t spin = 0; spin < containers.size(); ++spin)
        {
            output.push_back(containers[spin]->get_wrapper());
            input.push_back(saved[spin].data());
        }
        const int nnr = containers[0]->get_nnr();
        mix_dmr(output, input, nnr, chgmix.get_mixing(), history, chgmix.get_mixing_config());
    }
    else if (!chgmix.has_equal_history(history))
    {
        ModuleBase::WARNING(
            "module_dm::finish_mixing_dmr", "Charge and DMR mixing histories are out of sync. "
                                            "DMR mixing is skipped until the next mixing reset.");
    }
}

template void prepare_mixing_dmr(
    DensityMatrix<double, double> &,
    Charge_Mixing &,
    bool,
    bool);
template void prepare_mixing_dmr(
    DensityMatrix<std::complex<double>, double> &,
    Charge_Mixing &,
    bool,
    bool);
template void save_mixing_dmr(
    DensityMatrix<double, double> &,
    const Charge_Mixing &,
    double,
    bool);
template void save_mixing_dmr(
    DensityMatrix<std::complex<double>, double> &,
    const Charge_Mixing &,
    double,
    bool);
template void finish_mixing_dmr(
    DensityMatrix<double, double> &,
    Charge_Mixing &,
    double,
    bool);
template void finish_mixing_dmr(
    DensityMatrix<std::complex<double>, double> &,
    Charge_Mixing &,
    double,
    bool);
} // namespace module_dm
