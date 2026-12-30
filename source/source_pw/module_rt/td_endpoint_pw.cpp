#include "source_pw/module_rt/td_endpoint_pw.h"

#include "source_base/parallel_device.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_estate/elecstate_tools.h"
#include "source_estate/module_charge/chg_symm.h"

#include <algorithm>
#include <limits>

namespace pw
{
template <typename T, typename Device>
void orth_init_pw(
    hsolver::TDOrbOps<T, Device> &orbitals,
    hsolver::HSOperator<T, Device> &op,
    psi::Psi<T, Device> &current,
    elecstate::ElecStatePW<T, Device> &estate,
    Charge &charge,
    UnitCell &cell,
    const ModulePW::PW_Basis &rhod,
    int nspin,
    int nbands,
    int iter)
{
    ModuleBase::timer::start("pw", "orth_init_pw");
    // Padding remains zero even when physical orbital corrections are disabled.
    if (!orbitals.orth_enabled())
    {
        orbitals.zero_padding(&current);
    }
    else
    {
        int changed = orbitals.correct(&current, 0, iter, false);
        // Occupations and density construction contain collectives across pools.
        Parallel_Reduce::reduce_all(changed);
        if (changed > 0)
        {
            orbitals.cal_band_energy(op, current, &estate.ekb);
            elecstate::calculate_weights(
                estate.ekb, estate.wg, estate.klist, estate.eferm, estate.f_en, estate.nelec_spin, nbands,
                estate.skip_weights);
            elecstate::calEBand(estate.ekb, estate.wg, estate.f_en);

            estate.psiToRho(current);
            module_charge::symmetrize_rho(nspin, charge, &rhod, cell.symm);
        }
    }
    ModuleBase::timer::end("pw", "orth_init_pw");
}

template <typename T, typename Device>
void prep_td_rho(
    const psi::Psi<T, Device> &current,
    elecstate::ElecStatePW<T, Device> *estate,
    Charge *charge,
    UnitCell *cell,
    const ModulePW::PW_Basis &rhod,
    const bool &rho_ready,
    const int &nspin,
    const int &imp_sol)
{
    ModuleBase::timer::start("pw", "prep_td_rho");
    // Rebuild after orbital correction or acceptance of an unconverged trial.
    if (!rho_ready)
    {
        estate->psiToRho(current);
        module_charge::symmetrize_rho(nspin, *charge, &rhod, cell->symm);
    }
    charge->save_rho_before_sum_band();

    // Retain the solvent update at electronic acceptance, independently of velocity correction.
    if (!rho_ready || imp_sol != 0)
    {
        estate->pot->update_from_charge(charge, cell);
    }
    ModuleBase::timer::end("pw", "prep_td_rho");
}

namespace
{
void cal_end_ks(elecstate::ElecState *estate, const UnitCell &cell, const Input_para &input)
{
    ModuleBase::timer::Scope timer("pw", "cal_end_ks");
    elecstate::calEBand(estate->ekb, estate->wg, estate->f_en);
    estate->f_en.deband = estate->cal_delta_eband(cell);
    estate->f_en.descf = 0.0;
    // Discard the SCF force correction of the previous density.
    estate->vnew_exist = false;
    estate->cal_energies(2, input.imp_sol, input.sc_mag_switch, input.dft_plus_u, input.assume_isolated);
}

} // namespace

template <typename T, typename Device>
TDEndpointPW<T, Device>::TDEndpointPW(
    const ModulePW::PW_Basis_K &basis,
    pseudopot_cell_vnl &pp,
    const elecstate::TDFieldManager &field,
    hsolver::TDOrbOps<T, Device> &orbitals,
    const Input_para &input,
    const CurrentRequest &currents)
    : field_(field), orbitals_(orbitals), input_(input), currents_(need_current(currents)),
      torque_(input.nspin == 4 && input.td_out_torque), projector_(basis, pp), pi_(basis, pp)
{
}

template <typename T, typename Device>
TDEndpointResult TDEndpointPW<T, Device>::sample(
    const UnitCell &cell,
    TDHamiltPW<T, Device> &op,
    const psi::Psi<T, Device> &wave,
    elecstate::ElecState *estate,
    bool rebuild_energy,
    bool need_force)
{
    ModuleBase::timer::Scope timer("TDEndpointPW", "sample");
    TDEndpointResult result;
    const Real *veff = estate->pot->template get_veff_smooth_data<Real>();
    result.nl = op.bind_endpoint(cell, veff, field_.A_right_ha());

    hamilt::NLProjPW<Real, Device> *projectors = op.projectors();
    const bool motion = projectors != nullptr && !result.nl.velocities().empty();
    const bool inertia = motion && need_force;
    const bool project = projectors != nullptr && (motion || currents_ || torque_ || need_force);
    const int order = inertia ? 2 : (motion || currents_ ? 1 : 0);
    result.has_orb_deriv = input_.propagator == 4 && input_.td_out_stat;
    const bool need_hpsi = rebuild_energy || inertia || result.has_orb_deriv;
    if (motion)
    {
        pi_.begin(cell, result.nl.velocities(), estate->wg, inertia);
    }

    ModuleBase::matrix *energies = rebuild_energy ? &estate->ekb : nullptr;
    const int old_k = wave.get_current_k();
    for (int ik = 0; ik < wave.get_nk(); ++ik)
    {
        T *image = nullptr;
        if (need_hpsi)
        {
            image = orbitals_.cal_band_k(op, wave, ik, energies);
        }
        if (project)
        {
            wave.fix_k(ik);
            const int spin = estate->klist->isk[ik];
            const T *overlap = need_hpsi ? op.projections() : nullptr;
            T *grad = projector_.project_k(cell, *projectors, spin, wave, overlap, order, &result.nl);
            if (motion)
            {
                pi_.accum_k(cell, spin, wave, image, result.nl, grad);
            }
        }
        if (result.has_orb_deriv)
        {
            // Project in place only after the nuclear derivatives have consumed the full H psi.
            orbitals_.accum_deriv_k(wave, estate->wg, image, &result.orb_deriv);
        }
    }
    wave.fix_k(old_k);

    if (result.has_orb_deriv)
    {
        Parallel_Reduce::reduce_all(result.orb_deriv.data(), 2);
    }
    if (motion)
    {
        const ModuleBase::Vector3<double> shift_rate = op.nl_shift_rate(field_);
        result.nuclear = pi_.reduce_pi(cell, shift_rate);
    }
    else
    {
        result.nuclear.pi.create(cell.nat, 3);
    }
    if (rebuild_energy)
    {
        cal_end_ks(estate, cell, input_);
    }
    return result;
}

template <typename T, typename Device>
void TDEndpointPW<T, Device>::for_each_eij(
    TDHamiltPW<T, Device> &op,
    const psi::Psi<T, Device> &current,
    const K_Vectors &kv,
    const std::function<void(int, int, const std::vector<std::complex<double>> &)> &consume)
{
    ModuleBase::timer::Scope timer("TDEndpointPW", "for_each_eij");
    const int wave_k = current.get_current_k();
    const int hamilt_k = op.current_k();
    const int nk = kv.get_nkstot() / (input_.nspin == 2 ? 2 : 1);
    const Parallel_Kpoints &pools = kv.para_k;
    const bool main_rank = pools.my_pool == 0 && pools.rank_in_pool == 0;

    for (int global_k = 0; global_k < kv.get_nkstot(); ++global_k)
    {
        const int physical_k = global_k % nk;
        const int spin = global_k / nk;
        int owner = 0;
        int local_k = global_k;
#ifdef __MPI
        owner = pools.whichpool[physical_k];
        local_k = physical_k - pools.startk_pool[owner] + spin * pools.nks_pool[owner];
#endif

        std::vector<std::complex<double>> eij;
        if (pools.my_pool == owner)
        {
            eij = orbitals_.cal_eij(op, current, local_k);
        }

#ifdef __MPI
        // Each pool already has the full matrix; transfer only one copy to the main rank.
        if (owner != 0 && pools.rank_in_pool == 0 && (main_rank || pools.my_pool == owner))
        {
            const size_t elements = static_cast<size_t>(current.get_nbands()) * current.get_nbands();
            if (main_rank)
            {
                eij.resize(elements);
            }
            MPI_Comm world = MPI_COMM_WORLD;
            const int source = pools.get_startpro_pool(owner);
            const size_t max_count = std::numeric_limits<int>::max();
            for (size_t offset = 0; offset < elements; offset += max_count)
            {
                const int count = static_cast<int>(std::min(max_count, elements - offset));
                if (main_rank)
                {
                    Parallel_Common::recv_data(eij.data() + offset, count, source, 0, world, MPI_STATUS_IGNORE);
                }
                else
                {
                    Parallel_Common::send_data(eij.data() + offset, count, 0, 0, world);
                }
            }
        }
#endif

        if (main_rank)
        {
            consume(physical_k, spin, eij);
        }
    }

    current.fix_k(wave_k);
    op.update_k(hamilt_k);
}

template void orth_init_pw(
    hsolver::TDOrbOps<std::complex<float>, base_device::DEVICE_CPU> &,
    hsolver::HSOperator<std::complex<float>, base_device::DEVICE_CPU> &,
    psi::Psi<std::complex<float>, base_device::DEVICE_CPU> &,
    elecstate::ElecStatePW<std::complex<float>, base_device::DEVICE_CPU> &,
    Charge &,
    UnitCell &,
    const ModulePW::PW_Basis &,
    int,
    int,
    int);
template void prep_td_rho(
    const psi::Psi<std::complex<float>, base_device::DEVICE_CPU> &,
    elecstate::ElecStatePW<std::complex<float>, base_device::DEVICE_CPU> *,
    Charge *,
    UnitCell *,
    const ModulePW::PW_Basis &,
    const bool &,
    const int &,
    const int &);
template class TDEndpointPW<std::complex<float>, base_device::DEVICE_CPU>;
template void orth_init_pw(
    hsolver::TDOrbOps<std::complex<double>, base_device::DEVICE_CPU> &,
    hsolver::HSOperator<std::complex<double>, base_device::DEVICE_CPU> &,
    psi::Psi<std::complex<double>, base_device::DEVICE_CPU> &,
    elecstate::ElecStatePW<std::complex<double>, base_device::DEVICE_CPU> &,
    Charge &,
    UnitCell &,
    const ModulePW::PW_Basis &,
    int,
    int,
    int);
template void prep_td_rho(
    const psi::Psi<std::complex<double>, base_device::DEVICE_CPU> &,
    elecstate::ElecStatePW<std::complex<double>, base_device::DEVICE_CPU> *,
    Charge *,
    UnitCell *,
    const ModulePW::PW_Basis &,
    const bool &,
    const int &,
    const int &);
template class TDEndpointPW<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template void orth_init_pw(
    hsolver::TDOrbOps<std::complex<float>, base_device::DEVICE_GPU> &,
    hsolver::HSOperator<std::complex<float>, base_device::DEVICE_GPU> &,
    psi::Psi<std::complex<float>, base_device::DEVICE_GPU> &,
    elecstate::ElecStatePW<std::complex<float>, base_device::DEVICE_GPU> &,
    Charge &,
    UnitCell &,
    const ModulePW::PW_Basis &,
    int,
    int,
    int);
template void prep_td_rho(
    const psi::Psi<std::complex<float>, base_device::DEVICE_GPU> &,
    elecstate::ElecStatePW<std::complex<float>, base_device::DEVICE_GPU> *,
    Charge *,
    UnitCell *,
    const ModulePW::PW_Basis &,
    const bool &,
    const int &,
    const int &);
template class TDEndpointPW<std::complex<float>, base_device::DEVICE_GPU>;
template void orth_init_pw(
    hsolver::TDOrbOps<std::complex<double>, base_device::DEVICE_GPU> &,
    hsolver::HSOperator<std::complex<double>, base_device::DEVICE_GPU> &,
    psi::Psi<std::complex<double>, base_device::DEVICE_GPU> &,
    elecstate::ElecStatePW<std::complex<double>, base_device::DEVICE_GPU> &,
    Charge &,
    UnitCell &,
    const ModulePW::PW_Basis &,
    int,
    int,
    int);
template void prep_td_rho(
    const psi::Psi<std::complex<double>, base_device::DEVICE_GPU> &,
    elecstate::ElecStatePW<std::complex<double>, base_device::DEVICE_GPU> *,
    Charge *,
    UnitCell *,
    const ModulePW::PW_Basis &,
    const bool &,
    const int &,
    const int &);
template class TDEndpointPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace pw
