#include "source_pw/module_rt/td_pi_sample.h"
#include "source_base/kernels/math_kernel_op.h"
#include "source_base/module_container/ATen/core/tensor_reserve.h"
#include "source_base/timer.h"
#include "source_cell/ionic_state.h"
#include "source_hsolver/module_linalg/orb_buffer.h"
#include "source_pw/module_rt/td_pw.h"

namespace pw
{
template <typename Real, typename Device>
void TDPiSamplePW<Real, Device>::clear_sample(TDHamiltPW<Complex, Device> *hamilt)
{
    ready_ = false;
    // Release borrowed pointers before allowing their projector sample to be recycled.
    orbs_.clear();
    if (hamilt != nullptr && hamilt->projectors() != nullptr)
    {
        hamilt->projectors()->drop_endpoint();
    }
}

template <typename Real, typename Device>
const PiDerivs &TDPiSamplePW<Real, Device>::cal_pi(
    const UnitCell &cell,
    const ModulePW::PW_Basis_K &basis,
    const K_Vectors &kv,
    pseudopot_cell_vnl *pp,
    const psi::Psi<Complex, Device> &psi,
    const ModuleBase::matrix &wg,
    const elecstate::TDFieldManager &field,
    const int &vg_nl,
    const bool &nl_motion,
    const Real *veff,
    const bool &need_inertia,
    const bool &need_grad,
    TDHamiltPW<Complex, Device> *hamilt,
    hsolver::TDOrbOps<Complex, Device> *orbitals,
    ModuleBase::matrix *energies)
{
    ModuleBase::timer::start("TDPiSamplePW", "cal_pi");
    const ModuleBase::Vector3<double> &vecpot = field.A_right_ha();
    const std::vector<ModuleBase::Vector3<double>> ion_vel = td_ion_vel(cell, nl_motion);
    const std::vector<ModuleBase::Vector3<double>> tau = unitcell::cell_positions(cell);
    ModuleBase::Vector3<double> a{0.0, 0.0, 0.0};
    ModuleBase::Vector3<double> adot{0.0, 0.0, 0.0};
    if (field.gauge() == 1 && vg_nl != 0)
    {
        a = vecpot;
        adot = field.efield_ha() * -1.0;
    }

    // Every evaluation binds its own endpoint before replacing borrowed products.
    hamilt->bind(veff, vecpot, ion_vel, tau);
    clear_sample(hamilt);

    hamilt::NLProjPW<Real, Device> *projectors = hamilt->projectors();
    const bool motion = !ion_vel.empty();
    const bool zero_derivs = !motion || projectors == nullptr || pp->nkb == 0;
    PiDerivs &result = derivs_;

    // Reuse result storage; active nuclear derivatives are fully overwritten by reduce_pi().
    const int inertia_rows = need_inertia ? cell.nat : 0;
    const int hess_cols = need_inertia ? 6 : 0;
    const int rate_cols = need_inertia ? 3 : 0;
    result.pi.create(cell.nat, 3, zero_derivs);
    result.hess.create(inertia_rows, hess_cols, zero_derivs);
    result.rate.create(inertia_rows, rate_cols, zero_derivs);

    if (projectors == nullptr || pp->nkb == 0)
    {
        if (energies != nullptr)
        {
            orbitals->cal_band_energy(*hamilt, psi, energies);
        }
        ModuleBase::timer::end("TDPiSamplePW", "cal_pi");
        ready_ = true;
        return result;
    }

    const bool calc_inertia = need_inertia && motion;
    const bool pool_root = basis.poolrank == 0;
    const int npol = psi.get_npol();
    const int bands = psi.get_nbands();
    const int cols = bands * npol;
    const int ld = basis.npwk_max;
    const int ngrad = need_grad || motion ? 3 : 0;
    const int ncomp = pool_root ? 1 + ngrad : 0;
    const int order = calc_inertia ? 2 : 1;
    const int64_t block = static_cast<int64_t>(pp->nkb) * cols;
    const int64_t proj_size = static_cast<int64_t>(ld) * pp->nkb;
    const int64_t orb_size = static_cast<int64_t>(ld) * cols;
    const int64_t deriv_size = (calc_inertia ? 9 : ngrad) * proj_size;

    // The derivative buffer holds three gradients followed by six reusable Hessian blocks when inertia is requested.
    ct::reserve_buffer<Complex, Device>(&deriv_, deriv_size);
    Complex *grad = deriv_.template data<Complex>();
    Complex *deriv_scratch = calc_inertia ? grad + 3 * proj_size : nullptr;
    Complex *hp = nullptr;
    if (calc_inertia || energies != nullptr)
    {
        ct::reserve_buffer<Complex, Device>(&hpsi_, orb_size);
        hp = hpsi_.template data<Complex>();
    }

    // Zero velocities suppress translation-phase rates while Pi and the inertia Hessian can remain nonzero.
    bool moving = false;
    for (const ModuleBase::Vector3<double> &vel : ion_vel)
    {
        moving = moving || vel.x != 0.0 || vel.y != 0.0 || vel.z != 0.0;
    }
    const bool phase_rate = calc_inertia && moving;

    if (motion)
    {
        pi_.begin(cell, ion_vel, wg, phase_rate, calc_inertia, pool_root, ld, pp->nkb, cols);
    }
    orbs_.begin(cell, basis.nks, ld, cols, pp->nkb, ngrad, a, ion_vel);
    projectors->hold_endpoint();

    const int old_k = psi.get_current_k();
    for (int ik = 0; ik < basis.nks; ++ik)
    {
        psi.fix_k(ik);
        const int npw = basis.npwk[ik];
        const Complex *wave = psi.get_pointer();
        const Complex *beta_proj = nullptr;

        // One Hpsi supplies band energies, the Pi rate and reusable beta overlaps for this k point.
        if (hp != nullptr)
        {
            base_device::memory::set_memory_op<Complex, Device>()(hp, 0, orb_size);
            hamilt->update_k(ik);
            hamilt->hpsi(wave, hp, psi.get_nbasis(), bands);
            if (energies != nullptr)
            {
                const int dim = hsolver::orb_dim({psi.get_nbasis(), npw, npol, bands});
                double *values = energies->c + ik * energies->nc;
                orbitals->cal_band_dot(wave, hp, psi.get_nbasis(), dim, bands, values);
            }
            beta_proj = hamilt->projections();
            if (calc_inertia)
            {
                const Complex half(Real(0.5), Real(0));
                ModuleBase::scal_op<Real, Device>()(orb_size, &half, hp, 1);
            }
        }

        // Build derivatives at the identical sample and retain products for force and current consumers.
        const Complex *beta = projectors->beta(ik);
        if (ngrad > 0)
        {
            const Complex *sk = projectors->phases(ik);
            grad_.cal_deriv_phase(pp, cell, basis, ik, a, ion_vel, order, sk, grad);
        }

        Complex *coeff = work_.project(beta, grad, wave, npw, ld, pp->nkb, cols, ngrad, ncomp, beta_proj);
        const bool reduced = beta_proj != nullptr;
        const Real scale = Real(0.5);
        work_.contract(cell, *pp, kv.isk[ik], cols, npol, ngrad, ncomp, scale, basis, coeff, reduced);
        const int64_t count = (1 + ngrad + ncomp) * block;
        orbs_.save(ik, count, coeff, beta);

        if (motion)
        {
            pi_.accum_k(
                cell, basis, *pp, ik, kv.isk[ik], cols, npol, phase_rate, calc_inertia, wave, hp, beta, grad,
                deriv_scratch, coeff);
        }
    }
    psi.fix_k(old_k);

    // Publish only complete k-point products and reduce the nuclear derivatives into the retained result storage.
    orbs_.publish();
    if (motion)
    {
        pi_.reduce_pi(cell, adot, calc_inertia, pool_root, &result);
    }

    ready_ = true;
    ModuleBase::timer::end("TDPiSamplePW", "cal_pi");
    return result;
}

template class TDPiSamplePW<float, base_device::DEVICE_CPU>;
template class TDPiSamplePW<double, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class TDPiSamplePW<float, base_device::DEVICE_GPU>;
template class TDPiSamplePW<double, base_device::DEVICE_GPU>;
#endif
} // namespace pw
