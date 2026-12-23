#include "source_pw/module_rt/td_ion_pi_pw.h"
#include "source_base/kernels/math_kernel_op.h"
#include "source_base/module_container/ATen/core/tensor_reserve.h"
#include "source_base/parallel_reduce.h"
#include "source_pw/module_rt/kernels/ion_deriv_op.h"
#include "source_pw/module_rt/kernels/ion_pi_op.h"
#include <algorithm>

namespace pw
{
template <typename Real, typename Device>
void TDIonPiPW<Real, Device>::begin(
    const UnitCell &cell,
    const std::vector<ModuleBase::Vector3<double>> &ion_vel,
    const ModuleBase::matrix &wg,
    bool need_inertia)
{
    inertia_ = need_inertia;
    phase_rate_ = inertia_ && std::any_of(
                                  ion_vel.begin(), ion_vel.end(),
                                  [](const ModuleBase::Vector3<double> &v) { return v.norm2() != 0.0; });
    const int nkb = pp_.nkb;
    const int ld = basis_.npwk_max;
    const int cols = wg.nc * cell.get_npol();
    const int meta_size = cell.nat + 1 + (phase_rate_ ? nkb : 0);
    ct::reserve_buffer<int, Device>(&offsets_, meta_size);

    // Each pool rank needs atom metadata for its local RT-TDDFT projector phase derivatives.
    host_off_.resize(meta_size);
    std::vector<int> &indices = host_off_;
    int atom = 0;
    int proj = 0;
    for (int it = 0; it < cell.ntype; ++it)
    {
        for (int ia = 0; ia < cell.atoms[it].na; ++ia, ++atom)
        {
            indices[atom] = proj;
            for (int p = 0; p < cell.atoms[it].ncpp.nh; ++p, ++proj)
            {
                if (phase_rate_)
                {
                    indices[cell.nat + 1 + proj] = atom;
                }
            }
        }
    }
    indices[cell.nat] = nkb;
    base_device::memory::synchronize_memory_op<int, Device, base_device::DEVICE_CPU>()(
        offsets_.template data<int>(), indices.data(), indices.size());

    if (phase_rate_)
    {
        ct::reserve_buffer<Real, Device>(&phase_q_, 3 * ld);
        ct::reserve_buffer<Real, Device>(&phase_vel_, 3 * cell.nat);

        base_device::memory::cast_memory_op<Real, double, Device, base_device::DEVICE_CPU>()(
            phase_vel_.template data<Real>(), reinterpret_cast<const double *>(ion_vel.data()), 3 * cell.nat);
        phase_host_.resize(3 * ld);
    }

    const std::int64_t sum_size = (inertia_ ? 12 : 3) * static_cast<std::int64_t>(cell.nat);
    if (basis_.poolrank == 0)
    {
        // Only the pool root accumulates RT-TDDFT ionic derivatives from the reduced overlaps.
        const std::int64_t weight_size = static_cast<std::int64_t>(wg.nr) * wg.nc;
        ct::reserve_buffer<double, Device>(&weights_, weight_size);
        base_device::memory::synchronize_memory_op<double, Device, base_device::DEVICE_CPU>()(
            weights_.template data<double>(), wg.c, weight_size);

        const int tiles = (cols + pi_tile - 1) / pi_tile;
        const std::int64_t partial_size = tiles > 1 ? sum_size * tiles : 0;
        ct::reserve_buffer<double, Device>(&sums_, sum_size + partial_size);
        double *sums = sums_.template data<double>();
        base_device::memory::set_memory_op<double, Device>()(sums, 0, sum_size);
    }
}

template <typename Real, typename Device>
void TDIonPiPW<Real, Device>::accum_k(
    const UnitCell &cell,
    int spin,
    const psi::Psi<Complex, Device> &orbitals,
    const Complex *hp,
    const hamilt::NLOrbData &orbs,
    Complex *grad)
{
    const ModulePW::PW_Basis_K &basis = basis_;
    const pseudopot_cell_vnl &pp = pp_;
    const int ik = orbitals.get_current_k();
    const int npol = orbitals.get_npol();
    const int cols = orbitals.get_nbands() * npol;
    const Complex *wave = orbitals.get_pointer();
    const int nkb = pp.nkb;
    const int ld = basis.npwk_max;
    const int npw = basis.npwk[ik];
    const int64_t proj_size = static_cast<int64_t>(ld) * nkb;
    const int64_t sum_size = (inertia_ ? 12 : 3) * static_cast<int64_t>(cell.nat);
    const bool pool_root = basis.poolrank == 0;
    const int *offsets = offsets_.template data<int>();
    const int *atoms = offsets + cell.nat + 1;
    double *sums = pool_root ? sums_.template data<double>() : nullptr;
    double *partial = pool_root ? sums + sum_size : nullptr;
    std::vector<Real> &q = phase_host_;

    if (inertia_)
    {
        const Complex *sample_beta = orbs.beta<Complex>(ik);
        Complex *deriv_scratch = grad + 3 * proj_size;
        Complex *hc = h_work_.project(sample_beta, grad, hp, npw, ld, nkb, cols, 3, 0, nullptr);
        h_work_.contract(cell, pp, spin, cols, npol, 3, 0, Real(1), basis, hc, false);
        if (pool_root)
        {
            // Pi uses Hartree. Convert only the four reduced overlap blocks, keeping H psi in Ry.
            const Complex half(Real(0.5), Real(0));
            ModuleBase::scal_op<Real, Device>()(static_cast<int64_t>(4) * nkb * cols, &half, hc, 1);
        }

        // Pack xx separately from the other five Hessians to reuse projection storage without repeating beta overlaps.
        const Complex *hess_beta = deriv_scratch;
        const Complex *other_hess = hess_beta + proj_size;
        Complex *qc = q_work_.project(hess_beta, other_hess, wave, npw, ld, nkb, cols, 5, 0, nullptr);
        q_work_.contract(cell, pp, spin, cols, npol, 5, 0, Real(1), basis, qc, false);

        // Stationary nuclei have no translation-phase rate, while Hpsi and the velocity Hessian remain active in
        // RT-TDDFT.
        Complex *rc = nullptr;
        if (phase_rate_)
        {
            // The retained translation phase depends on G+k, while A-v shifts only the projector's radial and angular
            // factors.
            for (int ig = 0; ig < npw; ++ig)
            {
                const ModuleBase::Vector3<double> gk = basis.getgpluskcar(ik, ig) * cell.tpiba;
                for (int d = 0; d < 3; ++d)
                {
                    q[3 * ig + d] = static_cast<Real>(gk[d]);
                }
            }

            base_device::memory::synchronize_memory_op<Real, Device, base_device::DEVICE_CPU>()(
                phase_q_.template data<Real>(), q.data(), 3 * npw);

            const Real *qptr = phase_q_.template data<Real>();
            const Real *vel = phase_vel_.template data<Real>();
            Complex *phase_beta = deriv_scratch;
            ion_phase_op<Real, Device>()(npw, ld, nkb, atoms, qptr, vel, sample_beta, grad, phase_beta);

            const Complex *phase_grad = phase_beta + proj_size;
            rc = r_work_.project(phase_beta, phase_grad, wave, npw, ld, nkb, cols, 3, 0, nullptr);
            r_work_.contract(cell, pp, spin, cols, npol, 3, 0, Real(1), basis, rc, false);
        }

        if (pool_root)
        {
            const double *weights = weights_.template data<double>() + static_cast<int64_t>(ik) * orbitals.get_nbands();
            ion_deriv_op<Real, Device>()(
                cell.nat, nkb, cols, npol, offsets, weights, orbs.grad<Complex>(ik), orbs.dproj<Complex>(ik),
                orbs.dgrad<Complex>(ik), hc, rc, qc, partial, sums);
        }
    }

    // Pi is required for the endpoint energy even when the inertia and rate were not requested.
    if (pool_root)
    {
        const double *weights = weights_.template data<double>() + static_cast<int64_t>(ik) * orbitals.get_nbands();
        double *pi_sum = sums + (inertia_ ? 9 * cell.nat : 0);
        ion_pi_op<Real, Device>()(
            cell.nat, nkb, cols, npol, offsets, weights, orbs.grad<Complex>(ik), orbs.dproj<Complex>(ik), partial,
            pi_sum);
    }
}

template <typename Real, typename Device>
PiDerivs TDIonPiPW<Real, Device>::reduce_pi(const UnitCell &cell, const ModuleBase::Vector3<double> &adot)
{
    PiDerivs result;
    const bool pool_root = basis_.poolrank == 0;
    const int components = inertia_ ? 12 : 3;
    const int64_t sum_size = static_cast<int64_t>(components) * cell.nat;
    const double *sums = pool_root ? sums_.template data<double>() : nullptr;
    ModuleBase::matrix packed(cell.nat, components);

    // Each pool contributes once because overlaps have already been reduced within that pool.
    if (pool_root)
    {
        base_device::memory::synchronize_memory_op<double, base_device::DEVICE_CPU, Device>()(packed.c, sums, sum_size);
    }
    Parallel_Reduce::reduce_all(packed.c, sum_size);

    result.pi.create(cell.nat, 3, false);
    if (!inertia_)
    {
        std::copy(packed.c, packed.c + 3 * cell.nat, result.pi.c);
        return result;
    }

    // Unpack six symmetric Hessian entries and three rate entries per atom, followed by all Pi vectors.
    ModuleBase::matrix &pi = result.pi;
    ModuleBase::matrix &hess = result.hess;
    ModuleBase::matrix &rate = result.rate;
    hess.create(cell.nat, 6, false);
    rate.create(cell.nat, 3, false);
    constexpr int component[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
    for (int ia = 0; ia < cell.nat; ++ia)
    {
        for (int d = 0; d < 6; ++d)
        {
            hess(ia, d) = packed.c[9 * ia + d];
        }

        for (int i = 0; i < 3; ++i)
        {
            pi(ia, i) = packed.c[9 * cell.nat + 3 * ia + i];
            rate(ia, i) = packed.c[9 * ia + i + 6];
            // The A-v momentum shift makes dPi/dA equal to minus the nuclear velocity Hessian.
            for (int j = 0; j < 3; ++j)
            {
                rate(ia, i) -= hess(ia, component[i][j]) * adot[j];
            }
        }
    }
    return result;
}

template class TDIonPiPW<float, base_device::DEVICE_CPU>;
template class TDIonPiPW<double, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class TDIonPiPW<float, base_device::DEVICE_GPU>;
template class TDIonPiPW<double, base_device::DEVICE_GPU>;
#endif
} // namespace pw
