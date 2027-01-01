#include "source_cell/ionic_state.h"
#include "source_pw/module_pwdft/nl_orb_data.h"
#include "source_pw/module_pwdft/nl_proj_pw.h"
#include "source_pw/module_rt/td_ion_pi_pw.h"
#include "source_pw/module_rt/unittests/td_test_utils.h"

#include <algorithm>

namespace td_test
{
class IonDerivatives : public Observables
{
  protected:
    double nl_energy(const ModuleBase::Vector3<double> &a, const std::vector<ModuleBase::Vector3<double>> &vel)
    {
        const Vector beta = projectors(a, vel);
        const int size = psi_->get_nbasis();
        double energy = 0.0;
        for (int band = 0; band < psi_->get_nbands(); ++band)
        {
            const Complex *data = psi_->get_pointer() + band * size;
            const Vector wave(data, data + size);
            for (int atom = 0; atom < cell_.nat; ++atom)
            {
                const Vector hwave = nonlocal(beta, wave, atom);
                energy += state_.wg(0, band) * inner(wave, hwave).real();
            }
        }
        return energy;
    }

    pw::PiDerivs sample_pi(
        const ModuleBase::Vector3<double> &a,
        const ModuleBase::Vector3<double> &adot,
        const std::vector<ModuleBase::Vector3<double>> &vel,
        const bool inertia)
    {
        const int ld = basis_.npwk_max;
        const int cols = psi_->get_nbands() * 2;
        hamilt::NLProjPW<double, Device> cache(cell_, basis_, pp_);
        cache.select(unitcell::cell_positions(cell_), vel, a);
        hamilt::NLOrbProjector<double, Device> projector(basis_, pp_);
        hamilt::NLOrbData orbs = hamilt::NLOrbData::sample(hamilt::NLCoupling(2), a, vel);
        Complex *deriv = projector.project_k(cell_, cache, 0, *psi_, nullptr, inertia ? 2 : 1, &orbs);

        Vector hp(cols * ld);
        const int size = psi_->get_nbasis();
        for (int band = 0; band < psi_->get_nbands(); ++band)
        {
            const Complex *data = psi_->get_pointer() + band * size;
            const Vector wave(data, data + size);
            const Vector hwave = hamiltonian(a, vel, wave);
            // The reference Hamiltonian is in Hartree. The endpoint operator returns Ry.
            std::transform(
                hwave.begin(), hwave.end(), hp.begin() + band * size, [](Complex value) { return 2.0 * value; });
        }
        pw::TDIonPiPW<double, Device> accumulator(basis_, pp_);
        accumulator.begin(cell_, vel, state_.wg, inertia);
        accumulator.accum_k(cell_, 0, *psi_, hp.data(), orbs, deriv);
        return accumulator.reduce_pi(cell_, adot);
    }
};

TEST_F(IonDerivatives, PiAndHessianMatchVelocityDifferences)
{
    const ModuleBase::Vector3<double> a(0.13, -0.07, 0.09);
    const ModuleBase::Vector3<double> adot(0.0, 0.0, 0.0);
    std::vector<ModuleBase::Vector3<double>> vel{{0.04, -0.02, 0.01}, {-0.03, 0.01, 0.02}};
    constexpr int component[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
    const pw::PiDerivs full = sample_pi(a, adot, vel, true);
    const pw::PiDerivs pi_only = sample_pi(a, adot, vel, false);
    const double epsilon = 1e-4;
    double signal = 0.0;
    for (int atom = 0; atom < cell_.nat; ++atom)
    {
        for (int axis = 0; axis < 3; ++axis)
        {
            vel[atom][axis] += epsilon;
            const double plus_energy = nl_energy(a, vel);
            const pw::PiDerivs plus = sample_pi(a, adot, vel, false);
            vel[atom][axis] -= 2.0 * epsilon;
            const double minus_energy = nl_energy(a, vel);
            const pw::PiDerivs minus = sample_pi(a, adot, vel, false);
            vel[atom][axis] += epsilon;
            const double energy_deriv = (plus_energy - minus_energy) / (2.0 * epsilon);
            EXPECT_NEAR(full.pi(atom, axis), energy_deriv, 1e-6);
            EXPECT_NEAR(full.pi(atom, axis), pi_only.pi(atom, axis), 1e-13);
            signal += std::abs(full.pi(atom, axis));
            for (int row = 0; row < 3; ++row)
            {
                const double pi_deriv = (plus.pi(atom, row) - minus.pi(atom, row)) / (2.0 * epsilon);
                EXPECT_NEAR(full.hess(atom, component[row][axis]), pi_deriv, 1e-5);
            }
        }
    }
    EXPECT_GT(signal, 1e-6);
}

TEST_F(IonDerivatives, RateMatchesElectronicPositionAndFieldEvolution)
{
    const ModuleBase::Vector3<double> a(0.13, -0.07, 0.09);
    const ModuleBase::Vector3<double> adot(0.02, -0.01, 0.03);
    std::vector<ModuleBase::Vector3<double>> vel{{0.04, -0.02, 0.01}, {-0.03, 0.01, 0.02}};
    const int size = psi_->get_nbasis();
    const int count = size * psi_->get_nbands();
    const Vector original(psi_->get_pointer(), psi_->get_pointer() + count);
    const std::vector<ModuleBase::Vector3<double>> tau = cell_.atoms[0].tau;
    const ModuleBase::Matrix3 inverse = cell_.latvec.Inverse();
    const double epsilon = 1e-4;

    // Zero instantaneous velocity still permits a nonzero electronic contribution to dPi/dt.
    for (const bool moving : {true, false})
    {
        if (!moving)
        {
            std::fill(vel.begin(), vel.end(), ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
        }
        const pw::PiDerivs full = sample_pi(a, adot, vel, true);
        Vector derivative(count);
        for (int band = 0; band < psi_->get_nbands(); ++band)
        {
            const Vector wave(original.begin() + band * size, original.begin() + (band + 1) * size);
            const Vector hwave = hamiltonian(a, vel, wave);
            for (int i = 0; i < size; ++i)
            {
                derivative[band * size + i] = Complex(0.0, -1.0) * hwave[i];
            }
        }
        pw::PiDerivs samples[2];
        for (int side = 0; side < 2; ++side)
        {
            const double dt = side == 0 ? epsilon : -epsilon;
            for (int i = 0; i < count; ++i)
            {
                psi_->get_pointer()[i] = original[i] + dt * derivative[i];
            }
            for (int atom = 0; atom < cell_.nat; ++atom)
            {
                cell_.atoms[0].tau[atom] = tau[atom] + vel[atom] * (dt / cell_.lat0);
                cell_.atoms[0].taud[atom] = cell_.atoms[0].tau[atom] * inverse;
            }
            sf_.cal_phase(cell_, basis_, false);
            const ModuleBase::Vector3<double> field = a + adot * dt;
            samples[side] = sample_pi(field, adot, vel, false);
        }
        double signal = 0.0;
        for (int atom = 0; atom < cell_.nat; ++atom)
        {
            for (int axis = 0; axis < 3; ++axis)
            {
                const double rate = (samples[0].pi(atom, axis) - samples[1].pi(atom, axis)) / (2.0 * epsilon);
                EXPECT_NEAR(full.rate(atom, axis), rate, 1e-7);
                signal += std::abs(full.rate(atom, axis));
            }
        }
        EXPECT_GT(signal, 1e-6);
        std::copy(original.begin(), original.end(), psi_->get_pointer());
        cell_.atoms[0].tau = tau;
        for (int atom = 0; atom < cell_.nat; ++atom)
        {
            cell_.atoms[0].taud[atom] = tau[atom] * inverse;
        }
        sf_.cal_phase(cell_, basis_, false);
    }
}

TEST_F(IonDerivatives, ProjectorSamplesMatchFreshConstruction)
{
    hamilt::NLProjPW<double, Device> cache(cell_, basis_, pp_);
    const std::vector<ModuleBase::Vector3<double>> origin = cell_.atoms[0].tau;
    const ModuleBase::Vector3<double> zero(0.0, 0.0, 0.0);
    std::vector<ModuleBase::Vector3<double>> vel(2, zero);
    cache.select(origin, vel, zero);
    ct::Tensor endpoint;
    endpoint.CopyFrom(cache.beta(0));
    const Complex *held = endpoint.data<Complex>();
    const int count = pp_.nkb * basis_.npwk_max;
    const Vector saved(held, held + count);
    double signal = 0.0;
    std::vector<ModuleBase::Vector3<double>> tau = origin;
    ModuleBase::Vector3<double> a(0.0, 0.0, 0.0);
    for (int step = 1; step <= 6; ++step)
    {
        // Change one part of the cache key at a time, retaining the endpoint throughout.
        if (step % 3 == 1)
        {
            vel[1].y -= 0.02;
        }
        else if (step % 3 == 2)
        {
            a.x += 0.03;
        }
        else
        {
            tau[0].x += 0.01;
        }
        cache.select(tau, vel, a);
        const Complex *actual = cache.beta(0).data<Complex>();
        hamilt::NLProjPW<double, Device> fresh(cell_, basis_, pp_);
        fresh.select(tau, vel, a);
        const Complex *expected = fresh.beta(0).data<Complex>();
        for (int i = 0; i < count; ++i)
        {
            EXPECT_NEAR(std::abs(actual[i] - expected[i]), 0.0, 1e-13);
            EXPECT_EQ(held[i], saved[i]);
            signal += std::norm(actual[i] - saved[i]);
        }
    }
    EXPECT_GT(signal, 1e-6);
    std::fill(vel.begin(), vel.end(), zero);
    cache.select(origin, vel, zero);
    const Complex *restored = cache.beta(0).data<Complex>();
    for (int i = 0; i < count; ++i)
    {
        EXPECT_EQ(restored[i], saved[i]);
    }
}
} // namespace td_test
