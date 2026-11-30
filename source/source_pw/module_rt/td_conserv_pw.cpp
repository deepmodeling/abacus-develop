#include "source_pw/module_rt/td_conserv_pw.h"

#include "source_base/constants.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_estate/module_pot/potential_new.h"

namespace pw
{
TDEnergy cal_end_energy(const elecstate::ElecState &estate, const UnitCell &cell, const ModuleBase::matrix &pi)
{
    ModuleBase::timer::start("pw", "cal_end_energy");
    TDEnergy energy;
    estate.pot->td_field_energy(*estate.charge, energy.elec_field, energy.ion_field);
    energy.smearing = estate.f_en.demet;

    int atom = 0;
    for (int it = 0; it < cell.ntype; ++it)
    {
        const double mass = cell.atoms[it].mass / ModuleBase::AU_to_MASS;
        for (int ia = 0; ia < cell.atoms[it].na; ++ia, ++atom)
        {
            const ModuleBase::Vector3<double> &vel = cell.atoms[it].vel[ia];
            // Nuclear velocities and Pi use Hartree units; output energies use Ry.
            energy.kinetic += mass * vel.norm2();
            for (int d = 0; d < 3; ++d)
            {
                energy.vel_corr -= 2.0 * vel[d] * pi(atom, d);
            }
        }
    }

    // Keep the KS smearing term and let MD add ionic kinetic energy to the returned potential.
    energy.potential = estate.f_en.etot - energy.elec_field + energy.vel_corr;
    energy.total = energy.potential + energy.kinetic;
    energy.total_field = energy.total + energy.elec_field + energy.ion_field;
    ModuleBase::timer::end("pw", "cal_end_energy");
    return energy;
}

TDConserv cal_td_conserv(
    double local_npsi,
    const Charge &charge,
    double omega,
    int pool_rank,
    double orth_before,
    double orth_after,
    bool full_gram)
{
    ModuleBase::timer::start("pw", "cal_td_conserv");
    TDConserv result;
    // Orbital norms are replicated within each k-point pool.
    if (pool_rank == 0)
    {
        result.npsi = local_npsi;
    }
    Parallel_Reduce::reduce_all(result.npsi);

    const int density_spins = charge.nspin == 2 ? 2 : 1;
    for (int spin = 0; spin < density_spins; ++spin)
    {
        for (int ir = 0; ir < charge.nrxx; ++ir)
        {
            result.nrho += charge.rho[spin][ir];
        }
    }
    result.nrho *= omega / charge.rhopw->nxyz;
    Parallel_Reduce::reduce_pool(result.nrho);

    double maxima[] = {orth_before, orth_after};
    if (full_gram)
    {
        Parallel_Reduce::reduce_max(maxima, 2);
    }
    result.orth_before = maxima[0];
    result.orth_after = maxima[1];
    ModuleBase::timer::end("pw", "cal_td_conserv");
    return result;
}
} // namespace pw
