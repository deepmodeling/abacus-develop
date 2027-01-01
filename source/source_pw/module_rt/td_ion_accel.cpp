#include "source_pw/module_rt/td_ion_accel.h"

#include "source_base/constants.h"
#include "source_base/mathzone.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_pw/module_pwdft/force_pw.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace pw
{
void finish_ion_force(const UnitCell &cell, const PiDerivs &nuclear, IonForce *force)
{
    const ModuleBase::matrix &hess = nuclear.hess;
    const ModuleBase::matrix &rate = nuclear.rate;
    ModuleBase::timer::start("pw", "finish_ion_force");

    // Position terms remain reusable; every call overwrites the assembled Ehrenfest force and diagnostics.
    const ModuleBase::matrix &position = force->position.total;
    force->total.create(cell.nat, 3);
    force->vel_force.create(cell.nat, 3);
    force->reaction.create(cell.nat, 3);
    force->residual = 0.0;
    constexpr int component[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};

    int atom = 0;
    for (int it = 0; it < cell.ntype; ++it)
    {
        const double mass = cell.atoms[it].mass / ModuleBase::AU_to_MASS;
        for (int ia = 0; ia < cell.atoms[it].na; ++ia, ++atom)
        {
            const ModuleBase::Vector3<int> &movable = cell.atoms[it].mbl[ia];
            if (hess.nr == 0)
            {
                for (int i = 0; i < 3; ++i)
                {
                    force->total(atom, i) = position(atom, i);
                    force->reaction(atom, i) = movable[i] == 0 ? -position(atom, i) : 0.0;
                }
                continue;
            }

            // Restrict the RT-TDDFT inertia equation to movable directions, keeping constrained accelerations zero.
            int free[3] = {};
            int n = 0;
            for (int i = 0; i < 3; ++i)
            {
                if (movable[i] != 0)
                {
                    free[n++] = i;
                }
            }

            // Assemble (M-Q)a=F+g, where Q is the velocity Hessian and g is the acceleration-independent Pi rate.
            double matrix[9] = {};
            double rhs[3] = {};
            double accel[3] = {};
            for (int i = 0; i < n; ++i)
            {
                // The inertia equation uses Hartree units; common PW position forces are stored in Ry/Bohr.
                rhs[i] = 0.5 * position(atom, free[i]) + rate(atom, free[i]);
                for (int j = 0; j < n; ++j)
                {
                    matrix[j * n + i] = (i == j ? mass : 0.0) - hess(atom, component[free[i]][free[j]]);
                }
            }

            if (n > 0)
            {
                // The symmetric indefinite solver handles physical inertia corrections without assuming positive
                // definiteness.
                constexpr char uplo = 'U';
                constexpr int nrhs = 1;
                constexpr int lwork = 3;
                int pivot[3] = {};
                double work[3] = {};
                int status = 0;
                dsysv_(&uplo, &n, &nrhs, matrix, &n, pivot, rhs, &n, work, &lwork, &status);
                if (status != 0)
                {
                    const int atom_number = atom + 1;
                    const std::string message = "Effective inertia solve failed for atom " +
                                                std::to_string(atom_number) + ", LAPACK info=" + std::to_string(status);
                    ModuleBase::WARNING_QUIT("finish_ion_force", message);
                }

                for (int i = 0; i < n; ++i)
                {
                    accel[free[i]] = rhs[i];
                }
            }

            // Recover the full Pi rate g+Qa after solving the coupled Cartesian accelerations.
            for (int i = 0; i < 3; ++i)
            {
                const double pos_ha = 0.5 * position(atom, i);
                const double rhs_force = pos_ha + rate(atom, i);
                double dpi = rate(atom, i);
                double scale = std::abs(rhs_force);
                for (int j = 0; j < 3; ++j)
                {
                    const double q = hess(atom, component[i][j]);
                    dpi += q * accel[j];
                    const double inertia_force = ((i == j ? mass : 0.0) - q) * accel[j];
                    scale += std::abs(inertia_force);
                }
                const double residual = mass * accel[i] - pos_ha - dpi;
                if (!std::isfinite(residual) || !std::isfinite(scale))
                {
                    ModuleBase::WARNING_QUIT(
                        "finish_ion_force", "Nonfinite effective-inertia solution or force balance.");
                }

                // Export physical forces in Ry/Bohr and record constraint reactions separately.
                force->vel_force(atom, i) = 2.0 * dpi;
                force->total(atom, i) = position(atom, i) + force->vel_force(atom, i);
                if (movable[i] == 0)
                {
                    // The force balance in a fixed direction gives the reaction required to maintain its zero
                    // acceleration.
                    force->reaction(atom, i) = 2.0 * residual;
                }
                else
                {
                    const double denominator = std::max(scale, std::numeric_limits<double>::min());
                    const double rel_residual = std::abs(residual) / denominator;
                    force->residual = std::max(force->residual, rel_residual);
                }
            }
        }
    }

    force->net_force = ModuleBase::net_force_vector(cell.nat, force->total);
    ModuleBase::timer::end("pw", "finish_ion_force");
}

template <typename Device>
void correct_ion_force(
    UnitCell &cell,
    const PiDerivs &nuclear,
    const hamilt::NLOrbData &nl,
    const elecstate::ElecState &estate,
    const ModulePW::PW_Basis_K &basis,
    const pseudopot_cell_vnl &pp,
    const psi::Psi<std::complex<double>, Device> &wave,
    IonForce *force)
{
    if (nuclear.hess.nr == 0)
    {
        return;
    }
    // At fixed positions the traveling projectors are the only velocity-dependent position force.
    Forces<double, Device> ff(cell.nat);
    ff.update_nl_force(nl, estate, basis, pp, cell, &wave, &force->position);
    finish_ion_force(cell, nuclear, force);
}

template void correct_ion_force(
    UnitCell &,
    const PiDerivs &,
    const hamilt::NLOrbData &,
    const elecstate::ElecState &,
    const ModulePW::PW_Basis_K &,
    const pseudopot_cell_vnl &,
    const psi::Psi<std::complex<double>, base_device::DEVICE_CPU> &,
    IonForce *);
#if defined(__CUDA) || defined(__ROCM)
template void correct_ion_force(
    UnitCell &,
    const PiDerivs &,
    const hamilt::NLOrbData &,
    const elecstate::ElecState &,
    const ModulePW::PW_Basis_K &,
    const pseudopot_cell_vnl &,
    const psi::Psi<std::complex<double>, base_device::DEVICE_GPU> &,
    IonForce *);
#endif
} // namespace pw
