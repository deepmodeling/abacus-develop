#include "source_pw/module_rt/td_pw.h"

#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"

#include <algorithm>

namespace pw
{
void check_td_input(const Input_para &input, int xc_type, bool cal_exx)
{
    if (input.out_current != 0 && input.out_current != 1)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_PW_TDDFT", "PW RT-TDDFT requires out_current=0 or 1.");
    }
    if (input.mdp.md_type != "nve")
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_PW_TDDFT", "PW RT-TDDFT requires md_type=nve.");
    }
    if (input.dft_plus_u != 0)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_PW_TDDFT", "PW RT-TDDFT does not support DFT+U.");
    }
    if (input.sc_mag_switch)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_PW_TDDFT", "PW RT-TDDFT does not support spin constraints.");
    }
    if (xc_type == 3 || xc_type == 5)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_PW_TDDFT", "PW RT-TDDFT does not support meta-GGA.");
    }
    if (cal_exx)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_PW_TDDFT", "PW RT-TDDFT does not support hybrid functional.");
    }
    const bool supported_field = input.td_stype == 0 || input.td_stype == 1 || input.td_stype == 3;
    if ((input.nspin != 1 && input.nspin != 2 && input.nspin != 4) || input.bndpar != 1 || !supported_field)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_PW_TDDFT", "PW RT-TDDFT requires nspin=1, 2 or 4, bndpar=1 and td_stype=0, 1 or 3.");
    }
    if (input.nspin == 4 && !input.noncolin)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_PW_TDDFT", "nspin=4 PW RT-TDDFT requires noncolin=true.");
    }
    if (input.out_elf[0] > 0)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_PW_TDDFT", "PW RT-TDDFT does not support ELF.");
    }
    if (input.mdp.md_restart || input.restart_load)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_PW_TDDFT", "PW RT-TDDFT restart is not supported yet.");
    }
}

void check_td_ions(const Input_para &input)
{
    if (input.td_stype == 3)
    {
        ModuleBase::WARNING_QUIT("check_td_ions", "Periodic dipoles require all PW atoms to have movement flags 0 0 0.");
    }
    // Restrict moving paths to energy terms whose geometry-dependent data are refreshed by the PW RT workflow.
    if (input.vdw_method != "none" || input.efield_flag || input.gate_flag || input.imp_sol == 1 ||
        input.dfthalf_type != 0 || input.assume_isolated == "makov-payne")
    {
        ModuleBase::WARNING_QUIT(
            "ESolver_KS_PW_TDDFT",
            "PW Ehrenfest dynamics does not support the selected energy corrections or static fields.");
    }
    if (input.estep_per_md != 1)
    {
        ModuleBase::WARNING_QUIT("check_td_ions", "Moving-ion PW Ehrenfest dynamics requires estep_per_md=1.");
    }
    if (input.cal_stress || input.mdp.plumed)
    {
        ModuleBase::WARNING_QUIT("check_td_ions", "PW Ehrenfest dynamics requires cal_stress=false and plumed=false.");
    }
}

double td_momentum_bound(const ModulePW::PW_Basis_K &basis, const double tpiba)
{
    ModuleBase::timer::start("pw", "td_momentum_bound");
    double bound = 0.0;
    for (int ik = 0; ik < basis.nks; ++ik)
    {
        for (int ig = 0; ig < basis.npwk[ik]; ++ig)
        {
            bound = std::max(bound, basis.getgpluskcar(ik, ig).norm() * tpiba);
        }
    }
    Parallel_Reduce::reduce_max(bound);
    ModuleBase::timer::end("pw", "td_momentum_bound");
    return bound;
}

double td_sample_bound(
    const double &qmax,
    const ModuleBase::Vector3<double> &a_left,
    const ModuleBase::Vector3<double> &a_right,
    const ModuleBase::Vector3<double> &a_prop,
    const bool &shift_a,
    const std::vector<ModuleBase::Vector3<double>> &vel,
    const unitcell::IonicState &prop,
    const unitcell::IonicState &left,
    const bool &sample_vel)
{
    const double amax = shift_a ? std::max({a_left.norm(), a_right.norm(), a_prop.norm()}) : 0.0;
    double vmax = 0.0;
    for (const ModuleBase::Vector3<double> &v : vel)
    {
        vmax = std::max(vmax, v.norm());
    }
    if (sample_vel)
    {
        for (const unitcell::IonicAtom &atom : prop.atoms)
        {
            vmax = std::max(vmax, atom.velocity.norm());
        }
        for (const unitcell::IonicAtom &atom : left.atoms)
        {
            vmax = std::max(vmax, atom.velocity.norm());
        }
    }
    // The triangle bound covers sampled G+k+A-v_I without constructing a momentum grid for each atom.
    return qmax + amax + vmax;
}

std::vector<ModuleBase::Vector3<double>> td_ion_vel(const UnitCell &cell, bool motion)
{
    // In RT-TDDFT, explicit zero velocities can yield a nonzero dE/dv, while an empty array disables the velocity
    // phase.
    std::vector<ModuleBase::Vector3<double>> vel;
    if (motion)
    {
        vel.reserve(cell.nat);
        for (int it = 0; it < cell.ntype; ++it)
        {
            for (int ia = 0; ia < cell.atoms[it].na; ++ia)
            {
                vel.push_back(cell.atoms[it].vel[ia]);
            }
        }
    }
    return vel;
}

} // namespace pw
