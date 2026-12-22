#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"

namespace ModuleIO
{
void ReadInput::item_md_core()
{
    {
        Input_Item item("md_type");
        item.domain.set_choices({"fire", "nve", "nvt", "npt", "langevin", "msst"});
        item.add_requirement("md_type in [msst, npt] and calculation==md", "cal_stress==true");
        item.annotation = "choose ensemble";
        item.category = "Molecular dynamics";
        item.type = "String";
        item.description = R"(Control the algorithm to integrate the equation of motion for molecular dynamics (MD), see md.md in detail.

* fire: a MD-based relaxation algorithm, named fast inertial relaxation engine.
* nve: NVE ensemble with velocity Verlet algorithm.
* nvt: NVT ensemble, see md_thermostat in detail.
* npt: Nose-Hoover style NPT ensemble, see md_pmode in detail.
* langevin: NVT ensemble with Langevin thermostat, see md_damp in detail.
* msst: MSST method, see msst_direction, msst_vel, msst_qmass, msst_vis, msst_tscale in detail.)";
        item.default_rule = InputDefault(InputStage::Algorithm, InputValue(std::string("nvt")));
        item.unit = "";
        read_sync_string(input.mdp.md_type);
        this->add_item(item);
    }
    {
        Input_Item item("md_nstep");
        item.annotation = "md steps";
        item.category = "Molecular dynamics";
        item.type = "Integer";
        item.description = "The total number of molecular dynamics steps.";
        item.default_value = "10";
        item.unit = "";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.mdp.md_nstep == 0 && para.input.esolver_type != "tddft")
            {
                GlobalV::ofs_running << "md_nstep should be set. Autoset md_nstep to 50!" << std::endl;
                para.input.mdp.md_nstep = 50;
            }
        };
        read_sync_int(input.mdp.md_nstep);
        this->add_item(item);
    }
    {
        Input_Item item("md_dt");
        item.annotation = "time step";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "The time step used in molecular dynamics calculations.";
        item.default_value = "1.0";
        item.unit = "fs";
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.mdp.md_dt < 0) {
                ModuleBase::WARNING_QUIT("ReadInput", "time interval of MD calculation should be positive");
}
        };
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.esolver_type == "tddft" && para.input.td_dt != -1.0)
            {
                GlobalV::ofs_running << "td_dt exist, set md_dt with td_dt" << std::endl;
                para.input.mdp.md_dt = para.input.td_dt * para.input.estep_per_md;
            }
        };
        read_sync_double(input.mdp.md_dt);
        this->add_item(item);
    }
    {
        Input_Item item("md_thermostat");
        item.domain.set_choices({"nhc", "anderson", "berendsen", "rescaling", "rescale_v", "csvr"});
        item.annotation = "choose thermostat";
        item.category = "Molecular dynamics";
        item.type = "String";
        item.description = R"(Specify the temperature control method used in NVT ensemble.

* nhc: Nose-Hoover chain, see md_tfreq and md_tchain in detail.
* anderson: Anderson thermostat, see md_nraise in detail.
* berendsen: Berendsen thermostat, see md_nraise in detail.
* rescaling: velocity Rescaling method 1, see md_tolerance in detail.
* rescale_v: velocity Rescaling method 2, see md_nraise in detail.
* csvr: Canonical Sampling through Velocity Rescaling, see md_csvr_tau in detail.)";
        item.default_value = "nhc";
        item.unit = "";
        read_sync_string(input.mdp.md_thermostat);
        this->add_item(item);
    }
    {
        Input_Item item("md_tfirst");
        item.add_requirement("md_tfirst<0 and calculation==md", "init_vel==true");
        item.annotation = "temperature first";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = R"(The temperature used in molecular dynamics calculations.

If md_tfirst is unset or less than zero, init_vel is autoset to be true. If init_vel is true, the initial temperature will be determined by the velocities read from STRU. In this case, if velocities are unspecified in STRU, the initial temperature is set to zero.

If md_tfirst is set to a positive value and init_vel is true simultaneously, please make sure they are consistent, otherwise abacus will exit immediately.

Note that md_tlast is only used in NVT/NPT simulations. If md_tlast is unset or less than zero, md_tlast is set to md_tfirst. If md_tlast is set to be different from md_tfirst, ABACUS will automatically change the temperature from md_tfirst to md_tlast.)";
        item.default_value = "No default";
        item.unit = "K";
        read_sync_double(input.mdp.md_tfirst);
        this->add_item(item);
    }
    {
        Input_Item item("md_tlast");
        item.annotation = "temperature last";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = R"(The temperature used in molecular dynamics calculations.

If md_tfirst is unset or less than zero, init_vel is autoset to be true. If init_vel is true, the initial temperature will be determined by the velocities read from STRU. In this case, if velocities are unspecified in STRU, the initial temperature is set to zero.

If md_tfirst is set to a positive value and init_vel is true simultaneously, please make sure they are consistent, otherwise abacus will exit immediately.

Note that md_tlast is only used in NVT/NPT simulations. If md_tlast is unset or less than zero, md_tlast is set to md_tfirst. If md_tlast is set to be different from md_tfirst, ABACUS will automatically change the temperature from md_tfirst to md_tlast.)";
        item.default_value = "No default";
        item.unit = "K";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.mdp.md_tlast < 0)
            {
                para.input.mdp.md_tlast = para.mdp.md_tfirst;
            }
        };
        read_sync_double(input.mdp.md_tlast);
        this->add_item(item);
    }
    {
        Input_Item item("md_prec_level");
        item.annotation = "precision level for vc-md";
        item.category = "Molecular dynamics";
        item.type = "Integer";
        item.description = R"(Determine the precision level of variable-cell molecular dynamics calculations.
* 0: FFT grids do not change, only G vectors and K vectors are changed due to the change of lattice vector. This level is suitable for cases where the variation of the volume and shape is not large, and the efficiency is relatively higher.
* 2: FFT grids change per step. This level is suitable for cases where the variation of the volume and shape is large, such as the MSST method. However, accuracy comes at the cost of efficiency.)";
        item.default_value = "0";
        item.unit = "";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.calculation != "md")
            {
                para.input.mdp.md_prec_level = 0;
            }
            // md_prec_level only used in vc-md  liuyu 2023-03-27
            else if (para.input.mdp.md_type != "msst" && para.input.mdp.md_type != "npt")
            {
                para.input.mdp.md_prec_level = 0;
            }
        };
        read_sync_int(input.mdp.md_prec_level);
        this->add_item(item);
    }
    {
        Input_Item item("md_restart");
        item.add_requirement("md_restart==true and calculation==md", "init_vel==true");
        item.annotation = "whether restart";
        item.category = "Molecular dynamics";
        item.type = "Boolean";
        item.description = R"(Control whether to restart molecular dynamics calculations and time-dependent density functional theory calculations.
* True: ABACUS reads the step in Restart_md.txt and the matching structure from STRU_restart in read_file_dir. If STRU_restart is absent, legacy numbered or cumulative MD STRU frames with velocities are accepted when the recorded step matches. For tddft, ABACUS will also read in the LCAO wavefunction file of the last step (OUT.{suffix}/PSI/wf{k-point index}{spin?}g{step}_nao.txt). You need to set out_wfc_lcao=1 and out_app_flag=2 to obtain this per-step wavefunction snapshot (modes 0 and 1 write fixed-name files without a step suffix, which cannot be mapped to a specific restart step and are therefore not accepted for istep>0).
A structure frame with velocities is required for {istep}. New runs write it to STRU_restart whenever Restart_md.txt is updated, regardless of out_stru and out_freq_ion. Older outputs using cumulative or numbered STRU frames are still accepted when the matching frame exists.
* False: ABACUS will start molecular dynamics calculations normally from the first step.)";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.mdp.md_restart);
        this->add_item(item);
    }
    {
        Input_Item item("md_restartfreq");
        item.annotation = "The period to output MD restart information";
        item.category = "Molecular dynamics";
        item.type = "Integer";
        item.description = "The period (in ionic steps) of writing the MD restart file "
                           "(Restart_md.txt). This cadence is independent of out_freq_ion: "
                           "Restart_md.txt and STRU_restart are overwritten every md_restartfreq steps "
                           "regardless of out_stru and out_freq_ion. STRU_restart contains the atomic "
                           "velocities needed to resume MD. Set to 0 to disable checkpoint output.";
        item.default_value = "5";
        item.unit = "";
        read_sync_int(input.mdp.md_restartfreq);
        this->add_item(item);
    }
    {
        Input_Item item("out_thermo_freq");
        item.annotation = "The period to output MD thermodynamic information";
        item.category = "Molecular dynamics";
        item.type = "Integer";
        item.description = "The output frequency of MD step, energy, temperature, and pressure information in OUT.${suffix}/running_md.log and on screen. When cal_stress is enabled, the virial and total stress tensors are written to the running log at this frequency. This parameter only affects MD. Set to 0 to disable these summaries; force and stress calculations continue every step.";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.mdp.out_thermo_freq);
        this->add_item(item);
    }
    {
        Input_Item item("md_neighbor_skin");
        item.annotation = "extra MDCell neighbor-list radius";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "The extra neighbor-list radius in Angstrom for MDCell molecular dynamics. This parameter "
                           "is only used for classical potentials or machine-learned interatomic potentials. A "
                           "positive value reuses the cutoff-plus-skin candidate list until an atom has moved by "
                           "half this distance; 0 rebuilds the list every force evaluation.";
        item.default_value = "0.0";
        item.unit = "Angstrom";
        read_sync_double(input.mdp.md_neighbor_skin);
        this->add_item(item);
    }
    {
        Input_Item item("md_seed");
        item.annotation = "random seed for MD";
        item.category = "Molecular dynamics";
        item.type = "Integer";
        item.description = R"(The random seed to initialize random numbers used in molecular dynamics calculations.
* < 0: Each MPI rank uses the default seed 1 plus its rank.
* >= 0: Each MPI rank uses md_seed plus its rank.)";
        item.default_value = "-1";
        item.unit = "";
        read_sync_int(input.mdp.md_seed);
        this->add_item(item);
    }
    {
        Input_Item item("md_tfreq");
        item.annotation = "oscillation frequency, used to determine qmass of NHC";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = R"(Control the frequency of temperature oscillations during the simulation. If it is too large, the temperature will fluctuate violently; if it is too small, the temperature will take a very long time to equilibrate with the atomic system.

Note: It is a system-dependent empirical parameter, ranging from 1/(40*md_dt) to 1/(100*md_dt). An improper choice might lead to the failure of jobs.)";
        item.default_value = "1/40/md_dt";
        item.unit = "";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.mdp.md_tfreq == 0 && para.input.calculation == "md")
            {
                para.input.mdp.md_tfreq = 1.0 / 40 / para.input.mdp.md_dt;
            }
        };
        read_sync_double(input.mdp.md_tfreq);
        this->add_item(item);
    }
    {
        Input_Item item("md_tchain");
        item.annotation = "number of Nose-Hoover chains";
        item.category = "Molecular dynamics";
        item.type = "Integer";
        item.description = "Number of thermostats coupled with the particles in the NVT/NPT ensemble based on the Nose-Hoover style non-Hamiltonian equations of motion.";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.mdp.md_tchain);
        this->add_item(item);
    }
    {
        Input_Item item("md_pmode");
        item.add_choice_requirement({"iso"}, "md_pcouple==xyz");
        item.annotation = "NPT ensemble mode: iso, aniso, tri";
        item.category = "Molecular dynamics";
        item.type = "String";
        item.description = R"(Determine the precision level of variable-cell molecular dynamics calculations.
* 0: FFT grids do not change, only G vectors and K vectors are changed due to the change of lattice vector. This level is suitable for cases where the variation of the volume and shape is not large, and the efficiency is relatively higher.
* 2: FFT grids change per step. This level is suitable for cases where the variation of the volume and shape is large, such as the MSST method. However, accuracy comes at the cost of efficiency.)";
        item.default_rule = InputDefault(InputStage::Algorithm, InputValue(std::string("iso")));
        item.unit = "";
        read_sync_string(input.mdp.md_pmode);
        this->add_item(item);
    }
}
} // namespace ModuleIO
