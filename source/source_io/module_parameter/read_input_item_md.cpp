#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"

namespace ModuleIO
{
void ReadInput::item_md()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    // 9. Molecular dynamics
    item_md_core();
    item_md_cell();
    {
        Input_Item item("pot_file");
        item.annotation = "the filename of potential files for CMD such as DP";
        item.category = "Molecular dynamics";
        item.type = "String";
        item.description = "The filename of DP/NEP potential files, see md.md in detail.";
        item.default_value = "graph.pb";
        item.unit = "";
        read_sync_string(input.mdp.pot_file);
        this->add_item(item);
    }
    {
        Input_Item item("snap_param_file");
        item.annotation = "the SNAP parameter file";
        item.category = "Molecular dynamics";
        item.type = "String";
        item.description = "The SNAP parameter file used with pot_file as the SNAP coefficient file.";
        item.default_value = "snap.param";
        item.unit = "";
        item.set_availability("esolver_type==snap");
        read_sync_string(input.mdp.snap_param_file);
        this->add_item(item);
    }
    {
        Input_Item item("dp_rescaling");
        item.annotation = "rescaling factor for dp potential";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "Rescaling factor to use a temperature-dependent DP. Energy, stress and force calculated by DP will be multiplied by this factor.";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("esolver_type==dp");
        read_sync_double(input.mdp.dp_rescaling);
        this->add_item(item);
    }
    {
        Input_Item item("dp_fparam");
        item.annotation = "the frame parameter for dp potential";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "The frame parameter for dp potential. The array size is dim_fparam, then all frames are assumed to be provided with the same fparam.";
        item.default_value = "{}";
        item.unit = "";
        item.set_availability("esolver_type==dp");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            para.input.mdp.dp_fparam.resize(count);
            std::transform(begin(item.str_values),
                           end(item.str_values),
                           begin(para.input.mdp.dp_fparam),
                           [](std::string str) { return std::stod(str); });
        };
        sync_doublevec(input.mdp.dp_fparam, para.input.mdp.dp_fparam.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("dp_aparam");
        item.annotation = "the atomic parameter for dp potential";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "The atomic parameter for dp potential. The array size can be (1) natoms x dim_aparam, then all frames are assumed to be provided with the same aparam; (2) dim_aparam, then all frames and atoms are assumed to be provided with the same aparam.";
        item.default_value = "{}";
        item.unit = "";
        item.set_availability("esolver_type==dp");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            para.input.mdp.dp_aparam.resize(count);
            std::transform(begin(item.str_values),
                           end(item.str_values),
                           begin(para.input.mdp.dp_aparam),
                           [](std::string str) { return std::stod(str); });
        };
        sync_doublevec(input.mdp.dp_aparam, para.input.mdp.dp_aparam.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("msst_direction");
        item.annotation = "the direction of shock wave";
        item.category = "Molecular dynamics";
        item.type = "Integer";
        item.description = R"(The direction of the shock wave in the MSST method.
* 0: x direction
* 1: y direction
* 2: z direction)";
        item.default_value = "2";
        item.unit = "";
        read_sync_int(input.mdp.msst_direction);
        this->add_item(item);
    }
    {
        Input_Item item("msst_vel");
        item.annotation = "the velocity of shock wave";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "The velocity of the shock wave in the MSST method.";
        item.default_value = "0.0";
        item.unit = "Angstrom/fs";
        read_sync_double(input.mdp.msst_vel);
        this->add_item(item);
    }
    {
        Input_Item item("msst_vis");
        item.annotation = "artificial viscosity";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "Artificial viscosity in the MSST method.";
        item.default_value = "0.0";
        item.unit = "g/(mol*Angstrom*fs)";
        read_sync_double(input.mdp.msst_vis);
        this->add_item(item);
    }
    {
        Input_Item item("msst_tscale");
        item.annotation = "reduction in initial temperature";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "The reduction percentage of the initial temperature used to compress volume in the MSST method.";
        item.default_value = "0.01";
        item.unit = "";
        read_sync_double(input.mdp.msst_tscale);
        this->add_item(item);
    }
    {
        Input_Item item("msst_qmass");
        item.domain.set_rule("value>0");
        item.annotation = "mass of thermostat";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "Inertia of the extended system variable. You should set a number larger than 0.";
        item.default_value = "No default";
        item.unit = "";
        read_sync_double(input.mdp.msst_qmass);
        this->add_item(item);
    }
    {
        Input_Item item("md_damp");
        item.annotation = "damping parameter (time units) used to add force in "
                          "Langevin method";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "The damping parameter used to add fictitious force in the Langevin method.";
        item.default_value = "1.0";
        item.unit = "fs";
        read_sync_double(input.mdp.md_damp);
        this->add_item(item);
    }
    {
        Input_Item item("md_csvr_tau");
        item.annotation = "CSVR thermostat characteristic time scale";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "The characteristic time scale for the CSVR (Canonical Sampling through Velocity "
                          "Rescaling) thermostat. Larger values give weaker coupling, smaller values give "
                          "stronger coupling. Recommended value: 100 * md_dt.";
        item.default_value = "100.0";
        item.unit = "fs";
        item.set_availability("md_thermostat==csvr");
        read_sync_double(input.mdp.md_csvr_tau);
        this->add_item(item);
    }
    {
        Input_Item item("md_tolerance");
        item.annotation = "tolerance for velocity rescaling (K)";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "The temperature tolerance for velocity rescaling. Velocities are rescaled if the current and target temperature differ more than md_tolerance.";
        item.default_value = "100.0";
        item.unit = "K";
        read_sync_double(input.mdp.md_tolerance);
        this->add_item(item);
    }
    {
        Input_Item item("md_nraise");
        item.annotation = "parameters used when md_type=nvt";
        item.category = "Molecular dynamics";
        item.type = "Integer";
        item.description = R"(* Anderson: The "collision frequency" parameter is given as 1/md_nraise.
* Berendsen: The "rise time" parameter is given in units of the time step: tau = md_nraise*md_dt, so md_dt/tau = 1/md_nraise.
* Rescale_v: Every md_nraise steps the current temperature is rescaled to the target temperature.)";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.mdp.md_nraise);
        this->add_item(item);
    }
    {
        Input_Item item("cal_syns");
        item.annotation = "calculate asynchronous overlap matrix to output for Hefei-NAMD";
        item.category = "Molecular dynamics";
        item.type = R"(Boolean \[Integer\](optional))";
        item.description = R"(Whether to calculate and output asynchronous overlap matrix for Hefei-NAMD interface. When enabled, calculates <phi(t-1)|phi(t)> by computing overlap between basis functions at atomic positions from previous time step and current time step. The overlap is calculated by shifting atom positions backward by velocity x md_dt. Output file: OUT.*/syns_nao.csr in CSR format.

* 0 or false: disable
* 1 or true: enable with default precision (8 digits)
* 1 5: enable with custom precision (5 digits)

[NOTE] Only works with LCAO basis and molecular dynamics calculations. Requires atomic velocities. Output starts from the second MD step (istep > 0).)";
        item.default_value = "False";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "cal_syns needs at least 1 value");
            para.input.cal_syns[0] = assume_as_boolean(item.str_values[0]);
            para.input.cal_syns[1] = 8;
            if (count >= 2) try { para.input.cal_syns[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) {/* do nothing */}
        };

        sync_intvec(input.cal_syns, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("dmax");
        item.annotation = "maximum displacement of all atoms in one step (bohr)";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "The maximum displacement of all atoms in one step. This parameter is useful when cal_syns = True.";
        item.default_value = "0.01";
        item.unit = "bohr";
        read_sync_double(input.dmax);
        this->add_item(item);
    }
    {
        Input_Item item("plumed");
        item.annotation = "use PLUMED for collective variables and enhanced sampling";
        item.category = "Molecular dynamics";
        item.type = "Boolean";
        item.description = "Whether to use PLUMED (https://www.plumed.org) to compute collective "
                           "variables, biasing potentials and free-energy methods during an MD run. "
                           "ABACUS must be compiled with -DENABLE_PLUMED=ON and linked against a "
                           "PLUMED installation (discovered through pkg-config or PLUMED_ROOT) to "
                           "enable this feature. The PLUMED interface currently supports a single "
                           "MPI rank only.";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.mdp.plumed);
        this->add_item(item);
    }
    {
        Input_Item item("plumed_file");
        item.annotation = "input file of PLUMED";
        item.category = "Molecular dynamics";
        item.type = "String";
        item.description = "The input file of PLUMED, read when `plumed` is enabled. Relative paths "
                           "are resolved against the working directory of the run.";
        item.default_value = "plumed.dat";
        item.unit = "";
        item.set_availability("plumed==true");
        read_sync_string(input.mdp.plumed_file);
        this->add_item(item);
    }
}
} // namespace ModuleIO
