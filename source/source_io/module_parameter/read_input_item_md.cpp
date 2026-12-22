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
    {
        Input_Item item("ref_cell_factor");
        item.annotation = "construct a reference cell bigger than the initial cell";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "Construct a reference cell bigger than the initial cell. The reference cell has to be large enough so that the lattice vectors of the fluctuating cell do not exceed the reference lattice vectors during MD. Typically, 1.02 ~ 1.10 is sufficient. However, the cell fluctuations depend on the specific system and thermodynamic conditions. So users must test for a proper choice. This parameters should be used in conjunction with erf_ecut, erf_height, and erf_sigma.";
        item.default_value = "1.0";
        item.unit = "";
        read_sync_double(input.ref_cell_factor);
        // Disable the reference cell feature for now, because the PW_Basis
        // internal lat0/tpiba/G/GGT/omega members become stale when
        // ref_cell_factor > 1, leading to wrong charge/energy integration
        // (sum_rho, get_local_pp_energy, cal_delta_escf, makov_payne)
        // in NPT and other variable-cell calculations. The reference cell
        // mechanism leaks into external code (wfc IO, DFPT, OFDFT) in
        // ways that are mathematically incorrect.
        // TODO(liuyu): re-enable after PW_Basis is refactored to separate
        // the reference-cell grid (FFT dims nx/ny/nz) from the physical-cell
        // lattice quantities (lat0/tpiba/G/GGT/omega). Until then, refuse
        // any non-1.0 value so users get a clear error instead of silently
        // wrong results.
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.ref_cell_factor != 1.0)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput",
                    "ref_cell_factor != 1.0 is currently disabled because the "
                    "reference-cell mechanism produces wrong charge/energy "
                    "integration in variable-cell calculations. Set "
                    "ref_cell_factor = 1.0 (the default) or remove the line. "
                    "See input_parameter.h ref_cell_factor comment.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("md_pcouple");
        item.domain.set_choices({"none", "xyz", "xy", "xz", "yz"});
        item.annotation = "whether couple different components: xyz, xy, yz, xz, none";
        item.category = "Molecular dynamics";
        item.type = "String";
        item.description = R"(The coupled lattice vectors will scale proportionally in NPT ensemble based on the Nose-Hoover style non-Hamiltonian equations of motion.
* none: Three lattice vectors scale independently.
* xyz: Lattice vectors x, y, and z scale proportionally.
* xy: Lattice vectors x and y scale proportionally.
* xz: Lattice vectors x and z scale proportionally.
* yz: Lattice vectors y and z scale proportionally.)";
        item.default_rule = InputDefault(InputStage::Algorithm, InputValue(std::string("none")));
        item.unit = "";
        read_sync_string(input.mdp.md_pcouple);
        this->add_item(item);
    }
    {
        Input_Item item("md_pfirst");
        item.annotation = "initial target pressure";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "The target pressure used in NPT ensemble simulations, the default value of md_plast is md_pfirst. If md_plast is set to be different from md_pfirst, ABACUS will automatically change the target pressure from md_pfirst to md_plast.";
        item.default_rule = InputDefault(InputStage::Numerical, InputValue(-1.0));
        item.unit = "kbar";
        read_sync_double(input.mdp.md_pfirst);
        this->add_item(item);
    }
    {
        Input_Item item("md_plast");
        item.annotation = "final target pressure";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "The target pressure used in NPT ensemble simulations, the default value of md_plast is md_pfirst. If md_plast is set to be different from md_pfirst, ABACUS will automatically change the target pressure from md_pfirst to md_plast.";
        item.default_rule = InputDefault::from_parameter(InputStage::Numerical, "md_pfirst");
        item.unit = "kbar";

        read_sync_double(input.mdp.md_plast);
        this->add_item(item);
    }
    {
        Input_Item item("md_pfreq");
        item.annotation = "oscillation frequency, used to determine qmass of "
                          "thermostats coupled with barostat";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = R"(The frequency of pressure oscillations during the NPT ensemble simulation. If it is too large, the pressure will fluctuate violently; if it is too small, the pressure will take a very long time to equilibrate with the atomic system.

Above the default frequency, a cell deformation component exceeding 1% in one MD step triggers a warning.

Note: It is a system-dependent empirical parameter. An improper choice might lead to the failure of jobs.)";
        item.default_value = "1/400/md_dt";
        item.unit = "";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.mdp.md_pfreq == 0 && para.input.calculation == "md")
            {
                para.input.mdp.md_pfreq = para.input.mdp.default_pfreq();
            }
        };
        read_sync_double(input.mdp.md_pfreq);
        this->add_item(item);
    }
    {
        Input_Item item("md_pchain");
        item.annotation = "num of thermostats coupled with barostat";
        item.category = "Molecular dynamics";
        item.type = "Integer";
        item.description = "The number of thermostats coupled with the barostat in the NPT ensemble based on the Nose-Hoover style non-Hamiltonian equations of motion.";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.mdp.md_pchain);
        this->add_item(item);
    }
    {
        Input_Item item("lj_rule");
        item.annotation = "combination rules used to construct the parameter matrix for LJ potential";
        item.category = "Molecular dynamics";
        item.type = "Integer";
        item.description = "The Lennard-Jones potential between two atoms equals: $\\sigma_k\\sigma(i,j)$";
        item.default_value = "2";
        item.unit = "";
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.esolver_type == "lj" && para.input.mdp.lj_rule != 1 && para.input.mdp.lj_rule != 2)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "lj_rule must be 1 or 2");
            }
        };
        read_sync_int(input.mdp.lj_rule);
        this->add_item(item);
    }
    {
        Input_Item item("lj_eshift");
        item.annotation = "whether to use energy shift for LJ potential";
        item.category = "Molecular dynamics";
        item.type = "Boolean";
        item.description = "It True, the LJ potential is shifted by a constant such that it is zero at the cut-off distance.";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.mdp.lj_eshift);
        this->add_item(item);
    }
    {
        Input_Item item("lj_rcut");
        item.annotation = "cutoff radius of LJ potential";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "Cut-off radius for Leonard Jones potential, beyond which the interaction will be neglected. It can be a single value, which means that all pairs of atoms types share the same cut-off radius. Otherwise, it should be a multiple-component vector, containing values, see details in lj_rule.";
        item.default_value = "No default";
        item.unit = "Angstrom";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            para.input.mdp.lj_rcut.resize(count);
            std::transform(begin(item.str_values),
                           end(item.str_values),
                           begin(para.input.mdp.lj_rcut),
                           [](std::string str) { return std::stod(str); });
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (!item.is_read()) {
                return;
}
            size_t n_ljrcut = para.input.mdp.lj_rcut.size();
            if (n_ljrcut != 1 && n_ljrcut != para.input.ntype * (para.input.ntype + 1) / 2)
            {
                ModuleBase::WARNING_QUIT("ReadInput", " the number of lj_rcut should be 1 or ntype(ntype+1)/2 ");
            }
            for (double rcut: para.input.mdp.lj_rcut)
            {
                if (rcut <= 0)
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "lj_rcut must > 0");
                }
            }
        };
        sync_doublevec(input.mdp.lj_rcut, para.input.mdp.lj_rcut.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("lj_epsilon");
        item.annotation = "the value of epsilon for LJ potential";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "The vector representing the matrix for Leonard Jones potential. See details in lj_rule.";
        item.default_value = "No default";
        item.unit = "eV";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            para.input.mdp.lj_epsilon.resize(count);
            std::transform(begin(item.str_values),
                           end(item.str_values),
                           begin(para.input.mdp.lj_epsilon),
                           [](std::string str) { return std::stod(str); });
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (!item.is_read()) {
                return;
}
            size_t n_ljepsilon = para.input.mdp.lj_epsilon.size();
            if (n_ljepsilon != para.input.ntype && n_ljepsilon != para.input.ntype * (para.input.ntype + 1) / 2)
            {
                ModuleBase::WARNING_QUIT("ReadInput", " the number of lj_epsilon should be ntype or ntype(ntype+1)/2 ");
            }
        };
        sync_doublevec(input.mdp.lj_epsilon, para.input.mdp.lj_epsilon.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("lj_sigma");
        item.annotation = "the value of sigma for LJ potential";
        item.category = "Molecular dynamics";
        item.type = "Real";
        item.description = "The vector representing the matrix for Leonard Jones potential. See details in lj_rule.";
        item.default_value = "No default";
        item.unit = "Angstrom";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            para.input.mdp.lj_sigma.resize(count);
            std::transform(begin(item.str_values),
                           end(item.str_values),
                           begin(para.input.mdp.lj_sigma),
                           [](std::string str) { return std::stod(str); });
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (!item.is_read()) {
                return;
}
            size_t n_ljsigma = para.input.mdp.lj_sigma.size();
            if (n_ljsigma != para.input.ntype && n_ljsigma != para.input.ntype * (para.input.ntype + 1) / 2)
            {
                ModuleBase::WARNING_QUIT("ReadInput", " the number of lj_sigma should be ntype or ntype(ntype+1)/2 ");
            }
        };
        sync_doublevec(input.mdp.lj_sigma, para.input.mdp.lj_sigma.size(), 0.0);
        this->add_item(item);
    }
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
