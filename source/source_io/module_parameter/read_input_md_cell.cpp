#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"

namespace ModuleIO
{
void ReadInput::item_md_cell()
{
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
}
} // namespace ModuleIO
