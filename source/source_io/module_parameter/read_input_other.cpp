#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include "read_input.h"
#include "read_input_tool.h"

#include <algorithm>
#include <cctype>
#include <cstring>
#include <iostream>
#include <string>

namespace ModuleIO
{
void ReadInput::item_others()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    // non-collinear spin-constrained
    this->item_deltaspin();
    // Quasiatomic Orbital analysis
    this->item_qo();
    // PEXSI
    this->item_pexsi();
    // Only for Test
    {
        Input_Item item("out_alllog");
        item.annotation = "output information for each processor, when parallel";
        item.category = "Output information";
        item.type = "Boolean";
        item.description = "Whether to print information into individual logs from all ranks in an MPI run.\n* True: Information from each rank will be written into individual files named OUT.{calculation}_{suffix}/running_${calculation}.log.";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.out_alllog);
        this->add_item(item);
    }
    {
        Input_Item item("nurse");
        item.annotation = "for coders";
        item.category = "Variables useful for debugging";
        item.type = "Integer";
        item.description = "Debugging flag for developers";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.nurse);
        this->add_item(item);
    }
    {
        Input_Item item("t_in_h");
        item.annotation = "calculate the kinetic energy or not";
        item.category = "Variables useful for debugging";
        item.type = "Boolean";
        item.description = R"(Specify whether to include kinetic term in obtaining the Hamiltonian matrix.
* 0: No.
* 1: Yes.)";
        item.default_value = "1";
        item.unit = "";
        read_sync_bool(input.t_in_h);
        this->add_item(item);
    }
    {
        Input_Item item("vl_in_h");
        item.annotation = "calculate the local potential or not";
        item.category = "Variables useful for debugging";
        item.type = "Boolean";
        item.description = R"(Specify whether to include local pseudopotential term in obtaining the Hamiltonian matrix.
* 0: No.
* 1: Yes.)";
        item.default_value = "1";
        item.unit = "";
        read_sync_bool(input.vl_in_h);
        this->add_item(item);
    }
    {
        Input_Item item("vnl_in_h");
        item.annotation = "calculate the nonlocal potential or not";
        item.category = "Variables useful for debugging";
        item.type = "Boolean";
        item.description = R"(Specify whether to include non-local pseudopotential term in obtaining the Hamiltonian matrix.
* 0: No.
* 1: Yes.)";
        item.default_value = "1";
        item.unit = "";
        read_sync_bool(input.vnl_in_h);
        this->add_item(item);
    }
    {
        Input_Item item("vh_in_h");
        item.annotation = "calculate the hartree potential or not";
        item.category = "Variables useful for debugging";
        item.type = "Boolean";
        item.description = R"(Specify whether to include Hartree potential term in obtaining the Hamiltonian matrix.
* 0: No.
* 1: Yes.)";
        item.default_value = "1";
        item.unit = "";
        read_sync_bool(input.vh_in_h);
        this->add_item(item);
    }
    {
        Input_Item item("vion_in_h");
        item.annotation = "calculate the local ionic potential or not";
        item.category = "Variables useful for debugging";
        item.type = "Boolean";
        item.description = R"(Specify whether to include local ionic potential term in obtaining the Hamiltonian matrix.
* 0: No.
* 1: Yes.)";
        item.default_value = "1";
        item.unit = "";
        read_sync_bool(input.vion_in_h);
        this->add_item(item);
    }
    {
        Input_Item item("test_force");
        item.annotation = "test the force";
        item.category = "Variables useful for debugging";
        item.type = "Boolean";
        item.description = R"(Specify whether to output the detailed components in forces.
* 0: No.
* 1: Yes.)";
        item.default_value = "0";
        item.unit = "";
        read_sync_bool(input.test_force);
        this->add_item(item);
    }
    {
        Input_Item item("test_stress");
        item.annotation = "test the stress";
        item.category = "Variables useful for debugging";
        item.type = "Boolean";
        item.description = R"(Specify whether to output the detailed components in stress.
* 0: No.
* 1: Yes.)";
        item.default_value = "0";
        item.unit = "";
        read_sync_bool(input.test_stress);
        this->add_item(item);
    }
    {
        Input_Item item("test_skip_ewald");
        item.annotation = "whether to skip ewald";
        item.category = "Variables useful for debugging";
        item.type = "Boolean";
        item.description = R"(Specify whether to skip the calculation of the ewald energy.
* 0: No.
* 1: Yes.)";
        item.default_value = "0";
        item.unit = "";
        read_sync_bool(input.test_skip_ewald);
        this->add_item(item);
    }
    {
        Input_Item item("ri_hartree_benchmark");
        item.annotation = "whether to use the RI approximation for the Hartree term in LR-TDDFT for benchmark (with FHI-aims/ABACUS read-in style)";
        item.category = "Linear Response TDDFT";
        item.type = "String";
        item.description = "Whether to use the RI approximation for the Hartree term in LR-TDDFT for benchmark (with FHI-aims/ABACUS read-in style)";
        item.default_value = "none";
        item.unit = "";
        read_sync_string(input.ri_hartree_benchmark);
        this->add_item(item);
    }
    {
        Input_Item item("aims_nbasis");
        item.annotation = "the number of basis functions for each atom type used in FHI-aims (for benchmark)";
        item.category = "Linear Response TDDFT";
        item.type = "A number(ntype) of Integers";
        item.description = "Atomic basis set size for each atom type (with the same order as in STRU) in FHI-aims.";
        item.default_value = "{} (empty list, where ABACUS use its own basis set size)";
        item.unit = "";
        item.set_availability("ri_hartree_benchmark==aims");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            for (int i = 0; i < count; i++)
            {
                para.input.aims_nbasis.push_back(std::stod(item.str_values[i]));
            }
            };
        sync_intvec(input.aims_nbasis, para.input.aims_nbasis.size(), 0);
        this->add_item(item);
    }

    // RDMFT, added by jghan, 2024-10-16
    {
        Input_Item item("rdmft");
        item.annotation = "whether to perform rdmft calculation, default is false";
        item.category = "Reduced Density Matrix Functional Theory";
        item.type = "Boolean";
        item.description
            = "Whether to perform rdmft calculation (reduced density matrix funcional theory). The physical "
              "quantities that RDMFT temporarily expects to output are the kinetic energy, total energy, and 1-RDM "
              "of the system in the ground state, etc.";
        item.default_value = "false";
        item.unit = "";
        read_sync_bool(input.rdmft);
        this->add_item(item);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.rdmft && para.input.nspin == 4)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "rdmft is not available for nspin = 4");
            }
        };
    }
    {
        Input_Item item("rdmft_power_alpha");
        item.domain.set_rule("value>=0 and value<=1");
        item.annotation = "the alpha parameter of power-functional, g(occ_number) = occ_number^alpha"
                          " used in exx-type functionals such as muller and power";
        item.category = "Reduced Density Matrix Functional Theory";
        item.type = "Real";
        item.description = "The alpha parameter of power-functional(or other exx-type/hybrid functionals) which used in RDMFT, g(occ_number) = occ_number^alpha";
        item.default_value = "0.656";
        item.unit = "";
        read_sync_double(input.rdmft_power_alpha);
        this->add_item(item);
    }

}
} // namespace ModuleIO
