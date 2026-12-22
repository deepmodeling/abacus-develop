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

    // EXX PW by rhx0820, 2025-03-10
    {
        Input_Item item("exxace");
        item.annotation = "whether to perform ace calculation in exxpw";
        item.category = "Exact Exchange (PW)";
        item.type = "Boolean";
        item.description = R"(Whether to use adaptively compressed exchange (ACE, https://doi.org/10.1021/acs.jctc.6b00092) to accelerate the plane-wave Fock exchange operator.
* True: Use the ACE method to calculate the Fock exchange operator.
* False: Use the traditional method to calculate the Fock exchange operator.

ACE requires a negative semidefinite exchange operator. Negative occupations can violate this condition, so `smearing_method=mp` and `smearing_method=mp2` are incompatible with ACE.)";
        item.default_value = "True";
        item.unit = "";
        item.set_availability("basis_type==pw");
        read_sync_bool(input.exxace);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const Input_para& input = para.inp;
            if (input.basis_type != "pw" || !input.exxace)
            {
                return;
            }
            std::string functional = input.dft_functional;
            std::transform(functional.begin(), functional.end(), functional.begin(), [](unsigned char c) { return std::tolower(c); });
            if (xc_uses_exact_exchange(functional) && (input.smearing_method == "mp" || input.smearing_method == "mp2"))
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput",
                    "PW ACE requires nonnegative occupations, smearing_method mp and mp2 are incompatible.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("exx_gamma_extra");
        item.annotation = "whether to perform gamma extrapolation in exxpw";
        item.category = "Exact Exchange (PW)";
        item.type = "Boolean";
        item.description = "Whether to use the gamma point extrapolation method to calculate the Fock exchange operator. See https://doi.org/10.1103/PhysRevB.79.205114 for details. Defaults to false for PW exx_singularity_correction=limits (finite screened kernel), and true otherwise. Explicit true is incompatible with the PW limits scheme.";
        item.default_value = "False for PW limits; True otherwise";
        item.unit = "";
        read_sync_bool(input.exx_gamma_extra);
        this->add_item(item);
    }
    {
        Input_Item item("ecutexx");
        item.domain.set_rule("value>=0");
        item.annotation = "energy cutoff for exx calculation, Ry";
        item.category = "Exact Exchange (PW)";
        item.type = "Real";
        item.description = R"(Energy cutoff for the Fourier components of orbital products used in PW exact exchange. It controls the components retained in the exchange operator, energy, and stress.

The exchange FFT grid is chosen large enough to compute the retained components correctly, accounting for orbital multiplication and projection onto the wavefunction basis. A smaller FFT grid is used when it meets these requirements and the execution mode supports it.

Lowering `ecutexx` below `ecutrho` discards more Fourier components and can reduce the cost of exchange calculations. Check convergence with respect to this cutoff. A value of `0` uses `ecutrho`; values above `ecutrho` are reduced to `ecutrho`.)";
        item.default_value = "same as ecutrho";
        item.unit = "Ry";
        read_sync_double(input.ecutexx);
        this->add_item(item);
    }

    {
        Input_Item item("exx_batch_size");
        item.domain.set_rule("value>=0");
        item.annotation = "band chunk width of the EXX batched path, 0 = all bands";
        item.category = "Exact Exchange (PW)";
        item.type = "Integer";
        item.description = "Number of bands processed per round of the EXX batched FFT path. 0 (the default) processes all bands in one round, which is fastest but needs nbands * nxyz work buffers; a positive value processes the bands in chunks of that width, trading some performance for a proportionally smaller memory footprint. The result is independent of the chunking.";
        item.default_value = "0";
        read_sync_int(input.exx_batch_size);
        this->add_item(item);
    }

    {
        Input_Item item("exx_thr_type");
        item.annotation = "threshold type for exx outer loop, energy or density";
        item.category = "Exact Exchange (PW)";
        item.type = "String";
        item.description = R"(The type of threshold used to judge whether the outer loop has converged in the separate loop EXX calculation.
* energy: use the change of exact exchange energy to judge convergence.
* density: if the change of charge density difference between two successive outer loop iterations is seen as converged according to scf_thr, then the outer loop is seen as converged.)";
        item.default_value = "density";
        item.unit = "";
        read_sync_string(input.exx_thr_type);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            std::string thr_type = para.input.exx_thr_type;
            std::transform(thr_type.begin(), thr_type.end(), thr_type.begin(), ::tolower);
            if (thr_type != "energy" && thr_type != "density")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "exx_thr_type should be energy or density");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("exx_ene_thr");
        item.domain.set_rule("value>0");
        item.annotation = "threshold for exx outer loop when exx_thr_type = energy";
        item.category = "Exact Exchange (PW)";
        item.type = "Real";
        item.description = "The threshold for the change of exact exchange energy to judge convergence of the outer loop in the separate loop EXX calculation.";
        item.default_value = "1e-5";
        item.unit = "Ry";
        item.set_availability("exx_thr_type==energy");
        read_sync_double(input.exx_ene_thr);
        this->add_item(item);
    }
}
} // namespace ModuleIO
