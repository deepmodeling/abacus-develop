#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"

namespace ModuleIO
{

void ReadInput::item_pexsi()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("pexsi_npole");
        item.annotation = "Number of poles in expansion";
        item.category = "PEXSI";
        item.type = "Integer";
        item.description = "The number of poles used in the pole expansion method, should be a even number.";
        item.default_value = "40";
        item.unit = "";
        read_sync_int(input.pexsi_npole);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_inertia");
        item.annotation = "Whether inertia counting is used at the very "
                          "beginning of PEXSI process";
        item.category = "PEXSI";
        item.type = "Boolean";
        item.description = "Whether inertia counting is used at the very beginning.";
        item.default_value = "True";
        item.unit = "";
        read_sync_bool(input.pexsi_inertia);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_nmax");
        item.annotation = "Maximum number of PEXSI iterations after each "
                          "inertia counting procedure";
        item.category = "PEXSI";
        item.type = "Integer";
        item.description = "Maximum number of PEXSI iterations after each inertia counting procedure.";
        item.default_value = "80";
        item.unit = "";
        read_sync_int(input.pexsi_nmax);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_comm");
        item.annotation = "Whether to construct PSelInv communication pattern";
        item.category = "PEXSI";
        item.type = "Boolean";
        item.description = "Whether to construct PSelInv communication pattern.";
        item.default_value = "True";
        item.unit = "";
        read_sync_bool(input.pexsi_comm);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_storage");
        item.annotation = "Storage space used by the Selected Inversion "
                          "algorithm for symmetric matrices";
        item.category = "PEXSI";
        item.type = "Boolean";
        item.description = "Whether to use symmetric storage space used by the Selected Inversion algorithm for symmetric matrices.";
        item.default_value = "True";
        item.unit = "";
        read_sync_bool(input.pexsi_storage);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_ordering");
        item.annotation = "Ordering strategy for factorization and selected inversion";
        item.category = "PEXSI";
        item.type = "Integer";
        item.description = "Ordering strategy for factorization and selected inversion. 0: Parallel ordering using ParMETIS, 1: Sequential ordering using METIS, 2: Multiple minimum degree ordering";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.pexsi_ordering);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_row_ordering");
        item.annotation = "Row permutation strategy for factorization and "
                          "selected inversion, 0: NoRowPerm, 1: LargeDiag";
        item.category = "PEXSI";
        item.type = "Integer";
        item.description = "Row permutation strategy for factorization and selected inversion, 0: No row permutation, 1: Make the diagonal entry of the matrix larger than the off-diagonal entries.";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.pexsi_row_ordering);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_nproc");
        item.annotation = "Number of processors for parmetis";
        item.category = "PEXSI";
        item.type = "Integer";
        item.description = "Number of processors for PARMETIS. Only used if pexsi_ordering == 0.";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.pexsi_nproc);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_symm");
        item.annotation = "Matrix symmetry";
        item.category = "PEXSI";
        item.type = "Boolean";
        item.description = "Whether the matrix is symmetric.";
        item.default_value = "True";
        item.unit = "";
        read_sync_bool(input.pexsi_symm);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_trans");
        item.annotation = "Whether to transpose";
        item.category = "PEXSI";
        item.type = "Boolean";
        item.description = "Whether to factorize the transpose of the matrix.";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.pexsi_trans);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_method");
        item.annotation = "pole expansion method, 1: Cauchy Contour Integral, "
                          "2: Moussa optimized method";
        item.category = "PEXSI";
        item.type = "Integer";
        item.description = "The pole expansion method to be used. 1 for Cauchy Contour Integral method, 2 for Moussa optimized method.";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.pexsi_method);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_nproc_pole");
        item.annotation = "Number of processes used by each pole";
        item.category = "PEXSI";
        item.type = "Integer";
        item.description = "The point parallelizaion of PEXSI. Recommend two points parallelization.";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.pexsi_nproc_pole);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_temp");
        item.annotation = "Temperature, in the same unit as H";
        item.category = "PEXSI";
        item.type = "Real";
        item.description = "Temperature in Fermi-Dirac distribution, in Ry, should have the same effect as the smearing sigma when smearing method is set to Fermi-Dirac.";
        item.default_value = "0.015";
        item.unit = "";
        read_sync_double(input.pexsi_temp);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_gap");
        item.annotation = "Spectral gap";
        item.category = "PEXSI";
        item.type = "Real";
        item.description = "Spectral gap, this can be set to be 0 in most cases.";
        item.default_value = "0";
        item.unit = "";
        read_sync_double(input.pexsi_gap);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_delta_e");
        item.annotation = "An upper bound for the spectral radius of S^{-1} H";
        item.category = "PEXSI";
        item.type = "Real";
        item.description = "Upper bound for the spectral radius of S^{-1}H.";
        item.default_value = "20";
        item.unit = "";
        read_sync_double(input.pexsi_delta_e);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_mu_lower");
        item.annotation = "Initial guess of lower bound for mu";
        item.category = "PEXSI";
        item.type = "Real";
        item.description = "Initial guess of lower bound for mu.";
        item.default_value = "-10";
        item.unit = "";
        read_sync_double(input.pexsi_mu_lower);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_mu_upper");
        item.annotation = "Initial guess of upper bound for mu";
        item.category = "PEXSI";
        item.type = "Real";
        item.description = "Initial guess of upper bound for mu.";
        item.default_value = "10";
        item.unit = "";
        read_sync_double(input.pexsi_mu_upper);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_mu");
        item.annotation = "Initial guess for mu (for the solver)";
        item.category = "PEXSI";
        item.type = "Real";
        item.description = "Initial guess for mu (for the solver).";
        item.default_value = "0";
        item.unit = "";
        read_sync_double(input.pexsi_mu);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_mu_thr");
        item.annotation = "Stopping criterion in terms of the chemical "
                          "potential for the inertia counting procedure";
        item.category = "PEXSI";
        item.type = "Real";
        item.description = "Stopping criterion in terms of the chemical potential for the inertia counting procedure.";
        item.default_value = "0.05";
        item.unit = "";
        read_sync_double(input.pexsi_mu_thr);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_mu_expand");
        item.annotation = "If the chemical potential is not in the initial "
                          "interval, the interval is expanded by "
                          "muInertiaExpansion";
        item.category = "PEXSI";
        item.type = "Real";
        item.description = "If the chemical potential is not in the initial interval, the interval is expanded by this value.";
        item.default_value = "0.3";
        item.unit = "";
        read_sync_double(input.pexsi_mu_expand);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_mu_guard");
        item.annotation = "Safe guard criterion in terms of the chemical potential to "
                          "reinvoke the inertia counting procedure";
        item.category = "PEXSI";
        item.type = "Real";
        item.description = "Safe guard criterion in terms of the chemical potential to reinvoke the inertia counting procedure.";
        item.default_value = "0.2";
        item.unit = "";
        read_sync_double(input.pexsi_mu_guard);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_elec_thr");
        item.annotation = "Stopping criterion of the PEXSI iteration in terms "
                          "of the number of electrons compared to "
                          "numElectronExact";
        item.category = "PEXSI";
        item.type = "Real";
        item.description = "Stopping criterion of the PEXSI iteration in terms of the number of electrons compared to numElectronExact.";
        item.default_value = "0.001";
        item.unit = "";
        read_sync_double(input.pexsi_elec_thr);
        this->add_item(item);
    }
    {
        Input_Item item("pexsi_zero_thr");
        item.annotation = "if the absolute value of matrix element is less "
                          "than ZERO_Limit, it will be considered as 0";
        item.category = "PEXSI";
        item.type = "Real";
        item.description = "if the absolute value of CCS matrix element is less than this value, it will be considered as zero.";
        item.default_value = "1e-10";
        item.unit = "";
        read_sync_double(input.pexsi_zero_thr);
        this->add_item(item);
    }

    // Only for Test
}
} // namespace ModuleIO
