#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"

namespace ModuleIO
{

void ReadInput::item_wannier()
{
    {
        Input_Item item("towannier90");
        item.annotation = "use wannier90 code interface or not";
        item.category = "Berry phase and wannier90 interface";
        item.type = "Boolean";
        item.description = R"(Controls the generation of files for the Wannier90 code.
* 1: Generate files for the Wannier90 code.
* 0: Do not generate files for the Wannier90 code.)";
        item.default_value = "0";
        item.unit = "";
        read_sync_bool(input.towannier90);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.towannier90)
            {
                if (para.input.calculation != "nscf")
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "to use towannier90, please set calculation = nscf");
                }
                if (para.input.nspin == 2)
                {
                    if (para.input.wannier_spin != "up" && para.input.wannier_spin != "down")
                    {
                        ModuleBase::WARNING_QUIT("ReadInput",
                                                 "to use towannier90, please set wannier_spin = up "
                                                 "or down");
                    }
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("nnkpfile");
        item.annotation = "the wannier90 code nnkp file name";
        item.category = "Berry phase and wannier90 interface";
        item.type = "String";
        item.description = "The file name generated when running \"wannier90 -pp ...\" command";
        item.default_value = "seedname.nnkp";
        item.unit = "";
        read_sync_string(input.nnkpfile);
        this->add_item(item);
    }
    {
        Input_Item item("wannier_method");
        item.annotation = "different implementation methods under Lcao basis set";
        item.category = "Berry phase and wannier90 interface";
        item.type = "Integer";
        item.description = R"(Only available on LCAO basis, using different methods to generate "\.mmn" file and "\.amn" file.
* 1: Calculated using the lcao_in_pw method, the calculation accuracy can be improved by increasing ecutwfc to maintain consistency with the pw basis set results.
* 2: The overlap between atomic orbitals is calculated using grid integration. The radial grid points are generated using the Gauss-Legendre method, while the spherical grid points are generated using the Lebedev-Laikov method.)";
        item.default_value = "1";
        item.unit = "";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            /*
                       Developer's notes: on the repair of lcao_in_pw

                       lcao_in_pw is a special basis_type, for scf calculation,
                      it follows workflow of pw, but for nscf the toW90
                      calculation, the interface is in ESolver_KS_LCAO_elec,
                       therefore lcao_in_pw for towannier90 calculation follows
                      lcao.

                       In the future lcao_in_pw will have its own ESolver.

                       2023/12/22 use new psi_base to expand numerical
                      atomic orbitals, ykhuang
                   */
            if (para.input.towannier90 && para.input.basis_type == "lcao_in_pw")
            {
                para.input.wannier_method = 1;
            }
        };
        read_sync_int(input.wannier_method);
        this->add_item(item);
    }
    {
        Input_Item item("wannier_spin");
        item.annotation = "calculate spin in wannier90 code interface";
        item.category = "Berry phase and wannier90 interface";
        item.type = "String";
        item.description = R"(The spin direction for the Wannier function calculation when nspin is set to 2
* up: Calculate spin up for the Wannier function.
* down: Calculate spin down for the Wannier function.)";
        item.default_value = "up";
        item.unit = "";
        read_sync_string(input.wannier_spin);
        this->add_item(item);
    }
    {
        Input_Item item("out_wannier_mmn");
        item.annotation = "output .mmn file or not";
        item.category = "Berry phase and wannier90 interface";
        item.type = "Boolean";
        item.description = R"(Write the "*.mmn" file or not.
* 0: don't write the "*.mmn" file.
* 1: write the "*.mmn" file.)";
        item.default_value = "1";
        item.unit = "";
        read_sync_bool(input.out_wannier_mmn);
        this->add_item(item);
    }
    {
        Input_Item item("out_wannier_amn");
        item.annotation = "output .amn file or not";
        item.category = "Berry phase and wannier90 interface";
        item.type = "Boolean";
        item.description = R"(Write the "*.amn" file or not.
* 0: don't write the "*.amn" file.
* 1: write the "*.amn" file.)";
        item.default_value = "1";
        item.unit = "";
        read_sync_bool(input.out_wannier_amn);
        this->add_item(item);
    }
    {
        Input_Item item("out_wannier_eig");
        item.annotation = "output .eig file or not";
        item.category = "Berry phase and wannier90 interface";
        item.type = "Boolean";
        item.description = R"(Write the "*.eig" file or not.
* 0: don't write the "*.eig" file.
* 1: write the "*.eig" file.)";
        item.default_value = "1";
        item.unit = "";
        read_sync_bool(input.out_wannier_eig);
        this->add_item(item);
    }
    {
        Input_Item item("out_wannier_spn");
        item.annotation = "write Wannier90 spin matrices";
        item.category = "Berry phase and wannier90 interface";
        item.type = "Boolean";
        item.description = "Write <seedname>.spn with the x, y, z Pauli matrix elements. "
                           "Set spinors=true and spn_formatted=true in the Wannier90 input.";
        item.default_value = "1 when the output requirements are met, 0 otherwise";
        item.domain.add_requirement("out_wannier_spn==true",
                                    "towannier90==true and calculation==nscf and basis_type==lcao "
                                    "and wannier_method==2 and nspin==4");
        read_sync_bool(input.out_wannier_spn);
        item.reset_value = [this](const Input_Item& item, Parameter& para) {
            if (!item.is_read())
            {
                // The basis_type reset has already mapped lcao_in_pw to lcao for Wannier90.
                const bool lcao = std::any_of(readvalue_items.begin(), readvalue_items.end(), [](const Input_Item* input) {
                    return input->label == "basis_type" && input->str_values.front() == "lcao";
                });
                const Input_para& inp = para.inp;
                para.input.out_wannier_spn = inp.towannier90 && inp.calculation == "nscf" && lcao
                                             && inp.wannier_method == 2 && inp.nspin == 4;
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("out_wannier_unk");
        item.annotation = "output UNK. file or not";
        item.category = "Berry phase and wannier90 interface";
        item.type = "Boolean";
        item.description = R"(Write the "UNK.*" file or not.
* 0: don't write the "UNK.*" file.
* 1: write the "UNK.*" file.)";
        item.default_value = "0";
        item.unit = "";
        read_sync_bool(input.out_wannier_unk);
        this->add_item(item);
    }
    {
        Input_Item item("out_wannier_wvfn_formatted");
        item.annotation = "output UNK. file in text format or in binary format";
        item.category = "Berry phase and wannier90 interface";
        item.type = "Boolean";
        item.description = R"(Write the "UNK.*" file in ASCII format or binary format.
* 0: write the "UNK.*" file in binary format.
* 1: write the "UNK.*" file in ASCII format (text file format).)";
        item.default_value = "1";
        item.unit = "";
        read_sync_bool(input.out_wannier_wvfn_formatted);
        this->add_item(item);
    }
}
} // namespace ModuleIO
