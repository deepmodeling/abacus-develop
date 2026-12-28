#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/formatter.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_xc/general_exx_info.h"

#include <algorithm>

namespace ModuleIO
{
namespace
{
void parse_init_wfc(const std::vector<std::string>& values, Input_para& input)
{
    if (values.empty() || values.size() > 2)
    {
        ModuleBase::WARNING_QUIT("ReadInput", "init_wfc accepts one or two values");
    }

    const std::vector<std::string> valid_methods
        = {"atomic", "atomic+random", "random", "nao", "nao+random", "file"};
    if (std::find(valid_methods.begin(), valid_methods.end(), values[0]) == valid_methods.end())
    {
        ModuleBase::WARNING_QUIT("ReadInput", nofound_str(valid_methods, "init_wfc"));
    }

    input.init_wfc = values[0];
    input.init_wfc_file_format.clear();
    if (input.init_wfc != "file")
    {
        if (values.size() == 2)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "only init_wfc file accepts a second value");
        }
        return;
    }

    if (values.size() == 2)
    {
        if (values[1] != "txt" && values[1] != "binary")
        {
            ModuleBase::WARNING_QUIT("ReadInput", "the init_wfc file format must be txt or binary");
        }
        input.init_wfc_file_format = values[1];
    }
}
} // namespace

void ReadInput::item_sys_init()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("init_wfc");
        item.annotation = "atomic; atomic+random; random; nao; nao+random; file txt; file binary";
        item.category = "System variables";
        item.type = "Vector of string";
        item.description = R"(The method used to initialize wavefunction coefficients. The available options and behavior depend on `basis_type`.

For `basis_type=pw`, the available options are:
* `atomic`: Use atomic pseudo wavefunctions from `PP_PSWFC`. If no `PP_PSWFC` states are available, all bands are initialized randomly. If the number of atomic states is smaller than `nbands`, the remaining bands are initialized randomly.
* `atomic+random`: If there are at least `nbands` atomic states, apply an approximately 5% multiplicative random perturbation to the atomic initialization. If there are fewer atomic states than `nbands`, use the atomic states and initialize the remaining bands randomly, as for `atomic`.
* `random`: Initialize all bands with random coefficients.
* `nao`: Use numerical atomic orbitals. If the number of NAO states is smaller than `nbands`, the remaining bands are initialized randomly.
* `nao+random`: Apply an approximately 5% multiplicative random perturbation to the NAO initialization; any bands not covered by NAO states are first initialized randomly.
* `file binary`: Read binary `wf*_pw.dat` files generated with `out_wfc_pw=2` from `read_file_dir`. The files must match the current k points, `nbands`, plane-wave layout, and lattice. The `txt` format is not supported for PW wavefunctions.

For `basis_type=lcao`, the file options are:
* `file txt`: Read text `wf*_nao.txt` files generated with `out_wfc_lcao=1` from `read_file_dir`.
* `file binary`: Read binary `wf*_nao.dat` files generated with `out_wfc_lcao=2` from `read_file_dir`.

Select the same file format as the SCF calculation. ABACUS does not try the other format. Match the NAO basis, spin settings, KPT, k-point order and symmetry (including -1 when used). The files must contain enough bands. Ordinary initialization reads the first frame of files without a geometry-step index. Real-time TDDFT can also read indexed snapshots. A Cartesian k-vector mismatch stops get_wf, get_pchg and real-time TDDFT restarts. For a file used as an initial guess, ABACUS warns and continues.

For `basis_type=lcao_in_pw`, `init_wfc` is automatically set to `nao`.

[NOTE] For `calculation=get_wf` or `calculation=get_pchg`, non-file initialization choices are automatically changed to the file option appropriate for the selected basis. An explicitly selected file format is preserved. If `basis_type=lcao_in_pw` is also used, the final value is `nao`.)";
        item.default_value = "atomic";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_init_wfc(item.str_values, para.input);
        };
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if ((para.input.calculation == "get_pchg" || para.input.calculation == "get_wf")
                && para.input.init_wfc != "file")
            {
                para.input.init_wfc = "file";
                para.input.init_wfc_file_format.clear();
            }
            if (para.input.basis_type == "lcao_in_pw")
            {
                if (para.input.init_wfc != "nao")
                {
                    para.input.init_wfc = "nao";
                    GlobalV::ofs_warning << "init_wfc is set to nao when "
                                            "basis_type is lcao_in_pw"
                                         << std::endl;
                }
                para.input.init_wfc_file_format.clear();
            }
            else if (para.input.init_wfc == "file" && para.input.init_wfc_file_format.empty())
            {
                para.input.init_wfc_file_format = para.input.basis_type == "lcao" ? "txt" : "binary";
            }
        };
        item.get_final_value = [](Input_Item& item, const Parameter& para) {
            item.final_value << para.input.init_wfc;
            if (para.input.init_wfc == "file")
            {
                item.final_value << " " << para.input.init_wfc_file_format;
            }
        };
        add_string_bcast(input.init_wfc);
        add_string_bcast(input.init_wfc_file_format);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const std::vector<std::string> valid_methods
                = {"atomic", "atomic+random", "random", "nao", "nao+random", "file"};
            if (std::find(valid_methods.begin(), valid_methods.end(), para.input.init_wfc) == valid_methods.end())
            {
                ModuleBase::WARNING_QUIT("ReadInput", nofound_str(valid_methods, "init_wfc"));
            }
            if (para.input.init_wfc == "file"
                && para.input.init_wfc_file_format != "txt"
                && para.input.init_wfc_file_format != "binary")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "the init_wfc file format must be txt or binary");
            }
            if (para.input.init_wfc == "file" && para.input.basis_type == "pw"
                && para.input.init_wfc_file_format == "txt")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "init_wfc file txt is not supported for basis_type=pw");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("init_chg");
        item.annotation = "source of the initial charge density";
        item.category = "System variables";
        item.type = "String";
        item.description =
            R"(This variable is used for both plane wave set and localized orbitals set. It indicates the type of starting density.

* atomic: the density is starting from the summation of the atomic density of single atoms.
* file: the density will be read in from a binary file charge-density.dat first. If it does not exist, the charge density will be read in from cube files.
* wfc: the density will be calculated by wavefunctions and occupations.
* dmk (LCAO only): read the density matrices written by out_dmk from read_file_dir and transform DM(k) to DM(R). Match the k points, spin setup and out_app_flag of the source calculation.
* dmr (LCAO only): read the density matrices written by out_dmr from CSR files in read_file_dir. For EXX NSCF, use nspin 1 or 2 and the same uniform Gamma-centered mesh recorded in the source files. For spinors or band paths, use init_chg file with saved charge and exchange matrices.
* hr (LCAO only): read the real-space Hamiltonian from hrs1_nao.csr in read_file_dir and diagonalize it to construct the initial charge density. For nspin=2, also supply hrs2_nao.csr.
* auto: Abacus first attempts to read the density from a file; if not found, it defaults to using atomic density.)";
        item.default_value = "atomic";
        item.domain.set_choices({"atomic", "file", "wfc", "auto", "dmk", "dmr", "hr"});
        item.domain.add_requirement("init_chg in [dmk, dmr, hr]", "basis_type==lcao");
        read_sync_string(input.init_chg);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.calculation == "nscf" || para.input.calculation == "get_s")
            {
                if (para.input.init_chg != "file" && para.input.init_chg != "dmk" && para.input.init_chg != "dmr" &&
                    para.input.init_chg != "hr")
                {
                    ModuleBase::GlobalFunc::AUTO_SET("init_chg", para.input.init_chg);
                    para.input.init_chg = "file";
                }
            }
        };
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
            if (para.inp.calculation != "nscf" || (para.inp.init_chg != "dmk" && para.inp.init_chg != "dmr"))
            {
                return;
            }
            const std::string functional = FmtCore::lower(para.inp.dft_functional);
            if (!xc_uses_exact_exchange(functional))
            {
                return;
            }
            if (para.inp.init_chg == "dmk")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "EXX NSCF cannot use init_chg=dmk. Use init_chg=dmr on "
                                                      "a matching Gamma-centered mesh for nspin=1 or 2, or use "
                                                      "init_chg=file with saved charge and exchange matrices.");
            }
            if (para.inp.nspin == 4)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "EXX NSCF cannot reconstruct spinor exchange from real DM(R) "
                                                      "for nspin=4. Use saved EXX matrices and init_chg file.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("init_vel");
        item.annotation = "read velocity from STRU or not";
        item.category = "System variables";
        item.type = "Boolean";
        item.description = R"(* True: read the atom velocity (atomic unit : 1 a.u. = 21.877 Angstrom/fs) from the atom file (STRU) and determine the initial temperature md_tfirst. If md_tfirst is unset or less than zero, init_vel is autoset to be true.
* False: assign value to atom velocity using Gaussian distributed random numbers.)";
        item.default_value = "False";
        read_sync_bool(input.init_vel);
        this->add_item(item);
    }
    {
        Input_Item item("dm_to_rho");
        item.annotation = "reads dmr in npz format and calculates electron density";
        item.category = "System variables";
        item.type = "Boolean";
        item.description = "Reads density matrix in npz format and calculates electron density.";
        item.default_value = "False";
        read_sync_bool(input.dm_to_rho);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.dm_to_rho && GlobalV::NPROC > 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "dm_to_rho is not available for parallel calculations");
            }
            if (para.input.dm_to_rho && para.inp.gamma_only)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "dm_to_rho is not available for gamma_only calculations");
            }
            if (para.input.dm_to_rho)
            {
#ifndef __CNPY
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "to write in npz format, please "
                                         "recompile with -DENABLE_CNPY=1");
#endif
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("chg_extrap");
        item.annotation = "atomic; first-order; second-order; dm:coefficients of SIA";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Charge extrapolation method for MD, relaxation, and socket-driven calculations.

When set to default, ABACUS chooses second-order for md, first-order for
relax/cell-relax and socket_driver calculations, and atomic for other calculations. Socket-driven
molecular dynamics can explicitly set second-order if the external driver
updates structures smoothly enough for second-order extrapolation.)";
        item.default_value = "default";
        read_sync_string(input.chg_extrap);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.chg_extrap == "default" && para.input.calculation == "md")
            {
                para.input.chg_extrap = "second-order";
            }
            else if (para.input.chg_extrap == "default"
                     && (para.input.calculation == "relax" || para.input.calculation == "cell-relax" || para.input.socket_driver))
            {
                para.input.chg_extrap = "first-order";
            }
            else if (para.input.chg_extrap == "default")
            {
                para.input.chg_extrap = "atomic";
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("stru_file");
        item.annotation = "the filename of file containing atom positions";
        item.category = "Input files";
        item.type = "String";
        item.description = "The name of the structure file containing various information about atom species, "
                          "including pseudopotential files, local orbitals files, cell information, atom positions, "
                          "and whether atoms should be allowed to move.";
        item.default_value = "STRU";
        read_sync_string(input.stru_file);
        this->add_item(item);
    }
    {
        Input_Item item("kpoint_file");
        item.annotation = "the name of file containing k points";
        item.category = "Input files";
        item.type = "String";
        item.description = "The name of the k-point file that includes the k-point information of Brillouin zone.";
        item.default_value = "KPT";
        read_sync_string(input.kpoint_file);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.stru_file == "")
            {
                GlobalV::ofs_warning << "kpoint_file is set to KPT when stru_file is not set" << std::endl;
                para.input.stru_file = "KPT";
            }
        };
        this->add_item(item);
    }
}
} // namespace ModuleIO
