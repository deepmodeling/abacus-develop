#include "read_input.h"

#include "read_input_tool.h"
#include "source_base/formatter.h"
#include "source_base/tool_quit.h"
#include "tb09_augmentation_mode.h"

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace ModuleIO
{
void ReadInput::item_xc()
{
    {
        Input_Item item("dft_functional");
        item.add_choice_requirement({"hf", "pbe0"}, "rdmft_power_alpha==1");
        item.add_choice_requirement({"muller"}, "rdmft_power_alpha==0.5");
        item.annotation = "exchange correlation functional";
        item.category = "Electronic structure";
        item.type = "String";
        item.description =
            R"(In our package, the XC functional can either be set explicitly using the dft_functional keyword in INPUT file. If dft_functional is not specified, ABACUS will use the xc functional indicated in the pseudopotential file. On the other hand, if dft_functional is specified, it will overwrite the functional from pseudopotentials and performs calculation with whichever functional the user prefers. We further offer two ways of supplying exchange-correlation functional. The first is using 'short-hand' names. A complete list of 'short-hand' expressions can be found in the source code. Supported density functionals are:
* LDA functionals
  * LDA (equivalent with PZ and SLAPZNOGXNOGC), PWLDA
* GGA functionals
  * PBE (equivalent with SLAPWPBXPBC), PBESOL, REVPBE, WC, BLYP, BP(referred to BP86), PW91, HCTH, OLYP, BLYP_LR
* meta-GGA functionals
  * SCAN (require LIBXC)
* Model exchange-correlation potentials
  * mBJ (case-insensitive) selects the same Tran-Blaha model potential as TB09.
  * TB09: Tran-Blaha exchange with PW92 LDA correlation (requires LIBXC). Use LCAO SCF or NSCF with `init_chg dmr` or with `init_chg file` and matching binary charge and kinetic-energy density restarts. Use restart data from the same structure, basis and spin representation. Supported spin settings are `nspin 1`, `nspin 2`, and spinors (`nspin 4`, `gamma_only 0`) with or without SOC. For spinors, TB09 uses a local spin projection along the magnetization. The default is a global c obtained from the cell average of the relative total-density gradient. Use `xc_exch_ext 208 <c> 0` to fix c. In SCF both charge and kinetic-energy density are converged. The output includes eigenvalues and supports Hamiltonian and overlap matrix export.
    The collinear Gamma-only PEXSI path (`ks_solver pexsi`, `gamma_only 1`, `nspin 2`) is unavailable with TB09.
* Hybrid functionals
  * PBE0, HF
  * If LIBXC is available, additional short-hand names of hybrid functionals are supported: HSE(referred to HSE06), B3LYP, LC_PBE, LC_WPBE, LRC_WPBE, LRC_WPBEH, CAM_PBEH, WP22, CWP22, MULLER (equivalent with POWER)
* Hybrid meta-GGA functionals
  * SCAN0 (require LIBXC)

The other way is only available when compiling with LIBXC, and it allows for supplying exchange-correlation functionals as combinations of LIBXC keywords for functional components, joined by a plus sign, for example, dft_functional='LDA_X_1D_EXPONENTIAL+LDA_C_1D_CSC'.)";
        item.default_value = "Used the same as DFT functional as specified in the pseudopotential files.";
        item.unit = "";
        item.domain.scalar();
        item.read_value = [](const Input_Item &item, Parameter &para)
        {
            const std::string value = strvalue;
            para.input.dft_functional = FmtCore::upper(value) == "MBJ" ? "TB09" : value;
        };
        sync_string(input.dft_functional);
        item.check_value = [](const Input_Item &, const Parameter &para)
        {
            const Input_para &inp = para.input;
            const std::string functional = FmtCore::upper(inp.dft_functional);
            if (functional.find("MGGA_X_TB09") != std::string::npos)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "Use dft_functional TB09 for the Tran-Blaha model potential.");
            }
            if (functional != "TB09")
            {
                return;
            }
#ifndef __LIBXC
            ModuleBase::WARNING_QUIT("ReadInput", "TB09 requires ABACUS built with Libxc.");
#else
            const bool static_electronic_run = inp.calculation == "scf" || inp.calculation == "nscf";
            if (inp.basis_type != "lcao" || inp.esolver_type != "ksdft" || !static_electronic_run || inp.cal_force ||
                inp.cal_stress || inp.dft_plus_u != 0 || inp.deepks_scf || inp.deepks_out_labels > 0 || inp.rdmft ||
                inp.rpa || inp.socket_driver || !inp.vl_in_h)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "TB09 requires LCAO SCF or NSCF with the local potential "
                                 "enabled, without forces, stress, DFT+U, DeePKS, RDMFT, RPA, or a socket driver.");
            }
            if (inp.nspin != 1 && inp.nspin != 2 && inp.nspin != 4)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "TB09 supports nspin 1, 2, or 4.");
            }
            if (inp.nspin == 4 && inp.gamma_only)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "Spinor TB09 requires gamma_only 0.");
            }
            const bool restart_density = inp.init_chg == "dmr" || inp.init_chg == "file";
            if (!restart_density || inp.init_wfc == "file")
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "TB09 requires init_chg dmr with a compatible LCAO density matrix, or init_chg file "
                                 "with matching charge and kinetic-energy density restarts. Omit init_wfc file.");
            }
            if (inp.scf_ene_thr > 0.0)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "TB09 SCF uses density convergence only. Set scf_ene_thr to a non-positive value.");
            }
            if (inp.out_xc_r[0] >= 0)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "The energy-derivative output out_xc_r is unavailable for TB09. Use out_pot for the "
                                 "local potential.");
            }
            const std::vector<double> &exchange = inp.xc_exch_ext;
            const bool fixed_c = !exchange.empty();
            if (fixed_c &&
                (exchange.size() != 3 || exchange[0] != 208.0 || !std::isfinite(exchange[1]) || exchange[2] != 0.0))
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "Use xc_exch_ext 208 <c> 0 for fixed-c TB09, or omit xc_exch_ext for automatic c.");
            }
            if (!inp.xc_corr_ext.empty())
            {
                ModuleBase::WARNING_QUIT("ReadInput", "TB09 uses PW92 correlation with its standard parameters.");
            }
#endif
        };
        this->add_item(item);
    }
    {
        Input_Item item("tb09_augmentation");
        item.domain.set_choices({"off", "core", "full", "atom", "fit"});
        item.annotation = "norm-conserving TB09 core and one-center XC corrections";
        item.category = "Electronic structure";
        item.type = "String";
        item.default_value = "off";
        item.description =
            R"(Use off for standard mBJ or core for the smooth core correction. Full, atom and fit also add the nonspherical one-center XC potential. On dual-map data, atom uses the original atomic projectors and fit uses a weighted fit of the crystal orbitals inside each atom. Full uses the original projector map on dual-map data and the declared map on legacy data. Each augmented mode requires a matched UPF and .tb09 file. All three one-center modes require LCAO, the full k-point mesh, the nonlocal potential and init_chg dmr. Use symmetry -1 or, for nspin 2 or 4, symmetry 1 to impose the initial magnetic group's real-space symmetry. Automatic c uses the total smooth density. In all one-center modes it includes the AE minus pseudo integral of the relative total-density gradient in each sphere.)";
        item.description += " One-center XC is included in out_hsr. Individual XC exports (out_mat_xc, out_mat_xc2, "
                            "out_mat_vxck) and band-term decomposition (out_eband) are unavailable in these modes.";
        read_sync_string(input.tb09_augmentation);
        item.check_value = [](const Input_Item &, const Parameter &para)
        {
            const Input_para &inp = para.input;
            const std::string &mode = inp.tb09_augmentation;
            if (mode == "off")
            {
                return;
            }
            if (FmtCore::upper(inp.dft_functional) != "TB09" || (inp.nspin != 1 && inp.nspin != 2 && inp.nspin != 4) ||
                !inp.vnl_in_h)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "TB09 NC augmentation requires TB09, nspin 1, 2, or 4, and vnl_in_h.");
            }
            if (inp.lspinorb && std::abs(inp.soc_lambda - 1.0) > 1.e-8)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "Use the SOC scale of the paired UPF with TB09 augmentation.");
            }
            const bool valid_symmetry = inp.symmetry == "-1" || (inp.nspin > 1 && inp.symmetry == "1");
            if (TB09::has_one_center(mode) && (!valid_symmetry || inp.init_chg != "dmr" || inp.basis_type != "lcao"))
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "One-center TB09 needs basis_type lcao, init_chg dmr and symmetry -1, or symmetry 1 "
                                 "with nspin 2 or 4 on the full k mesh.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("device_xc");
        item.domain.set_choices({"cpu", "gpu"});
        item.domain.add_requirement("device_xc==gpu", "device==gpu");
        item.annotation = "device for Libxc LDA/GGA potential evaluation";
        item.category = "Electronic structure";
        item.type = "String";
        item.description = "Selects CPU or CUDA evaluation of the Libxc LDA/GGA potential, including the "
                           "semilocal part of HSE. GPU evaluation requires ABACUS built with ENABLE_LIBXC_CUDA=ON "
                           "and CUDA-enabled Libxc >= 7.1.0. Built-in functionals (except noncollinear PBE "
                           "potential evaluation when the density PW basis runs on CUDA), meta-GGA, response "
                           "kernels and separate force/stress evaluations retain their CPU implementation.";
        item.default_value = "cpu";
        read_sync_string(input.device_xc);
        this->add_item(item);
    }
    {
        Input_Item item("xc_temperature");
        item.annotation = "temperature for finite temperature functionals";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = "Specifies temperature when using temperature-dependent XC functionals (KSDT and so on).";
        item.default_value = "0.0";
        item.unit = "Ry";
        read_sync_double(input.xc_temperature);
        this->add_item(item);
    }
    {
        Input_Item item("xc_exch_ext");
        item.annotation = "customize Libxc exchange functional parameters";
        item.category = "Electronic structure";
        item.type = "Integer followed by Real values";
        item.description =
            "Customized parameterization of the exchange part of an XC functional. The first value should be the Libxc "
            "ID of the original functional, followed by the complete list of external parameters required by the "
            "linked Libxc version. If unset, Libxc's own default parameters are used. For functional IDs and parameter "
            "definitions, refer to the Libxc documentation and source code."
            "\n\n[NOTE] Solely setting this keyword will take no effect on XC functionals. One should also set "
            "dft_functional to the corresponding functional to apply the customized parameterization. "
            "Presently this feature can only support parameterization on one exchange functional.";
        item.default_value = "";
        item.unit = "";
        item.read_value = [](const Input_Item &item, Parameter &para)
        {
            para.input.xc_exch_ext.resize(item.get_size());
            std::transform(
                item.str_values.begin(), item.str_values.end(), para.input.xc_exch_ext.begin(),
                [](const std::string &str) { return std::stod(str); });
        };
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
            if (!item.is_read())
            {
                return;
            }
            if (para.input.xc_exch_ext.size() < 2)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "xc_exch_ext requires a Libxc ID followed by external parameters.");
            }
            // the first value is actually an integer, not a double
            const double libxc_id_dbl = para.input.xc_exch_ext[0];
            if (std::abs(libxc_id_dbl - std::round(libxc_id_dbl)) > 1.0e-6)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "The first parameter (libxc id) can never be a float number");
            }
            // the first value is a positive integer
            if (libxc_id_dbl < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "The first parameter (libxc id) should be a positive integer");
            }
        };
        sync_doublevec(input.xc_exch_ext, para.input.xc_exch_ext.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("xc_corr_ext");
        item.annotation = "customize Libxc correlation functional parameters";
        item.category = "Electronic structure";
        item.type = "Integer followed by Real values";
        item.description =
            "Customized parameterization of the correlation part of an XC functional. The first value should be the "
            "Libxc ID of the original functional, followed by the complete list of external parameters required by the "
            "linked Libxc version. If unset, Libxc's own default parameters are used. For functional IDs and parameter "
            "definitions, refer to the Libxc documentation and source code."
            "\n\n[NOTE] Solely setting this keyword will take no effect on XC functionals. One should also set "
            "dft_functional to the corresponding functional to apply the customized parameterization. "
            "Presently this feature can only support parameterization on one correlation functional.";
        item.default_value = "";
        item.unit = "";
        item.read_value = [](const Input_Item &item, Parameter &para)
        {
            para.input.xc_corr_ext.resize(item.get_size());
            std::transform(
                item.str_values.begin(), item.str_values.end(), para.input.xc_corr_ext.begin(),
                [](const std::string &str) { return std::stod(str); });
        };
        item.check_value = [](const Input_Item &item, const Parameter &para)
        {
            if (!item.is_read())
            {
                return;
            }
            if (para.input.xc_corr_ext.size() < 2)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput", "xc_corr_ext requires a Libxc ID followed by external parameters.");
            }
            // the first value is actually an integer, not a double
            const double libxc_id_dbl = para.input.xc_corr_ext[0];
            if (std::abs(libxc_id_dbl - std::round(libxc_id_dbl)) > 1.0e-6)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "The first parameter (libxc id) can never be a float number");
            }
            // the first value is a positive integer
            if (libxc_id_dbl < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "The first parameter (libxc id) should be a positive integer");
            }
        };
        sync_doublevec(input.xc_corr_ext, para.input.xc_corr_ext.size(), 0.0);
        this->add_item(item);
    }
}

std::string ReadInput::tb09_input_errors(const Input_para &inp)
{
    std::string errors;
    if (FmtCore::upper(inp.dft_functional) == "TB09")
    {
        if (inp.ks_solver == "pexsi" && inp.gamma_only && inp.nspin == 2)
        {
            errors += "TB09 does not support ks_solver pexsi with gamma_only 1 and nspin 2. "
                      "Choose a diagonalization solver.\n";
        }
        if (TB09::has_one_center(inp.tb09_augmentation) &&
            (inp.out_mat_xc[0] || inp.out_eband || inp.out_mat_vxck[0] || inp.out_mat_xc2[0]))
        {
            errors += "One-center TB09 cannot export a complete XC matrix or band decomposition with "
                      "out_mat_xc, out_eband, out_mat_vxck or out_mat_xc2. "
                      "Use out_hsr to export the full Hamiltonian and overlap.\n";
        }
    }
    return errors;
}
} // namespace ModuleIO
