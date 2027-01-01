#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"

#include <algorithm>
#include <cmath>

namespace ModuleIO
{
void ReadInput::item_elec_stru_occ()
{
    {
        Input_Item item("nbands");
        item.domain.set_rule("value>=0");
        item.annotation = "number of bands";
        item.category = "Electronic structure";
        item.type = "Integer";
        item.description = R"(Number of Kohn-Sham orbitals to calculate. Omitting `nbands` is equivalent to setting it to `0`.
* In KSDFT, `0` selects the band count automatically based on the electron count and spin configuration, with extra bands for unoccupied states. In LCAO calculations, this count cannot exceed the number of atomic orbitals in the basis. When using smearing, include enough unoccupied bands.
* In SDFT (`esolver_type=sdft`), `0` means no deterministic Kohn-Sham orbitals. A positive value sets their number for mixed stochastic-deterministic DFT. Use `nbands_sto` to set the number of stochastic orbitals.)";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.nbands);
        this->add_item(item);
    }
    {
        Input_Item item("nelec");
        item.domain.set_rule("value>=0");
        item.annotation = "input number of electrons";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = R"(* 0.0: The total number of electrons will be calculated by the sum of valence electrons (i.e. assuming neutral system).
* >0.0: this denotes the total number of electrons in the system. Must be less than 2*nbands.)";
        item.default_value = "0.0";
        item.unit = "";
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.nelec < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "nelec should be greater than 0.");
            }
            if (para.input.nelec > 0 && para.input.nbands > 0 && para.input.nelec > 2 * para.input.nbands)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "nelec > 2*nbnd , bands not enough!");
            }
        };
        read_sync_double(input.nelec);
        this->add_item(item);
    }
    {
        Input_Item item("nelec_delta");
        item.annotation = "change in the number of total electrons";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = "The total number of electrons will be calculated by nelec+nelec_delta.";
        item.default_value = "0.0";
        item.unit = "";
        read_sync_double(input.nelec_delta);
        this->add_item(item);
    }
    {
        Input_Item item("nupdown");
        item.domain.add_requirement("nspin==1", "nupdown==0");
        item.annotation = "the difference number of electrons between spin-up "
                          "and spin-down";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = R"(* 0.0: no constrain apply to system.
* >0.0: The different number of electrons between spin-up and spin-down channels. The range of value must be in [-nelec ~ nelec]. It is one type of constrainted DFT method, two Fermi energies will be calculated.)";
        item.default_value = "0.0";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.nupdown = doublevalue;
            para.sys.two_fermi = (doublevalue != 0.0);
        };
        item.reset_value = [](const Input_Item&, Parameter& para) {
            if (para.input.nspin == 1)
            {
                para.sys.two_fermi = false;
            }
        };
        sync_double(input.nupdown);
        add_bool_bcast(sys.two_fermi);
        this->add_item(item);
    }
    {
        Input_Item item("dft_functional");
        item.add_choice_requirement({"hf", "pbe0"}, "rdmft_power_alpha==1");
        item.add_choice_requirement({"muller"}, "rdmft_power_alpha==0.5");
        item.annotation = "exchange correlation functional";
        item.category = "Electronic structure";
        item.type = "String";
        item.description = R"(In our package, the XC functional can either be set explicitly using the dft_functional keyword in INPUT file. If dft_functional is not specified, ABACUS will use the xc functional indicated in the pseudopotential file. On the other hand, if dft_functional is specified, it will overwrite the functional from pseudopotentials and performs calculation with whichever functional the user prefers. We further offer two ways of supplying exchange-correlation functional. The first is using 'short-hand' names. A complete list of 'short-hand' expressions can be found in the source code. Supported density functionals are:
* LDA functionals
  * LDA (equivalent with PZ and SLAPZNOGXNOGC), PWLDA
* GGA functionals
  * PBE (equivalent with SLAPWPBXPBC), PBESOL, REVPBE, WC, BLYP, BP(referred to BP86), PW91, HCTH, OLYP, BLYP_LR
* meta-GGA functionals
  * SCAN (require LIBXC)
* Hybrid functionals
  * PBE0, HF
  * If LIBXC is available, additional short-hand names of hybrid functionals are supported: HSE(referred to HSE06), B3LYP, LC_PBE, LC_WPBE, LRC_WPBE, LRC_WPBEH, CAM_PBEH, WP22, CWP22, MULLER (equivalent with POWER)
* Hybrid meta-GGA functionals
  * SCAN0 (require LIBXC)

The other way is only available when compiling with LIBXC, and it allows for supplying exchange-correlation functionals as combinations of LIBXC keywords for functional components, joined by a plus sign, for example, dft_functional='LDA_X_1D_EXPONENTIAL+LDA_C_1D_CSC'.)";
        item.default_value = "Used the same as DFT functional as specified in the pseudopotential files.";
        item.unit = "";
        read_sync_string(input.dft_functional);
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
        item.description = "Customized parameterization of the exchange part of an XC functional. The first value should be the Libxc ID of the original functional, followed by the complete list of external parameters required by the linked Libxc version. If unset, Libxc's own default parameters are used. For functional IDs and parameter definitions, refer to the Libxc documentation and source code."
                          "\n\n[NOTE] Solely setting this keyword will take no effect on XC functionals. One should also set "
                          "dft_functional to the corresponding functional to apply the customized parameterization. "
                          "Presently this feature can only support parameterization on one exchange functional.";
        item.default_value = "";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.xc_exch_ext.resize(item.get_size());
            std::transform(item.str_values.begin(), item.str_values.end(),
                           para.input.xc_exch_ext.begin(),
                           [](const std::string& str) { return std::stod(str); });
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (!item.is_read())
            {
                return;
            }
            if (para.input.xc_exch_ext.size() < 2)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput",
                    "xc_exch_ext requires a Libxc ID followed by external parameters.");
            }
            // the first value is actually an integer, not a double
            const double libxc_id_dbl = para.input.xc_exch_ext[0];
            if (std::abs(libxc_id_dbl - std::round(libxc_id_dbl)) > 1.0e-6)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "The first parameter (libxc id) can never be a float number");
            }
            // the first value is a positive integer
            if (libxc_id_dbl < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "The first parameter (libxc id) should be a positive integer");
            }
        };
        sync_doublevec(input.xc_exch_ext,
                       para.input.xc_exch_ext.size(),
                       0.0);
        this->add_item(item);
    }
    {
        Input_Item item("xc_corr_ext");
        item.annotation = "customize Libxc correlation functional parameters";
        item.category = "Electronic structure";
        item.type = "Integer followed by Real values";
        item.description = "Customized parameterization of the correlation part of an XC functional. The first value should be the Libxc ID of the original functional, followed by the complete list of external parameters required by the linked Libxc version. If unset, Libxc's own default parameters are used. For functional IDs and parameter definitions, refer to the Libxc documentation and source code."
                          "\n\n[NOTE] Solely setting this keyword will take no effect on XC functionals. One should also set "
                          "dft_functional to the corresponding functional to apply the customized parameterization. "
                          "Presently this feature can only support parameterization on one correlation functional.";
        item.default_value = "";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.xc_corr_ext.resize(item.get_size());
            std::transform(item.str_values.begin(), item.str_values.end(),
                           para.input.xc_corr_ext.begin(),
                           [](const std::string& str) { return std::stod(str); });
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (!item.is_read())
            {
                return;
            }
            if (para.input.xc_corr_ext.size() < 2)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput",
                    "xc_corr_ext requires a Libxc ID followed by external parameters.");
            }
            // the first value is actually an integer, not a double
            const double libxc_id_dbl = para.input.xc_corr_ext[0];
            if (std::abs(libxc_id_dbl - std::round(libxc_id_dbl)) > 1.0e-6)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "The first parameter (libxc id) can never be a float number");
            }
            // the first value is a positive integer
            if (libxc_id_dbl < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "The first parameter (libxc id) should be a positive integer");
            }
        };
        sync_doublevec(input.xc_corr_ext,
                       para.input.xc_corr_ext.size(),
                       0.0);
        this->add_item(item);
    }
    {
        Input_Item item("pseudo_rcut");
        item.annotation = "default #exchange correlation functional";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = "Cut-off of radial integration for pseudopotentials.";
        item.default_value = "15";
        item.unit = "Bohr";
        read_sync_double(input.pseudo_rcut);
        this->add_item(item);
    }
    {
        Input_Item item("pseudo_mesh");
        item.annotation = "0: use our own mesh to do radial renormalization; "
                          "1: use mesh as in QE";
        item.category = "Electronic structure";
        item.type = "Boolean";
        item.description = R"(* 0: Use a mesh for radial integration of pseudopotentials.
* 1: Use the mesh that is consistent with quantum espresso)";
        item.default_value = "0";
        item.unit = "";
        read_sync_bool(input.pseudo_mesh);
        this->add_item(item);
    }
    {
        Input_Item item("nspin");
        item.domain.add_requirement("noncolin==true or lspinorb==true", "nspin==4");
        item.annotation = "1: spin-degenerate; 2: collinear spin-polarized; 4: noncollinear or spin-orbit coupling (SOC)";
        item.category = "Electronic structure";
        item.type = "Integer";
        item.description = R"(Number of density components. For `nspin=4`, these are the charge density and the three components of the magnetization density.
* `1`: Spin-degenerate calculations.
* `2`: Collinear spin-polarized calculations.
* `4`: Noncollinear or spin-orbit coupling (SOC) calculations. Set `nspin` to `4` explicitly when `noncolin` or `lspinorb` is enabled.

[NOTE] With `nspin=2`, if all initial magnetic moments in `STRU` are zero, a moment of `1.0` is automatically assigned to every atom unless `symmetry=1`.

[NOTE] With `nspin=4`, no magnetic moment is assigned automatically. If all initial magnetic moments in `STRU` are zero, a warning is printed. Set `mag` explicitly in `STRU` for magnetic atoms if a magnetic ground state is expected.)";
        item.default_value = "1";
        item.unit = "";
        item.domain.set_choices({"1", "2", "4"});
        read_sync_int(input.nspin);
        this->add_item(item);
    }
    {
        Input_Item item("gga_grad");
        item.annotation = "Noncollinear GGA gradient method: 0 original, 1 local axis, 2 regularized mapped-density LCA";
        item.category = "Electronic structure";
        item.type = "Integer";
        item.description = R"(Selects the local spin mapping for LDA/GGA functionals in magnetic `nspin=4` calculations.
* `0`: In the built-in GGA gradient correction, constructs spin densities using the local magnetization magnitude, with its sign determined by the projection onto the global quantization axis when that axis is enabled. Otherwise, uses the unsigned magnitude.
* `1`: Always uses the unsigned local magnetization magnitude in the built-in GGA gradient correction, independent of the global quantization axis. For Libxc functionals, `0` and `1` are equivalent.
* `2`: Uses the regularized spin densities $\rho_{\pm}=\frac{|n+\rho_{\mathrm{core}}|\pm\min(S_{\eta}(r),|n+\rho_{\mathrm{core}}|)}{2}$, where $n$ is the valence electron density, $\rho_{\mathrm{core}}$ is the NLCC core density, and $r=|\boldsymbol{m}|$. With $x=r/\eta$ and fixed $\eta=10^{-3}\,\mathrm{electrons}/\mathrm{bohr}^{3}$, the $C^2$ mapping is $S_{\eta}(r)=\eta x^3(3x^2-8x+6)$ for $r\lt\eta$, and $S_{\eta}(r)=r$ otherwise. GGA gradients use these mapped densities. This regularization affects both LDA and GGA and can change energies and magnetic responses.

When omitted, the value is `2` for `esolver_type=tddft` and `0` otherwise. Explicit values are preserved.)";
        item.default_value = "`2` for `esolver_type=tddft`; `0` otherwise";
        item.unit = "";
        item.domain.set_choices({"0", "1", "2"});
        read_sync_int(input.gga_grad);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (!item.is_read() && para.inp.esolver_type == "tddft")
            {
                para.input.gga_grad = 2;
            }
        };
        this->add_item(item);
    }
}
} // namespace ModuleIO
