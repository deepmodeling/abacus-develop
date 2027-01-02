#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/tool_quit.h"

namespace ModuleIO
{

void ReadInput::item_vdw()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    // vdW Correction
    {
        Input_Item item("vdw_method");
        item.domain.set_choices({"none", "d2", "d3_0", "d3_bj", "d4", "rvv10"});
        // The rVV10 response kernel needed by DFPT and LR-TDDFT forces is not implemented.
        item.domain.add_requirement(
            "vdw_method==rvv10",
            "esolver_type!=dfpt and (cal_force==false or (esolver_type!=lr and esolver_type!=ks-lr))");
        // Without the local potential there is no XC term that carries the rVV10 energy, but the XC stress remains.
        item.domain.add_requirement("vdw_method==rvv10", "vl_in_h==true");
        item.annotation = "the method of calculating vdw (none ; d2 ; d3_0 ; d3_bj ; d4 ; rvv10)";
        item.category = "vdW correction";
        item.type = "String";
        item.description = R"(Specifies the method used for Van der Waals (VdW) correction. Available options are:
* d2: Grimme's D2 dispersion correction method
* d3_0: Grimme's DFT-D3(0) dispersion correction method (zero-damping)
* d3_bj: Grimme's DFTD3(BJ) dispersion correction method (BJ-damping)
* d4: Grimme's DFT-D4 dispersion correction method using the external DFT-D4 library
* rvv10: rVV10 nonlocal correlation evaluated self-consistently and added to the exchange-correlation energy, potential, forces and stress of dft_functional; see rvv10_b and rvv10_c
* none: no vdW correction

[NOTE] ABACUS automatically loads DFT-D3 parameters for supported functionals according to dft_functional setting. Individual user values overwrite the corresponding tabulated values. Setting all four of vdw_s6, vdw_s8, vdw_a1 and vdw_a2 defines a fully custom set and bypasses functional lookup.

[NOTE] vdw_method rvv10 requires vl_in_h 1 and does not support DFPT or LR-TDDFT forces. LR-TDDFT spectra use the kernel selected by xc_kernel, without the rVV10 response.)";
        item.default_value = "none";
        item.unit = "";
        read_sync_string(input.vdw_method);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_d4_xc");
        item.annotation = "functional name passed to DFT-D4";
        item.category = "vdW correction";
        item.type = "String";
        item.description = R"(Functional name used to load DFT-D4 damping parameters from the DFT-D4 library.
If set to default, ABACUS infers the functional name from dft_functional or pseudopotential metadata.)";
        item.default_value = "default";
        item.unit = "";
        item.set_availability("vdw_method==d4");
        read_sync_string(input.vdw_d4_xc);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_d4_model");
        item.domain.set_choices({"d4", "d4s", "D4", "D4S"});
        item.annotation = "DFT-D4 dispersion model";
        item.category = "vdW correction";
        item.type = "String";
        item.description = R"(DFT-D4 dispersion model used by the external DFT-D4 library.
Available options are:
* d4: standard D4 model
* d4s: smooth D4S model)";
        item.default_value = "d4";
        item.unit = "";
        item.set_availability("vdw_method==d4");
        read_sync_string(input.vdw_d4_model);
        this->add_item(item);
    }
    {
        Input_Item item("rvv10_b");
        item.domain.set_rule("value>0");
        item.annotation = "rVV10 parameter b";
        item.category = "vdW correction";
        item.type = "Real";
        item.description
            = R"(Parameter b of rVV10, which sets the short-range damping. Choose the value published for the intended functional: 6.3 of the original rVV10 (rPW86-PBE), 15.7 for SCAN, 11.95 for r2SCAN.)";
        item.default_value = "6.3";
        item.unit = "";
        item.set_availability("vdw_method==rvv10");
        read_sync_double(input.rvv10_b);
        this->add_item(item);
    }
    {
        Input_Item item("rvv10_c");
        item.domain.set_rule("value>=0");
        item.annotation = "rVV10 parameter C";
        item.category = "vdW correction";
        item.type = "Real";
        item.description = "Parameter C of rVV10, which sets the gradient dependence of the local polarizability; "
                           "0.0093 in the original rVV10 and in the SCAN and r2SCAN parametrizations.";
        item.default_value = "0.0093";
        item.unit = "";
        item.set_availability("vdw_method==rvv10");
        read_sync_double(input.rvv10_c);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_s6");
        item.annotation = "scale parameter of d2/d3_0/d3_bj";
        item.category = "vdW correction";
        item.type = "String";
        item.description = "Scale factor s6, which is used to optimize the interaction energy deviations in van der Waals (vdW) corrected calculations. The recommended values of this parameter are dependent on the chosen vdW correction method and the DFT functional being used. For DFT-D2, the recommended values are 0.75 (PBE), 1.2 (BLYP), 1.05 (B-P86), 1.0 (TPSS), and 1.05 (B3LYP); if not set, will use values of PBE functional by default. For DFT-D3, ABACUS will search in built-in dataset based on the dft_functional setting by default; user set value will overwrite the searched value.";
        item.default_value = "";
        item.unit = "";
        item.set_availability("vdw_method in [d2, d3_0, d3_bj]");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.vdw_s6 == "default")
            {
                if (para.input.vdw_method == "d2")
                {
                    para.input.vdw_s6 = "0.75";
                }
                // else if (para.input.vdw_method == "d3_0" || para.input.vdw_method == "d3_bj")
                // {
                //     para.input.vdw_s6 = "1.0";
                // }
            }
        };
        read_sync_string(input.vdw_s6);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_s8");
        item.annotation = "scale parameter of d3_0/d3_bj";
        item.category = "vdW correction";
        item.type = "String";
        item.description = "Scale factor s8 for D3(0) and D3(BJ). By default, ABACUS will search in built-in dataset based on the dft_functional setting. User set value will overwrite the searched value.";
        item.default_value = "";
        item.unit = "";
        item.set_availability("vdw_method in [d3_0, d3_bj]");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            // if (para.input.vdw_s8 == "default")
            // {
            //     if (para.input.vdw_method == "d3_0")
            //     {
            //         para.input.vdw_s8 = "0.722";
            //     }
            //     else if (para.input.vdw_method == "d3_bj")
            //     {
            //         para.input.vdw_s8 = "0.7875";
            //     }
            // }
        };
        read_sync_string(input.vdw_s8);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_a1");
        item.annotation = "damping parameter of d3_0/d3_bj";
        item.category = "vdW correction";
        item.type = "String";
        item.description = "Damping parameter rs6 for D3(0), or a1 for D3(BJ). If not set, ABACUS loads the s-dftd3 value for dft_functional. A user value overwrites the tabulated value.";
        item.default_value = "";
        item.unit = "";
        item.set_availability("vdw_method in [d3_0, d3_bj]");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            // if (para.input.vdw_a1 == "default")
            // {
            //     if (para.input.vdw_method == "d3_0")
            //     {
            //         para.input.vdw_a1 = "1.217";
            //     }
            //     else if (para.input.vdw_method == "d3_bj")
            //     {
            //         para.input.vdw_a1 = "0.4289";
            //     }
            // }
        };
        read_sync_string(input.vdw_a1);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_a2");
        item.annotation = "damping parameter of d3_0/d3_bj";
        item.category = "vdW correction";
        item.type = "String";
        item.description = "Damping parameter rs8 for D3(0), or a2 for D3(BJ). If not set, ABACUS loads the s-dftd3 value for dft_functional. A user value overwrites the tabulated value.";
        item.default_value = "";
        item.unit = "";
        item.set_availability("vdw_method in [d3_0, d3_bj]");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            // if (para.input.vdw_a2 == "default")
            // {
            //     if (para.input.vdw_method == "d3_0")
            //     {
            //         para.input.vdw_a2 = "1.0";
            //     }
            //     else if (para.input.vdw_method == "d3_bj")
            //     {
            //         para.input.vdw_a2 = "4.4407";
            //     }
            // }
        };
        read_sync_string(input.vdw_a2);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_d");
        item.annotation = "damping parameter of d2";
        item.category = "vdW correction";
        item.type = "Real";
        item.description = "Controls the damping rate of the damping function in the DFT-D2 method.";
        item.default_value = "20";
        item.unit = "";
        item.set_availability("vdw_method==d2");
        read_sync_double(input.vdw_d);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_abc");
        item.annotation = "third-order term?";
        item.category = "vdW correction";
        item.type = "Boolean";
        item.description = R"(Determines whether three-body terms are calculated for DFT-D3 methods.
* True: ABACUS will calculate the three-body term.
* False: The three-body term is not included.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("vdw_method in [d3_0, d3_bj]");
        read_sync_bool(input.vdw_abc);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_c6_file");
        item.annotation = "filename of C6";
        item.category = "vdW correction";
        item.type = "String";
        item.description = R"(Specifies the name of the file containing parameters for each element when using the D2 method. If not set, ABACUS uses the default parameters (Jnm6/mol) stored in the program. To manually set the parameters, provide a file containing the parameters. An example is given by:

H 0.1 Si 9.0

Namely, each line contains the element name and the corresponding parameter.)";
        item.default_value = "default";
        item.unit = "";
        item.set_availability("vdw_method==d2");
        read_sync_string(input.vdw_C6_file);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_c6_unit");
        item.domain.set_choices({"Jnm6/mol", "eVA6"});
        item.annotation = "unit of C6, Jnm6/mol or eVA6";
        item.category = "vdW correction";
        item.type = "String";
        item.description = R"(Specifies the unit of the provided parameters in the D2 method. Available options are:
* Jnm6/mol (J nm^6/mol)
* eVA (eV Angstrom))";
        item.default_value = "Jnm6/mol";
        item.unit = "";
        item.set_availability("vdw_method==d2 and vdw_c6_file!=default");
        read_sync_string(input.vdw_C6_unit);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_r0_file");
        item.annotation = "filename of R0";
        item.category = "vdW correction";
        item.type = "String";
        item.description = R"(Specifies the name of the file containing parameters for each element when using the D2 method. If not set, ABACUS uses the default parameters (Angstrom) stored in the program. To manually set the parameters, provide a file containing the parameters. An example is given by:

Li 1.0 Cl 2.0

Namely, each line contains the element name and the corresponding parameter.)";
        item.default_value = "default";
        item.unit = "";
        item.set_availability("vdw_method==d2");
        read_sync_string(input.vdw_R0_file);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_r0_unit");
        item.domain.set_choices({"A", "Bohr"});
        item.annotation = "unit of R0, A or Bohr";
        item.category = "vdW correction";
        item.type = "String";
        item.description = R"(Specifies the unit for the parameters in the D2 method when manually set by the user. Available options are:
* A (Angstrom)
* Bohr)";
        item.default_value = "A";
        item.unit = "";
        item.set_availability("vdw_method==d2 and vdw_r0_file!=default");
        read_sync_string(input.vdw_R0_unit);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_cutoff_type");
        item.domain.set_choices({"radius", "period"});
        item.domain.add_requirement("vdw_method in [d3_0, d3_bj, d4]", "vdw_cutoff_type==radius");
        item.annotation = "expression model of periodic structure, radius or period";
        item.category = "vdW correction";
        item.type = "String";
        item.description = R"(Determines the method used for specifying the cutoff radius in periodic systems when applying Van der Waals correction. Available options are:
* radius: The supercell is selected within a sphere centered at the origin with a radius defined by vdw_cutoff_radius.
* period: The extent of the D2 supercell is explicitly specified using the vdw_cutoff_period keyword. DFT-D3 and DFT-D4 require radius.)";
        item.default_value = "radius";
        item.unit = "";
        read_sync_string(input.vdw_cutoff_type);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_cutoff_radius");
        item.annotation = "radius cutoff for periodic structure";
        item.category = "vdW correction";
        item.type = "String";
        item.description = "Defines the radius of the cutoff sphere when vdw_cutoff_type is set to radius. The default values depend on the chosen vdw_method.";
        item.default_value = "";
        item.unit = "defined by vdw_radius_unit (default Bohr)";
        item.set_availability("vdw_cutoff_type==radius");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.vdw_cutoff_radius == "default")
            {
                if (para.input.vdw_method == "d2")
                {
                    para.input.vdw_cutoff_radius = "56.6918";
                }
                else if (para.input.vdw_method == "d3_0" || para.input.vdw_method == "d3_bj")
                {
                    // Match the s-dftd3 default two-body real-space cutoff.
                    para.input.vdw_cutoff_radius = "60";
                }
                else if (para.input.vdw_method == "d4")
                {
                    // DFT-D4 uses separate real-space cutoffs internally.
                    // This input controls the two-body cutoff; the wrapper keeps
                    // the three-body cutoff at min(40 Bohr, vdw_cutoff_radius).
                    para.input.vdw_cutoff_radius = "60";
                }
                else
                {
                    para.input.vdw_cutoff_radius = "0";
                }
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (std::stod(para.input.vdw_cutoff_radius) <= 0 && para.input.vdw_method != "none"
                && para.input.vdw_method != "rvv10")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "vdw_cutoff_radius <= 0 is not allowd");
            }
        };
        read_sync_string(input.vdw_cutoff_radius);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_radius_unit");
        item.domain.set_choices({"A", "Bohr"});
        item.annotation = "unit of radius cutoff for periodic structure";
        item.category = "vdW correction";
        item.type = "String";
        item.description = R"(Specify the unit of vdw_cutoff_radius. Available options are:
* A(Angstrom)
* Bohr)";
        item.default_value = "Bohr";
        item.unit = "";
        item.set_availability("vdw_cutoff_type==radius");
        read_sync_string(input.vdw_radius_unit);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_cutoff_width2");
        item.domain.set_rule("value>=0");
        item.annotation = "smooth cutoff width for two-body dispersion";
        item.category = "vdW correction";
        item.type = "Real";
        item.description = R"(Width of the smooth switching region for the two-body pairwise dispersion real-space cutoff.
A value of zero disables smoothing for the two-body contribution.)";
        item.default_value = "0.05";
        item.unit = "Bohr";
        item.set_availability("vdw_method in [d3_0, d3_bj, d4]");
        read_sync_double(input.vdw_cutoff_width2);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_cutoff_width3");
        item.domain.set_rule("value>=0");
        item.annotation = "smooth cutoff width for three-body dispersion";
        item.category = "vdW correction";
        item.type = "Real";
        item.description = R"(Width of the smooth switching region for the three-body Axilrod-Teller-Muto (ATM) dispersion real-space cutoff.
A value of zero disables smoothing for the three-body contribution.)";
        item.default_value = "0.0";
        item.unit = "Bohr";
        item.set_availability("vdw_method in [d3_0, d3_bj, d4]");
        read_sync_double(input.vdw_cutoff_width3);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_cutoff_period");
        item.annotation = "periods of periodic structure";
        item.category = "vdW correction";
        item.type = "Integer Integer Integer";
        item.description = "The three integers supplied here explicitly specify the extent of the supercell in the directions of the three basis lattice vectors.";
        item.default_value = "3 3 3";
        item.unit = "";
        item.set_availability("vdw_cutoff_type==period");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            if (count == 3)
            {
                para.input.vdw_cutoff_period[0] = std::stoi(item.str_values[0]);
                para.input.vdw_cutoff_period[1] = std::stoi(item.str_values[1]);
                para.input.vdw_cutoff_period[2] = std::stoi(item.str_values[2]);
            }
            else
            {
                ModuleBase::WARNING_QUIT("ReadInput", "vdw_cutoff_period should have 3 values");
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.vdw_cutoff_period[0] <= 0 || para.input.vdw_cutoff_period[1] <= 0
                || para.input.vdw_cutoff_period[2] <= 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "vdw_cutoff_period should be positive");
            }
        };
        item.get_final_value = [](Input_Item& item, const Parameter& para) {
            item.final_value << para.input.vdw_cutoff_period[0] << " " << para.input.vdw_cutoff_period[1] << " "
                             << para.input.vdw_cutoff_period[2];
        };
#ifdef __MPI
        bcastfuncs.push_back(
            [](Parameter& para) { Parallel_Common::bcast_int((int*)&para.input.vdw_cutoff_period, 3); });
#endif
        this->add_item(item);
    }
    {
        Input_Item item("vdw_cn_thr");
        item.domain.set_rule("value>0");
        item.annotation = "radius cutoff for cn";
        item.category = "vdW correction";
        item.type = "Real";
        item.description = "The cutoff radius when calculating coordination numbers.";
        item.default_value = "40";
        item.unit = "defined by vdw_cn_thr_unit (default: Bohr)";
        item.set_availability("vdw_method in [d3_0, d3_bj, d4]");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (!item.is_read() && para.input.vdw_method == "d4")
            {
                // DFT-D4 library default for coordination numbers.
                para.input.vdw_cn_thr = 30.0;
            }
        };
        read_sync_double(input.vdw_cn_thr);
        this->add_item(item);
    }
    {
        Input_Item item("vdw_cn_thr_unit");
        item.domain.set_choices({"A", "Bohr"});
        item.annotation = "unit of cn_thr, Bohr or Angstrom";
        item.category = "vdW correction";
        item.type = "String";
        item.description = R"(Unit of the coordination number cutoff (vdw_cn_thr). Available options are:
* A(Angstrom)
* Bohr)";
        item.default_value = "Bohr";
        item.unit = "";
        read_sync_string(input.vdw_cn_thr_unit);
        this->add_item(item);
    }
}
} // namespace ModuleIO
