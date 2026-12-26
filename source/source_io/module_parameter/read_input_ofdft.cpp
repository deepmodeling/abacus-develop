
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"
namespace ModuleIO
{
void ReadInput::item_ofdft()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("of_kinetic");
        item.add_requirement("of_kinetic!=wt", "of_read_kernel==false");
        item.annotation = "kinetic energy functional, such as tf, vw, wt";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "String";
        item.description = R"(Kinetic energy functional type:
* tf: Thomas-Fermi (TF) functional
* vw: von Weizsacker (vW) functional
* tf+: TF + vW functional
* wt: Wang-Teter (WT) functional
* ext-wt: Extended Wang-Teter functional
* xwm: XWM functional
* lkt: Luo-Karasiev-Trickey (LKT) functional
* ml: Machine learning KEDF
* mpn: MPN KEDF (automatically sets ml parameters)
* cpn5: CPN5 KEDF (automatically sets ml parameters))";
        item.default_value = "wt";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.check_value = [](const Input_Item& item, const Parameter& para) {
#ifndef __MLALGO
            if (para.input.of_kinetic == "ml" || para.input.of_kinetic == "mpn" || para.input.of_kinetic == "cpn5")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "Error: ML KEDF requires ENABLE_MLALGO option.\n "
                                                      "Please enable ENABLE_MLALGO during compilation to use this feature.");
            }
#endif
            if (para.input.of_kinetic != "tf" && para.input.of_kinetic != "vw" && para.input.of_kinetic != "wt"
                && para.input.of_kinetic != "ext-wt"
                && para.input.of_kinetic != "xwm" && para.input.of_kinetic != "lkt" && para.input.of_kinetic != "tf+" 
                && para.input.of_kinetic != "ml" && para.input.of_kinetic != "mpn" && para.input.of_kinetic != "cpn5")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "of_kinetic must be tf, vw, tf+, wt, ext-wt, xwm, lkt, ml, mpn, or cpn5");
            }
        };
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            // Set the default parameters for MPN or CPN5 KEDF
            if (para.input.of_kinetic == "mpn")
            {
                para.input.of_kinetic = "ml";

                para.input.of_ml_feg = 3;
                para.input.of_ml_nkernel = 1;
                para.input.of_ml_kernel = {1};
                para.input.of_ml_kernel_scaling = {1.0};
                para.input.of_ml_yukawa_alpha = {1.0};
                para.input.of_ml_gamma = false;
                para.input.of_ml_p = false;
                para.input.of_ml_q = false;
                para.input.of_ml_tanhp = true;
                para.input.of_ml_tanhq = false;
                para.input.of_ml_chi_p = 0.2;
                para.input.of_ml_chi_q = 0.1;
                para.input.of_ml_gammanl = {0};
                para.input.of_ml_pnl = {0};
                para.input.of_ml_qnl = {0};
                para.input.of_ml_xi = {0};
                para.input.of_ml_tanhxi = {1};
                para.input.of_ml_tanhxi_nl = {1};
                para.input.of_ml_tanh_pnl = {0};
                para.input.of_ml_tanh_qnl = {0};
                para.input.of_ml_tanhp_nl = {1};
                para.input.of_ml_tanhq_nl = {0};
                para.input.of_ml_chi_xi = {1.0};
                para.input.of_ml_chi_pnl = {0.2};
                para.input.of_ml_chi_qnl = {0.1};
            }

            if (para.input.of_kinetic == "cpn5")
            {
                para.input.of_kinetic = "ml";

                para.input.of_ml_feg = 3;
                para.input.of_ml_nkernel = 5;
                para.input.of_ml_kernel = {1, 1, 1, 1, 1};
                para.input.of_ml_kernel_scaling = {2.0, 1.5, 1.0, 0.75, 0.5};
                para.input.of_ml_yukawa_alpha = {1.0, 1.0, 1.0, 1.0, 1.0};
                para.input.of_ml_gamma = false;
                para.input.of_ml_p = false;
                para.input.of_ml_q = false;
                para.input.of_ml_tanhp = true;
                para.input.of_ml_tanhq = false;
                para.input.of_ml_chi_p = 0.2;
                para.input.of_ml_chi_q = 0.1;
                para.input.of_ml_gammanl = {0, 0, 0, 0, 0};
                para.input.of_ml_pnl = {0, 0, 0, 0, 0};
                para.input.of_ml_qnl = {0, 0, 0, 0, 0};
                para.input.of_ml_xi = {0, 0, 0, 0, 0};
                para.input.of_ml_tanhxi = {1, 1, 1, 1, 1};
                para.input.of_ml_tanhxi_nl = {1, 1, 1, 1, 1};
                para.input.of_ml_tanh_pnl = {0, 0, 0, 0, 0};
                para.input.of_ml_tanh_qnl = {0, 0, 0, 0, 0};
                para.input.of_ml_tanhp_nl = {1, 1, 1, 1, 1};
                para.input.of_ml_tanhq_nl = {0, 0, 0, 0, 0};
                para.input.of_ml_chi_xi = {0.6, 0.8, 1.0, 1.5, 3.0};
                para.input.of_ml_chi_pnl = {0.2, 0.2, 0.2, 0.2, 0.2};
                para.input.of_ml_chi_qnl = {0.1, 0.1, 0.1, 0.1, 0.1};
            }
        };
        read_sync_string(input.of_kinetic);
        this->add_item(item);
    }
    {
        Input_Item item("of_method");
        item.annotation = "optimization method used in OFDFT, including cg1, "
                          "cg2, tn (default)";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "String";
        item.description = R"(The optimization method used in OFDFT.
* cg1: Polak-Ribiere. Standard CG algorithm.
* cg2: Hager-Zhang (generally faster than cg1).
* tn: Truncated Newton algorithm.)";
        item.default_value = "tn";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        read_sync_string(input.of_method);
        this->add_item(item);
    }
    {
        Input_Item item("of_conv");
        item.annotation = "the convergence criterion, potential, energy (default), or both";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "String";
        item.description = R"(Criterion used to check the convergence of OFDFT.
* energy: Total energy changes less than of_tole.
* potential: The norm of potential is less than of_tolp.
* both: Both energy and potential must satisfy the convergence criterion.)";
        item.default_value = "energy";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        read_sync_string(input.of_conv);
        this->add_item(item);
    }
    {
        Input_Item item("of_tole");
        item.annotation = "tolerance of the energy change (in Ry) for "
                          "determining the convergence, default=2e-6 Ry";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Real";
        item.description = "Tolerance of the energy change for determining the convergence.";
        item.default_value = "2e-6";
        item.unit = "Ry";
        item.set_availability("esolver_type==ofdft");
        read_sync_double(input.of_tole);
        this->add_item(item);
    }
    {
        Input_Item item("of_tolp");
        item.annotation = "tolerance of potential for determining the "
                          "convergence, default=1e-5 in a.u.";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Real";
        item.description = "Tolerance of potential for determining the convergence.";
        item.default_value = "1e-5";
        item.unit = "Ry";
        item.set_availability("esolver_type==ofdft");
        read_sync_double(input.of_tolp);
        this->add_item(item);
    }
    {
        Input_Item item("of_tf_weight");
        item.annotation = "weight of TF KEDF";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Real";
        item.description = "Weight of TF KEDF (kinetic energy density functional).";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft and of_kinetic in [tf, tf+, wt, ext-wt, xwm]");
        read_sync_double(input.of_tf_weight);
        this->add_item(item);
    }
    {
        Input_Item item("of_vw_weight");
        item.annotation = "weight of vW KEDF";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Real";
        item.description = "Weight of vW KEDF (kinetic energy density functional).";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft and of_kinetic in [vw, tf+, wt, ext-wt, lkt, xwm]");
        read_sync_double(input.of_vw_weight);
        this->add_item(item);
    }
    {
        Input_Item item("of_wt_alpha");
        item.annotation = "parameter alpha of WT KEDF";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Real";
        item.description = "Parameter alpha of WT KEDF (kinetic energy density functional).";
        item.default_value = "";
        item.unit = "";
        item.set_availability("esolver_type==ofdft and of_kinetic in [wt, ext-wt]");
        read_sync_double(input.of_wt_alpha);
        this->add_item(item);
    }
    {
        Input_Item item("of_wt_beta");
        item.annotation = "parameter beta of WT KEDF";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Real";
        item.description = "Parameter beta of WT KEDF (kinetic energy density functional).";
        item.default_value = "";
        item.unit = "";
        item.set_availability("esolver_type==ofdft and of_kinetic in [wt, ext-wt]");
        read_sync_double(input.of_wt_beta);
        this->add_item(item);
    }
    {
        Input_Item item("of_extwt_kappa");
        item.annotation = "parameter kappa of EXT-WT KEDF";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Real";
        item.description = "Parameter kappa for EXT-WT KEDF.";
        item.default_value = "1.0 / (2.0 * std::pow(4./3., 1./3.) - 1.0)";
        item.unit = "";
        item.set_availability("esolver_type==ofdft and of_kinetic==ext-wt");
        read_sync_double(input.of_extwt_kappa);
        this->add_item(item);
    }
    {
        Input_Item item("of_wt_rho0");
        item.add_requirement("of_wt_rho0!=0", "of_hold_rho0==true");
        item.annotation = "the average density of system, used in WT KEDF, in Bohr^-3";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Real";
        item.description = "The average density of system.";
        item.default_value = "0.0";
        item.unit = "Bohr^-3";
        item.set_availability("esolver_type==ofdft and of_kinetic==wt");
        read_sync_double(input.of_wt_rho0);
        this->add_item(item);
    }
    {
        Input_Item item("of_hold_rho0");
        item.annotation = "If set to 1, the rho0 will be fixed even if the "
                          "volume of system has changed, it will be "
                          "set to 1 automaticly if of_wt_rho0 is not zero";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Boolean";
        item.description = R"(Whether to fix the average density rho0.
* True: rho0 will be fixed even if the volume of system has changed, it will be set to True automatically if of_wt_rho0 is not zero.
* False: rho0 will change if volume of system has changed.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==ofdft and of_kinetic==wt");
        read_sync_bool(input.of_hold_rho0);
        this->add_item(item);
    }
    {
        Input_Item item("of_lkt_a");
        item.annotation = "parameter a of LKT KEDF";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Real";
        item.description = "Parameter a of LKT KEDF (kinetic energy density functional).";
        item.default_value = "1.3";
        item.unit = "";
        item.set_availability("esolver_type==ofdft and of_kinetic==lkt");
        read_sync_double(input.of_lkt_a);
        this->add_item(item);
    }
    {
        Input_Item item("of_xwm_rho_ref");
        item.annotation = "The reference density of XWM KEDF";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Real";
        item.description = "Reference charge density for XWM kinetic energy functional. If set to 0, the program will use average charge density.";
        item.default_value = "0.0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft and of_kinetic==xwm");
        read_sync_double(input.of_xwm_rho_ref);
        this->add_item(item);
    }
    {
        Input_Item item("of_xwm_kappa");
        item.annotation = "The parameter kappa of XWM KEDF";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Real";
        item.description = "Parameter for XWM kinetic energy functional. See PHYSICAL REVIEW B 100, 205132 (2019) for optimal values.";
        item.default_value = "0.0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft and of_kinetic==xwm");
        read_sync_double(input.of_xwm_kappa);
        this->add_item(item);
    }
    {
        Input_Item item("of_read_kernel");
        item.annotation = "If set to 1, the kernel of WT KEDF will be filled "
                          "from file of_kernel_file, not from "
                          "formula. Only usable for WT KEDF";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Boolean";
        item.description = R"(Whether to read in the kernel file.
* True: The kernel of WT KEDF (kinetic energy density functional) will be filled from the file specified by of_kernel_file.
* False: The kernel of WT KEDF (kinetic energy density functional) will be filled from formula.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==ofdft and of_kinetic==wt");
        read_sync_bool(input.of_read_kernel);
        this->add_item(item);
    }
    {
        Input_Item item("of_kernel_file");
        item.annotation = "The name of WT kernel file.";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "String";
        item.description = "The name of WT kernel file.";
        item.default_value = "WTkernel.txt";
        item.unit = "";
        item.set_availability("esolver_type==ofdft and of_kinetic==wt and of_read_kernel==true");
        read_sync_string(input.of_kernel_file);
        this->add_item(item);
    }
    {
        Input_Item item("of_full_pw");
        item.add_choice_requirement({"false"}, "of_full_pw_dim==0");
        item.annotation = "If set to 1, ecut will be ignored when collect "
                          "planewaves, so that all planewaves will be used";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Boolean";
        item.description = R"(Whether to use full planewaves.
* True: Ecut will be ignored while collecting planewaves, so that all planewaves will be used in FFT.
* False: Only use the planewaves inside ecut, the same as KSDFT.)";
        item.default_value = "True";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        read_sync_bool(input.of_full_pw);
        this->add_item(item);
    }
    {
        Input_Item item("of_full_pw_dim");
        item.annotation = "If of_full_pw = true, dimention of FFT is "
                          "testricted to be (0) either odd or even; (1) odd "
                          "only; (2) even only";
        item.category = "OFDFT: orbital free density functional theory";
        item.type = "Integer";
        item.description = R"(Specify the parity of FFT dimensions.
* 0: either odd or even.
* 1: odd only.
* 2: even only.

Note: Even dimensions may cause slight errors in FFT. It should be ignorable in ofdft calculation, but it may make Cardinal B-spline interpolation unstable, so please set of_full_pw_dim = 1 if nbspline != -1.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft and of_full_pw==true");
        read_sync_int(input.of_full_pw_dim);
        this->add_item(item);
    }
    this->item_ofdft_ml();
}

void ReadInput::item_tdofdft()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    // TD-OFDFT
    {
        Input_Item item("of_cd");
        item.annotation = "add CD Potential or not";
        item.category = "TDOFDFT: time dependent orbital free density functional theory";
        item.type = "Boolean";
        item.description = R"(Added the current dependent(CD) potential. (https://doi.org/10.1103/PhysRevB.98.144302)
* True: Added the CD potential.
* False: Not added the CD potential.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==tdofdft");
        read_sync_bool(input.of_cd);
        this->add_item(item);
    }
    {
        Input_Item item("of_mcd_alpha");
        item.annotation = "parameter of modified CD Potential";
        item.category = "TDOFDFT: time dependent orbital free density functional theory";
        item.type = "Real";
        item.description = "The value of the parameter alpha in modified CD potential method. mCDPotential=alpha*CDPotential (proposed in paper PhysRevB.98.144302)";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("esolver_type==tdofdft");
        read_sync_double(input.of_mCD_alpha);
        this->add_item(item);
    }
}
} // namespace ModuleIO
