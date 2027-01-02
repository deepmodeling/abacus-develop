#include "source_base/formatter.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"

namespace ModuleIO
{
void ReadInput::item_elec_stru_mix()
{
    {
        Input_Item item("smearing_method");
        item.annotation = "type of smearing_method: gauss; fd; fixed; mp; mp2; mv";
        item.category = "Electronic structure";
        item.type = "String";
        item.description = R"(It indicates which occupation and smearing method is used in the calculation.
* fixed: fixed occupations (available for non-coductors only)
* gauss or gaussian: Gaussian smearing method.
* mp: methfessel-paxton smearing method; recommended for metals.
* mp2: 2-nd methfessel-paxton smearing method; recommended for metals.
* mv or cold: marzari-vanderbilt smearing method.
* fd: Fermi-Dirac smearing method: and smearing_sigma below is the temperature (in Ry).)";
        item.default_value = "gauss";
        item.unit = "";
        read_sync_string(input.smearing_method);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const std::vector<std::string> methods = {"gauss", "gaussian",
                                                      "fd", "fermi-dirac",
                                                      "fixed",
                                                      "mp", "mp2", "mp3"
                                                      "marzari-vanderbilt", "cold", "mv"};
            if (std::find(methods.begin(), methods.end(), para.input.smearing_method) == methods.end())
            {
                const std::string warningstr = nofound_str(methods, "smearing_method");
                ModuleBase::WARNING_QUIT("ReadInput", warningstr);
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("smearing_sigma");
        item.annotation = "energy range for smearing";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = "Energy range for smearing.";
        item.default_value = "0.015";
        item.unit = "Ry";
        read_sync_double(input.smearing_sigma);
        this->add_item(item);
    }
    {
        // Energy range for smearing,
        //`smearing_sigma` = 1/2 *kB* `smearing_sigma_temp`.
        // NOTE: Use 'item' as the variable name for automatic documentation generation.
        Input_Item item("smearing_sigma_temp");
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = "Energy range for smearing, smearing_sigma = 1/2 kB smearing_sigma_temp.";
        item.default_value = "2 * smearing_sigma / kB.";
        item.unit = "K";
        item.read_value
            = [](const Input_Item& item, Parameter& para) { para.input.smearing_sigma = 3.166815e-6 * doublevalue; };
        // only to set smearing_sigma, so no need to write to output INPUT file
        // or bcast.
        this->add_item(item);
    }
    {
        Input_Item item("mixing_type");
        item.annotation = "plain; pulay; broyden";
        item.category = "Electronic structure";
        item.type = "String";
        item.description = R"(Charge mixing methods.
* plain: Just simple mixing.
* pulay: Standard Pulay method. P. Pulay Chemical Physics Letters, (1980)
* broyden: Simplified modified Broyden method. D.D. Johnson Physical Review B (1988)

In general, the convergence of the Broyden method is slightly faster than that of the Pulay method.)";
        item.default_value = "broyden";
        item.unit = "";
        read_sync_string(input.mixing_mode);
        this->add_item(item);
    }
    {
        Input_Item item("mixing_beta");
        item.domain.set_rule("value>=0");
        item.annotation = "mixing parameter: 0 means no new charge";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = R"(In general, the formula of charge mixing can be written as rho_new = rho_old + mixing_beta * drho, where rho_new represents the new charge density after charge mixing, rho_old represents the charge density in previous step, drho is obtained through various mixing methods, and mixing_beta is set by this parameter. A lower value of 'mixing_beta' results in less influence of drho on rho_new, making the self-consistent field (SCF) calculation more stable. However, it may require more steps to achieve convergence. We recommend the following options:
* 0.8: nspin=1
* 0.4: nspin=2 and nspin=4
* 0: keep charge density unchanged, usually used for restarting with init_chg=file or testing.
* 0.1 or less: if convergence of SCF calculation is difficult to reach, please try 0 < mixing_beta < 0.1.
A progressive tuning strategy might help, for example, 0.4 -> 0.1 -> 0.025.

Note: For low-dimensional large systems, the setup of mixing_beta=0.1, mixing_ndim=20, and mixing_gg0=1.0 usually works well.

For spin-polarized calculations (nspin=2 or nspin=4) that are difficult to converge, try reducing both mixing_beta and mixing_beta_mag simultaneously, e.g., mixing_beta=0.1 and mixing_beta_mag=0.1 or lower.)";
        item.default_value = "0.8 for nspin=1, 0.4 for nspin=2 and nspin=4.";
        item.unit = "";
        read_sync_double(input.mixing_beta);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.mixing_beta < 0.0)
            {
                if (para.input.nspin == 1)
                {
                    para.input.mixing_beta = 0.8;
                }
                else if (para.input.nspin == 2)
                {
                    para.input.mixing_beta = 0.4;
                }
                else if (para.input.nspin == 4) // I will add this
                {
                    para.input.mixing_beta = 0.4;
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("mixing_beta_mag");
        item.domain.set_rule("value>=0");
        item.domain.set_active_when("nspin in [2, 4]");
        item.annotation = "mixing parameter for magnetic density";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = R"(Mixing parameter of magnetic density.

An explicit nonnegative value is preserved even when mixing_beta is omitted.

If SCF convergence is difficult with spin polarization (nspin=2 or nspin=4), try reducing both mixing_beta and mixing_beta_mag simultaneously, e.g., mixing_beta=0.1 and mixing_beta_mag=0.1 or lower.)";

        item.default_value = "4*mixing_beta, but the maximum value is 1.6.";
        item.unit = "";
        read_sync_double(input.mixing_beta_mag);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.mixing_beta_mag < 0.0)
            {
                if (para.input.nspin == 2 || para.input.nspin == 4)
                {
                    if (para.input.mixing_beta <= 0.4)
                    {
                        para.input.mixing_beta_mag = 4 * para.input.mixing_beta;
                    }
                    else
                    {
                        para.input.mixing_beta_mag = 1.6; // 1.6 can be discussed
                    }
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("mixing_ndim");
        item.annotation = "mixing dimension in pulay or broyden";
        item.category = "Electronic structure";
        item.type = "Integer";
        item.description = R"(It indicates the mixing dimensions in Pulay or Broyden. Pulay and Broyden method use the density from previous mixing_ndim steps and do a charge mixing based on this density.

For systems that are difficult to converge, one could try increasing the value of 'mixing_ndim' to enhance the stability of the self-consistent field (SCF) calculation.)";
        const InputValue default_mixing_ndim(8);
        item.default_rule = InputDefault(InputStage::Numerical, default_mixing_ndim);
        item.unit = "";
        read_sync_int(input.mixing_ndim);
        this->add_item(item);
    }
    {
        Input_Item item("mixing_restart");
        item.annotation = "threshold to restart mixing during SCF";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = "If the density difference between input and output drho is smaller than mixing_restart, SCF will restart at next step which means SCF will restart by using output charge density from perivos iteration as input charge density directly, and start a new mixing. Notice that mixing_restart will only take effect once in one SCF.";
        item.default_value = "0";
        item.unit = "";
        read_sync_double(input.mixing_restart);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.sc_mag_switch == 1)
            {// for DeltaSpin calculation, the mixing_restart should be same as sc_scf_thr
                if(para.input.sc_scf_thr != 10.0)
                {
                    para.input.mixing_restart = para.input.sc_scf_thr;
                }
                else
                {// no mixing_restart until oscillation happen in PW base
                    para.input.mixing_restart = para.input.scf_thr / 10.0;
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("mixing_dmr");
        item.annotation = "whether to mix real-space density matrix";
        item.category = "Electronic structure";
        item.type = "Boolean";
        item.description = "At n-th iteration which is calculated by drho<mixing_restart, SCF will start a mixing for real-space density matrix by using the same coefficiences as the mixing of charge density. Requires LCAO and scf_thr_type=2; cannot be combined with mixing_dftu.";
        item.default_value = "false";
        item.unit = "";
        item.set_availability("basis_type==lcao and scf_thr_type==2 and mixing_restart>0");
        read_sync_bool(input.mixing_dmr);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.mixing_dmr
                && (para.input.basis_type != "lcao" || para.input.mixing_restart <= 0.0
                    || para.input.scf_thr_type != 2))
            {
                ModuleBase::WARNING_QUIT("ReadInput", "mixing_dmr requires LCAO, scf_thr_type=2 and mixing_restart>0");
            }
            if (para.input.mixing_dmr && para.input.mixing_dftu)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "Simultaneous mixing_dmr and mixing_dftu is not supported");
            }
            if (para.input.mixing_dmr && para.input.dft_plus_u == 1
                && para.input.basis_type == "lcao" && para.input.symmetry == "1")
            {
                const std::string message
                    = "LCAO onsite DFT+U with mixing_dmr=true and symmetry=1 may bypass the mixed DMR "
                      "when constructing the Hubbard potential. Use symmetry=0 until this is fixed "
                      "(https://github.com/deepmodeling/abacus-develop/issues/8488).";
                std::cout << "WARNING: " << message << std::endl;
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("mixing_gg0");
        item.annotation = "mixing parameter in kerker";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = R"(Controls the Kerker preconditioner for charge-density mixing.
* >0: Enables Kerker scaling to suppress long-wavelength (small-G) charge-density fluctuations. Setting mixing_gg0 = 1.0 is normally a good starting point. This setting has no effect when mixing_beta <= 0.1 because the charge-density Kerker preconditioner is bypassed.
* 0: No Kerker scaling is performed.

For systems that are difficult to converge, particularly metallic systems, enabling Kerker scaling may aid in achieving convergence.)";
        item.default_value = "1.0";
        item.unit = "";
        read_sync_double(input.mixing_gg0);
        this->add_item(item);
    }
    {
        Input_Item item("mixing_gg0_mag");
        item.annotation = "mixing parameter in kerker";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = R"(Controls the Kerker preconditioner for magnetic-density mixing. It is disabled by default and is generally only recommended for systems whose magnetic density is difficult to converge.

An explicit value is preserved even when mixing_beta is omitted.

The magnetic-density Kerker preconditioner is bypassed when mixing_beta_mag <= 0.1, so mixing_gg0_mag has no effect in that regime. It is also unavailable when the charge-density Kerker preconditioner itself is bypassed.)";
        item.default_value = "0.0";
        item.unit = "";
        read_sync_double(input.mixing_gg0_mag);
        this->add_item(item);
    }
    {
        Input_Item item("mixing_gg0_min");
        item.annotation = "the minimum kerker coefficient";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = R"(Sets the lower bound used by the Kerker filter. The lower bound is evaluated as mixing_gg0_min / mixing_beta for charge-density mixing and mixing_gg0_min / mixing_beta_mag for magnetic-density mixing.

In the current implementation, the automatic bypass thresholds are fixed independently of mixing_gg0_min: charge-density Kerker is bypassed when mixing_beta <= 0.1, and magnetic-density Kerker is bypassed when mixing_beta_mag <= 0.1. Changing mixing_gg0_min does not change these thresholds or re-enable Kerker.)";
        item.default_value = "0.1";
        item.unit = "";
        read_sync_double(input.mixing_gg0_min);
        this->add_item(item);
    }
    {
        Input_Item item("mixing_angle");
        item.annotation = "angle mixing parameter for non-colinear calculations";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = R"(Normal broyden mixing can give the converged result for a given magnetic configuration. If one is not interested in the energies of a given magnetic configuration but wants to determine the ground state by relaxing the magnetic moments' directions, one cannot rely on the standard Broyden mixing algorithm. To enhance the ability to find correct magnetic configuration for non-colinear calculations, ABACUS implements a promising mixing method proposed by J. Phys. Soc. Jpn. 82 (2013) 114706. Here, mixing_angle is the angle mixing parameter. In fact, only mixing_angle=1.0 is implemented currently.
* <=0: Normal broyden mixing
* >0: Angle mixing for the modulus with mixing_angle=1.0)";
        item.default_value = "-10.0";
        item.unit = "";
        item.set_availability("nspin==4");
        read_sync_double(input.mixing_angle);
        this->add_item(item);
    }
    {
        Input_Item item("mixing_tau");
        item.annotation = "whether to mix tau in mGGA calculation";
        item.category = "Electronic structure";
        item.type = "Boolean";
        item.description = R"(Whether to mix the kinetic energy density.
* True: The kinetic energy density will also be mixed. It seems for general cases, SCF converges fine even without this mixing. However, if there is difficulty in converging SCF for meta-GGA, it might be helpful to turn this on.
* False: The kinetic energy density will not be mixed.

This setting takes effect only when the selected exchange-correlation functional uses the kinetic energy density, such as TB09 or a meta-GGA functional.)";
        item.default_value = "True for TB09 SCF, False otherwise.";
        item.unit = "";
        read_sync_bool(input.mixing_tau);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (!item.is_read() && para.input.calculation == "scf" &&
                FmtCore::upper(para.input.dft_functional) == "TB09")
            {
                para.input.mixing_tau = true;
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("mixing_dftu");
        item.annotation = "whether to mix occ_mat in DFT+U calculation";
        item.category = "Electronic structure";
        item.type = "Boolean";
        item.description = R"(Whether to mix the occupation matrices.
* True: Mix the occupation matrices before building the Hubbard potential. LCAO uses linear mixing with mixing_beta; PW reuses the charge-mixing coefficients. Cannot be combined with mixing_dmr.
* False: The occupation matrices will not be mixed.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("dft_plus_u==1");
        read_sync_bool(input.mixing_dftu);
        this->add_item(item);
    }
    {
        Input_Item item("gamma_only");
        item.annotation = "Only for localized orbitals set and gamma point. If "
                          "set to 1, a fast algorithm is used";
        item.category = "Electronic structure";
        item.type = "Boolean";
        item.description = R"(Whether to use gamma_only algorithm.
* 0: more than one k-point is used and the ABACUS is slower compared to the gamma only algorithm.
* 1: ABACUS uses gamma only, the algorithm is faster and you don't need to specify the k-points file.

Note: If gamma_only is set to 1, the KPT file will be overwritten. So make sure to turn off gamma_only for multi-k calculations.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.gamma_only);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.basis_type == "pw" && para.input.gamma_only)
            {
                para.input.gamma_only = false;
                GlobalV::ofs_warning << " WARNING : gamma_only has not been implemented for pw yet" << std::endl;
                GlobalV::ofs_warning << "gamma_only is not supported in the pw model" << std::endl;
                GlobalV::ofs_warning << " the INPUT parameter gamma_only has been reset to 0" << std::endl;
                GlobalV::ofs_warning << " and a new KPT is generated with gamma point as the only k point"<< std::endl;
                GlobalV::ofs_warning << " Auto generating k-points file: " << para.input.kpoint_file << std::endl;
                std::ofstream ofs(para.input.kpoint_file.c_str());
                ofs << "K_POINTS" << std::endl;
                ofs << "0" << std::endl;
                ofs << "Gamma" << std::endl;
                ofs << "1 1 1 0 0 0" << std::endl;
                ofs.close();
            }
            if (para.input.basis_type == "lcao" && para.input.gamma_only)
            {
                if (para.input.nspin == 4)
                {
                    ModuleBase::WARNING_QUIT("NOTICE", "nspin=4 (soc or noncollinear-spin) does not support gamma\n only calculation");
                }
            }
        };
        this->add_item(item);
    }
}
} // namespace ModuleIO
