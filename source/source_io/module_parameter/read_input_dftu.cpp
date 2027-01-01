#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/constants.h"
#include "source_base/tool_quit.h"
#include "source_lcao/module_dftu/dftu_dc_check.h"
#include <iomanip>
#include <limits>
namespace ModuleIO
{
void ReadInput::item_dftu()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    // dft+u
    {
        Input_Item item("dft_plus_u");
        item.annotation = "DFT+U correction method";
        item.category = "DFT+U correction";
        item.type = "Integer";
        item.description = R"(Determines whether to calculate the plus U correction, which is especially important for correlated electrons.
* 1: Calculate plus U correction with radius-adjustable localized projections (with parameter onsite_radius).
* 2: Calculate plus U correction using first zeta of NAOs as projections (this is old method for testing).
* 0: Do not calculate plus U correction.)";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.dft_plus_u);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            bool all_minus1 = true;
            for (int& val: para.input.l_channel)
            {
                if (val != -1)
                {
                    all_minus1 = false;
                    break;
                }
            }
            if (all_minus1)
            {
                if (para.input.dft_plus_u != 0)
                {
                    para.input.dft_plus_u = 0;
                    ModuleBase::WARNING("ReadInput", "No atoms are correlated, DFT+U is closed!!!");
                }
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const Input_para& input = para.input;
            if (input.dft_plus_u != 0)
            {
                if (input.basis_type == "pw" && input.nspin != 4 && input.nspin != 2 && input.nspin != 1)
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "WRONG ARGUMENTS, DFT+U with PW base only supports nspin=1/2/4");
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("dftu_dc");
        item.domain.set_choices({"fll", "amf", "mixed"});
        item.annotation = "double counting for radius-adjustable Full Ueff DFT+U";
        item.category = "DFT+U correction";
        item.type = "String";
        item.default_value = "fll";
        item.unit = "";
        item.description = R"(Double counting: `fll` preserves the legacy path; `amf` and `mixed` opt into a Full-only extension (`dft_plus_u=1`).
Full denotes the existing radius-adjustable localized projection implemented by DFTU_onsite, not an anisotropic U/J functional. hubbard_u is Ueff=U-J.
AMF subtracts Tr(n_sigma)/(2l+1) separately in each spin channel, using the existing projected occupation without additional normalization.
`mixed` uses fixed dftu_alpha: 0 is AMF, 1 is FLL. Both local interaction energy and potential are mixed, not two SCF results.
For nspin=1 the spin-summed occupation is halved and the shell energy doubled, but the potential is not doubled. The band correction is E_corr-ReTr(V*n).
New modes require explicit PBE, CPU double-precision LCAO KS SCF, nspin=1/2, symmetry=0/-1, a single k pool and atomic cold start. Supported solvers are genelpa, elpa, lapack and scalapack_gvx.
SOC, spin constraints, force/stress, restart, EXX, U ramping, Yukawa U, occupation/DMR mixing and matrix/Wannier/QO exports are not supported. These restrictions also apply to mixed endpoints, but not to fll.)";
        read_sync_string(input.dftu_dc);
        this->add_item(item);
    }
    {
        Input_Item item("dftu_alpha");
        item.set_availability("dftu_dc==mixed");
        item.annotation = "fixed FLL weight for mixed Full DFT+U";
        item.category = "DFT+U correction";
        item.type = "Real";
        item.default_value = "explicitly required for mixed; otherwise unused";
        item.unit = "";
        item.description = "Explicit finite weight in [0,1] for dftu_dc=mixed. Zero gives AMF and one gives FLL. Not accepted for other DC modes. This weight is fixed, not determined self-consistently.";
        item.domain.scalar();
        item.domain.set_rule("value>=0 and value<=1");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const std::string& token = item.str_values.at(0);
            para.input.dftu_alpha = DFTU_LCAO::parse_dftu_alpha(token);
        };
        sync_double(input.dftu_alpha);
        item.get_final_value = [](Input_Item& item, const Parameter& para) {
            // Preserve near-endpoint weights when the emitted INPUT is read again.
            item.final_value << std::setprecision(std::numeric_limits<double>::max_digits10)
                             << para.inp.dftu_alpha;
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const bool was_read = item.is_read();
            const std::string error = DFTU_LCAO::dftu_dc_error(para.inp, was_read, para.sys.kpar_lcao);
            if (!error.empty())
            {
                ModuleBase::WARNING_QUIT("ReadInput", error);
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("dft_plus_dmft");
        item.annotation = "true:DFT+DMFT; false: standard DFT calcullation(default)";
        item.category = "DFT+U correction";
        item.type = "Boolean";
        item.description = "Whether to enable DFT+DMFT calculation. True: DFT+DMFT; False: standard DFT calculation.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.dft_plus_dmft);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.basis_type != "lcao" && para.input.dft_plus_dmft)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "DFT+DMFT is only supported for lcao calculation.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("orbital_corr");
        item.annotation = "correlated shell per species (-1: none, 0: s, 1: p, 2: d, 3: f)";
        item.category = "DFT+U correction";
        item.type = "Vector of Integer (n values where n is the number of atomic types)";
        item.description = R"(Selects the Hubbard shell for each atomic species in STRU order.
* -1: Disable the correction for this species.
* 0, 1, 2, 3: Apply the correction to s, p, d, or f, respectively.
The PW onsite projector requires a radial function for the selected shell
and every lower angular momentum. A higher polarization shell is optional.)";
        item.default_value = "-1";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            for (int i = 0; i < count; i++)
            {
                para.input.l_channel.push_back(std::stoi(item.str_values[i]));
            }
        };

        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (!item.is_read())
            {
                return;
            }
            if (para.input.l_channel.size() != para.input.ntype)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "orbital_corr should have the same "
                                         "number of elements as ntype");
            }
            for (const int& val: para.input.l_channel)
            {
                if (val < -1 || val > 3)
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "WRONG ARGUMENTS OF orbital_corr");
                }
            }
        };
        sync_intvec(input.l_channel, para.input.ntype, -1);
        this->add_item(item);
    }
    {
        Input_Item item("hubbard_u");
        item.annotation = "Hubbard Coulomb interaction parameter U(ev)";
        item.category = "DFT+U correction";
        item.type = "Vector of Real (n values where n is the number of atomic types)";
        item.description = R"(Specifies the Hubbard Coulomb interaction parameter U (eV) in plus U correction, which should be specified for each atom unless the Yukawa potential is used.

[NOTE] Note: Since only the simplified scheme by Duradev is implemented, the 'U' here is actually U-effective, which is given by Hubbard U minus Hund J.)";
        item.default_value = "0.0";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            for (int i = 0; i < count; i++)
            {
                para.input.hubbard_u_eV.push_back(std::stod(item.str_values[i]));
                para.sys.hubbard_u.push_back(para.input.hubbard_u_eV[i] / ModuleBase::Ry_to_eV);
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (!item.is_read())
            {
                return;
            }
            if (para.sys.hubbard_u.size() != para.input.ntype)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "hubbard_u should have the same "
                                         "number of elements as ntype");
            }
            for (const double& value: para.sys.hubbard_u)
            {
                if (value < -1.0e-3)
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "WRONG ARGUMENTS OF hubbard_u");
                }
            }
        };
        sync_doublevec(input.hubbard_u_eV, para.input.ntype, 0.0);
        add_doublevec_bcast(sys.hubbard_u, para.input.ntype, 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("yukawa_potential");
        item.annotation = "default: false";
        item.category = "DFT+U correction";
        item.type = "Boolean";
        item.description = R"(Determines whether to use the local screen Coulomb potential method to calculate the values of U and J.
* True: hubbard_u does not need to be specified.
* False: hubbard_u does need to be specified.)";
        item.default_value = "False";
        item.unit = "";
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (!item.is_read()) { return; }
            if (para.inp.yukawa_potential && para.globalv.uramping > 0.0)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "yukawa_potential and uramping cannot be used together. "
                                         "yukawa_potential calculates U directly from charge density every iteration, "
                                         "while uramping gradually increases U from 0. Please set only one of them.");
            }
        };
        read_sync_bool(input.yukawa_potential);
        this->add_item(item);
    }
    {
        Input_Item item("yukawa_lambda");
        item.annotation = "default:0.0";
        item.category = "DFT+U correction";
        item.type = "Real";
        item.description = "The screen length of Yukawa potential. If left to default, the screen length will be calculated as an average of the entire system. It's better to stick to the default setting unless there is a very good reason.";
        item.default_value = "Calculated on the fly.";
        item.unit = "";
        item.set_availability("dft_plus_u in [1, 2] and yukawa_potential==true");
        read_sync_double(input.yukawa_lambda);
        this->add_item(item);
    }
    {
        Input_Item item("uramping");
        item.annotation = "increasing U values during SCF";
        item.category = "DFT+U correction";
        item.type = "Real";
        item.description = "For any positive uramping increment (eV), DFT+U calculations will start SCF with U = 0 eV, namely normal LDA/PBE calculations. Once SCF restarts when drho<mixing_restart, U value will increase by uramping eV. SCF will repeat above calcuations until U values reach target defined in hubbard_u. As for uramping=1.0 eV, the recommendations of mixing_restart is around 5e-4. Positive uramping requires mixing_restart>scf_thr and cannot be combined with yukawa_potential.";
        item.default_value = "-1.0";
        item.unit = "eV";
        item.set_availability("dft_plus_u==1 and mixing_restart>0 and yukawa_potential==false");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.uramping_eV = doublevalue;
            para.sys.uramping = para.input.uramping_eV / ModuleBase::Ry_to_eV;
        };
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            bool all_minus1 = true;
            for (int& val: para.input.l_channel)
            {
                if (val != -1)
                {
                    all_minus1 = false;
                    break;
                }
            }
            if (all_minus1)
            {
                if (para.sys.uramping != 0.0)
                {
                    para.sys.uramping = 0.0;
                    ModuleBase::WARNING("ReadInput", "No atoms are correlated, U-ramping is closed!!!");
                }
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.sys.uramping > 0.0
                && (para.input.dft_plus_u != 1 || para.input.mixing_restart <= para.input.scf_thr))
            {
                ModuleBase::WARNING_QUIT("ReadInput", "uramping requires dft_plus_u=1 and mixing_restart>scf_thr");
            }
            if (para.sys.uramping > 0.0 && para.input.yukawa_potential)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "uramping cannot be combined with yukawa_potential");
            }
        };
        sync_double(input.uramping_eV);
        add_double_bcast(sys.uramping);
        this->add_item(item);
    }
    {
        Input_Item item("init_occ_mat");
        item.annotation = "the mode of occupation-matrix initialization";
        item.category = "DFT+U correction";
        item.type = "Integer";
        item.description = R"(The parameter controls how the DFT+U occupation matrix is initialized.
* 0: No occupation-matrix initialization is performed, and the onsite density matrix will be calculated from wavefunctions in each SCF step.
* 1: The first SCF step will use an initial density matrix read from a file, but for later steps, the onsite density matrix will be updated.
* 2: The same onsite density matrix read from the file will be used throughout the entire calculation.

[NOTE] The occupation-matrix file is read from the directory specified by read_file_dir. The search order is dm_onsite_ini.txt -> occ_mat.txt. Input must use the current compact format written by ABACUS; legacy Atom=/L=/spin= files such as dm_onsite.txt are not supported. The easiest way to obtain a valid file is to run a DFT+U calculation with out_occ_mat=1 (the default); the resulting occ_mat.txt in the OUT.prefix directory (which always holds the occupation matrix of the latest electronic step) can be placed in read_file_dir as-is. When out_freq_ion is positive, separate occ_matg{geom_step}.txt files are also written, one per output ionic step; they may contain several electronic-step sections separated by comment headers.)";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.init_occ_mat);
        this->add_item(item);
    }
    {
        // note: the variable must be named `item` because read_sync_int()
        // refers to it by name inside its macro expansion
        Input_Item item("omc");
        item.annotation = "legacy alias for init_occ_mat";
        item.category = "DFT+U correction";
        item.type = "Integer";
        item.description = "Legacy alias for init_occ_mat with the same meaning. If both omc and "
                           "init_occ_mat are present, init_occ_mat takes precedence.";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.omc);
        this->add_item(item);
    }
    {
        Input_Item item("onsite_radius");
        item.domain.set_rule("value>0");
        item.domain.set_active_when("onsite_radius!=0");
        item.annotation = "cutoff radius of onsite projection orbitals (Bohr)";
        item.category = "DFT+U correction";
        item.type = "Real";
        item.description = R"(Cutoff radius for numerical atomic orbitals used in onsite projections.
* Controls the localized projections for `dft_plus_u=1` and spin constraints (`sc_mag_switch=true`) in PW and LCAO calculations.
* Enables onsite population analysis in ordinary PW calculations when set to a positive value.
* Controls atomic magnetic moment projections for `nspin=4` PW RT-TDDFT with `td_out_mag=onsite`.

When omitted, the value is `3.0` for `dft_plus_u=1`, `sc_mag_switch=true`, or `nspin=4` PW RT-TDDFT with `td_out_mag=onsite`; otherwise it is `0.0`. Explicit values must be positive.

Provide numerical atomic orbital files through `NUMERICAL_ORBITAL` in `STRU`, with their directory specified by `orbital_dir`. Projected magnetic moments depend on the chosen orbitals and radius.)";
        item.default_value = "`3.0` for `dft_plus_u=1`, `sc_mag_switch=true`, or `nspin=4` PW RT-TDDFT with `td_out_mag=onsite`; `0.0` otherwise";
        item.unit = "Bohr";
        item.set_availability("basis_type in [pw, lcao]");
        read_sync_double(input.onsite_radius);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (!item.is_read())
            {
                const bool rt_onsite = para.inp.basis_type == "pw" && para.inp.esolver_type == "tddft"
                                       && para.inp.nspin == 4 && para.inp.td_out_mag == "onsite";
                const bool use_onsite = para.inp.dft_plus_u == 1 || para.inp.sc_mag_switch || rt_onsite;
                para.input.onsite_radius = use_onsite ? 3.0 : 0.0;
            }
        };
        this->add_item(item);
    }
}
} // namespace ModuleIO
