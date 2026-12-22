#include "source_base/formatter.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"
namespace ModuleIO
{
void ReadInput::item_output_basic()
{
    {
        Input_Item item("out_freq_ion");
        item.annotation = "print information every few ionic steps";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Controls the output interval in ionic steps. When set to a positive integer, information such as charge density, local potential, electrostatic potential, Hamiltonian matrix, overlap matrix, density matrix, and Mulliken population analysis is printed every n ionic steps. In MD, periodic structure frames are controlled by the optional second value of out_stru."
                          "\n\nThis parameter only controls how often a write happens, not how many files are kept: with out_app_flag = 0 each write overwrites the same fixed filename, with out_app_flag = 1 records are appended to one fixed filename, and with out_app_flag = 2 each written step gets its own g{step} file."
                          "\n\nIn molecular dynamics calculations, out_freq_ion does not control periodic structure frames. The optional second value of out_stru sets that cadence (default 1). MD writes STRU_FINAL or STRU_FINAL.cif when out_stru is positive. Checkpoints STRU_restart and Restart_md.txt follow md_restartfreq independently."
                          "\n\nFor DFT+U calculations with out_occ_mat = 1, a separate occupation-matrix file occ_matg{geom_step}.txt is created for every output ionic step. The converged (or final, if not converged) electronic step is always recorded in that file; when out_freq_elec is set smaller than scf_nmax, additional electronic steps are appended as separate sections, each labelled only with the electronic-step number."
                          "\n\nIn RT-TDDFT calculations, this parameter counts completed electronic evolution steps (`STEP OF ELECTRON EVOLVE`) instead, because one ionic step contains `estep_per_md` electronic steps. To write once per ionic step, set it to `estep_per_md`.";
        item.default_value = "0";
        item.unit = "";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.out_freq_ion <= 0)
            {
                para.input.out_freq_ion = 0; // 0 means no output of info
            }
        };
        read_sync_int(input.out_freq_ion);
        this->add_item(item);
    }
    {
        Input_Item item("out_freq_td");
        item.set_availability("esolver_type==tddft");
        item.annotation = "deprecated alias for out_freq_ion in RT-TDDFT";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = "Deprecated alias for out_freq_ion in RT-TDDFT calculations. It counted completed electronic evolution steps and is now mapped to out_freq_ion when out_freq_ion is not set explicitly. If both parameters are present, out_freq_ion takes precedence."
                          "\n\n[NOTE] This parameter is ignored outside RT-TDDFT mode (`esolver_type = tddft`).";
        item.default_value = "0";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.out_freq_td_compat = std::stoi(item.str_values[0]);
        };
        add_int_bcast(input.out_freq_td_compat);
        this->add_item(item);
    }
    {
        Input_Item item("out_freq_elec");
        item.annotation = "print information every few electronic steps";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Output the charge density (only binary format, controlled by out_chg), wavefunction (controlled by out_wfc_pw) per out_freq_elec electronic iterations. Note that they are always output when converged or reach the maximum iterations scf_nmax."
                          "\n\nIn DFT+U calculations with out_freq_ion > 0 and out_occ_mat = 1, this parameter also selects the electronic iterations recorded as separate sections inside occ_matg{geom_step}.txt (the converged or final electronic step is recorded regardless of this parameter).";
        item.default_value = "scf_nmax";
        item.unit = "";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.out_freq_elec <= 0)
            {
                para.input.out_freq_elec = para.input.scf_nmax;
            }
        };
        read_sync_int(input.out_freq_elec);
        this->add_item(item);
    }
    {
        Input_Item item("out_chg");
        item.annotation = "> 0 output charge density for selected electron steps"
                          ", second parameter controls the precision, default is 3.";
        item.category = "Output information";
        item.type = R"(Integer \[Integer\](optional))";
                item.description = R"(The first integer controls whether to output the charge density on real space grids:
    - 1: Output the charge density (in Bohr^-3) on real space grids into the density files in the folder `OUT.${suffix}`. The files are named as:
        - nspin = 1: `chg.cube`;
        - nspin = 2: `chgs1.cube`, and `chgs2.cube`;
        - nspin = 4: `chgs1.cube`, `chgs2.cube`, `chgs3.cube`, and `chgs4.cube`;
        - When using the Meta-GGA functional, additional files containing the kinetic energy density are also output:
            - nspin = 1: `tau.cube`;
            - nspin = 2: `taus1.cube`, and `taus2.cube`;
            - nspin = 4: `taus1.cube`, `taus2.cube`, `taus3.cube`, and `taus4.cube`;
    - 2: On top of 1, also output the initial charge density files. The files are named as:
        - nspin = 1: `chg_ini.cube`;
        - nspin = 2: `chgs1_ini.cube` and `chgs2_ini.cube`;
        - nspin = 4: `chgs1_ini.cube`, `chgs2_ini.cube`, `chgs3_ini.cube`, and `chgs4_ini.cube`;
        - out_freq_ion = 0 writes them at every step; out_freq_ion > 0 writes them every out_freq_ion steps.
        Only out_app_flag = 2 inserts a one-based geometry-step index before `_ini` (e.g., `chgg1_ini.cube`, `chgs1g1_ini.cube`); with out_app_flag = 0 the fixed file is truncated and overwritten at every write, and with out_app_flag = 1 each written step appends one cube frame.
    - -1: Disable the charge density auto-back-up file `{suffix}-CHARGE-DENSITY.restart`, useful for large systems.

The auto-back-up restart file is never written when `calculation = nscf`: a non-self-consistent run must not overwrite the density converged by the preceding SCF calculation, so repeated nscf runs keep reusing the same input density. This is independent of the first integer above; `out_chg` still controls the cube output in an nscf run.

The second integer controls the precision of the charge density output. If not given, `3` is used as default. For restarting from this file and other high-precision calculations, `10` is recommended.

In molecular dynamics simulations, the output frequency is controlled by out_freq_ion.

[NOTE] In the 3.10-LTS version, the file names are SPIN1_CHG.cube and SPIN1_CHG_INI.cube, etc.)";
        item.default_value = "0 3";
        item.unit = "";
            item.read_value = [](const Input_Item& item, Parameter& para) {
                const size_t count = item.get_size();
                if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_chg needs at least 1 value");
                para.input.out_chg[0] = std::stoi(item.str_values[0]);
            para.input.out_chg[1] = 3;
            if (count >= 2) try { para.input.out_chg[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) {/* do nothing */}
        };
        // reset value in some special case
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            para.input.out_chg[0] = (para.input.calculation == "get_wf" || para.input.calculation == "get_pchg")
                                        ? 1
                                        : para.input.out_chg[0];
        };
        sync_intvec(input.out_chg, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_occ_mat");
        item.annotation = "output DFT+U occupation matrices";
        item.category = "Output information";
        item.type = "Boolean";
        item.description = "Whether to output the DFT+U occupation matrices. When set to 1 (default), the latest occupation matrix is written to occ_mat.txt at every electronic step, and a numbered file occ_matg{geom_step}.txt is created for every output ionic step selected by out_freq_ion, in which electronic-step sections are appended according to out_freq_elec. With out_app_flag=2 these files are written to the OCC/ sub-directory; in modes 0 and 1 they stay in the OUT directory. Sorted eigenvalues of the stored occupation matrix are appended as comment lines only to the latest occ_mat.txt, not to the numbered files. For nspin=1, one nonmagnetic spectrum is written."
                           "\n\nThis parameter only takes effect for DFT+U calculations (dft_plus_u > 0) and is independent of out_chg: disabling the charge density output does not disable the occupation-matrix output.";
        item.default_value = "True";
        item.unit = "";
        read_sync_bool(input.out_occ_mat);
        this->add_item(item);
    }
    {
        Input_Item item("out_pot");
        item.annotation = "output real space potential (with precision 8)";
        item.category = "Output information";
        item.type = R"(Integer \[Integer\](optional))";
        item.description = R"(* 1: Output the total local potential (i.e., local pseudopotential + Hartree potential + XC potential + external electric field (if exists) + dipole correction potential (if exists) + ...) on real space grids (in Ry) into files in the folder OUT.{suffix}. The files are named as:
 * nspin = 1: pots1.cube;
 * nspin = 2: pots1.cube and pots2.cube;
 * nspin = 4: pots1.cube, pots2.cube, pots3.cube, and pots4.cube
* 2: Output the electrostatic potential on real space grids into OUT.{suffix}/pot_es.cube. The Python script named tools/02_postprocessing/average_pot/aveElecStatPot.py can be used to calculate the average electrostatic potential along the z-axis and outputs it into ElecStaticPot_AVE. Please note that the total local potential refers to the local component of the self-consistent potential, excluding the non-local pseudopotential. The distinction between the local potential and the electrostatic potential is as follows: local potential = electrostatic potential + XC potential.
* 3: Apart from 1, also output the total local potential of the initial charge density. The files are named as:
   * nspin = 1: `pot_ini.cube`;
   * nspin = 2: `pots1_ini.cube` and `pots2_ini.cube`;
   * nspin = 4: `pots1_ini.cube`, `pots2_ini.cube`, `pots3_ini.cube`, and `pots4_ini.cube`;
   * out_freq_ion = 0 writes them at every step; out_freq_ion > 0 writes them every out_freq_ion steps.
 Only out_app_flag = 2 inserts a one-based geometry-step index before `_ini` (e.g., `potg1_ini.cube`, `pots1g1_ini.cube`); with out_app_flag = 0 the fixed file is truncated and overwritten at every write, and with out_app_flag = 1 each written step appends one cube frame.

The optional second integer controls the output precision. If not provided, the default precision is 8.

In molecular dynamics calculations, the output frequency is controlled by out_freq_ion.

[NOTE] In the 3.10-LTS version, the file names are SPIN1_POT.cube and SPIN1_POT_INI.cube, etc.)";
        item.default_value = "0";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
                    const size_t count = item.get_size();
                    if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_pot needs at least 1 value");
                    para.input.out_pot[0] = std::stoi(item.str_values[0]);
                    para.input.out_pot[1] = 8;
                    if (count >= 2) try { para.input.out_pot[1] = std::stoi(item.str_values[1]); }
                    catch (const std::invalid_argument&) { /* do nothing */ }
                    catch (const std::out_of_range&) {/* do nothing */}
            };

        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.calculation == "get_wf" || para.input.calculation == "get_pchg")
            {
                para.input.out_pot[0] = 0;
            }
        };
        sync_intvec(input.out_pot, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_sol");
        item.annotation = "output the solvent dielectric function and cavity (with precision 8)";
        item.category = "Output information";
        item.type = R"(Integer \[Integer\](optional))";
        item.description = R"(* 0: No output.
* 1: Output the implicit-solvent fields of the last solvent correction on real space grids into files in the folder OUT.{suffix}, for imp_sol 1 (the original implicit solvation model) and imp_sol 2 (SCCS):
 * `sol_eps.cube`: the dielectric function epsilon(r), 1 in the solute and the bulk permittivity in the solvent.
 * `sol_cavity.cube`: the solute boundary s(r), 1 in the solute and 0 in the solvent; for imp_sol 1 it is 1 minus the solvent shape function (written only when eb_k > 1). With the solvent-aware cavity (sccs_solvent_radius > 0) it is the filled boundary.
 * `sol_cavity_local.cube` and `sol_filled_fraction.cube`: only with the solvent-aware cavity, the boundary before the filling and the solute fraction of the probe sphere around each point; points where this fraction exceeds sccs_filling_thr are filled.
 With out_freq_ion > 0 the files are written every out_freq_ion ionic steps; with out_freq_ion = 0 they are written at every step. In out_app_flag 1, fixed names such as `sol_eps.cube` hold one complete frame per written step: ionic step 0 truncates the file and later steps append. In out_app_flag 2, positive out_freq_ion adds the geometry index, e.g. `sol_epsg1.cube`. In mode 0, and in mode 2 with out_freq_ion = 0, each written step overwrites the fixed name. Solvent files stay in OUT.{suffix} in all modes. Nothing is written while SCCS waits for its delayed start (sccs_start_drho).

The optional second integer controls the output precision. If not provided, the default precision is 8.)";
        item.default_value = "0";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1 || count > 2)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_sol takes 1 or 2 integers");
            }
            // The whole token must be an integer: std::stoi alone accepts "6junk".
            int (*parse_int)(const std::string&) = [](const std::string& text) {
                size_t parsed = 0;
                int value = 0;
                try
                {
                    value = std::stoi(text, &parsed);
                }
                catch (const std::exception&)
                {
                    parsed = 0;
                }
                if (parsed == 0 || parsed != text.size())
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "out_sol takes integers");
                }
                return value;
            };
            para.input.out_sol[0] = parse_int(item.str_values[0]);
            para.input.out_sol[1] = 8;
            if (count == 2)
            {
                para.input.out_sol[1] = parse_int(item.str_values[1]);
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_sol[0] != 0 && para.input.out_sol[0] != 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_sol must be 0 or 1");
            }
            if (para.input.out_sol[0] == 1 && para.input.imp_sol == 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_sol 1 requires imp_sol 1 or 2");
            }
            if (para.input.out_sol[1] <= 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_sol precision must be positive");
            }
        };
        sync_intvec(input.out_sol, 2, 0);
        this->add_item(item);
    }
}
} // namespace ModuleIO
