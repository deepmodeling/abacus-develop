#include "source_base/formatter.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"
namespace ModuleIO
{
void ReadInput::item_output()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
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
    {
        Input_Item item("out_dmk");
        item.annotation = ">0 output density matrix DM(k) for each k-point";
        item.category = "Output information";
        item.type = R"(Boolean \[Integer\](optional))";
        item.description = R"(Whether to output the density matrix for each k-point into files in the folder OUT.${suffix}. For current develop versions, out_dmk writes *_nao.txt files:
    * For gamma only case:
     * nspin = 1 and 4: dm_nao.txt;
     * nspin = 2: dms1_nao.txt and dms2_nao.txt for the two spin channels.
    * For multi-k points case:
     * nspin = 1 and 4: dmk1_nao.txt, dmk2_nao.txt, ...;
     * nspin = 2: dmk1s1_nao.txt... and dmk1s2_nao.txt... for the two spin channels.

    The file names are fixed for out_app_flag = 0 (overwritten at every write) and out_app_flag = 1 (records appended). Only out_app_flag = 2 inserts a one-based geometry-step suffix before _nao (for example dmk1g1_nao.txt).

    The optional second integer specifies the text precision (must be a positive integer); it defaults to 8.

    [NOTE] Version difference (develop vs 3.10-LTS):
    * In develop, out_dmk supports both gamma-only and multi-k-point density-matrix output.
    * In 3.10-LTS, the corresponding keyword is out_dm, and the output files are SPIN1_DM and SPIN2_DM, etc.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao");
            item.read_value = [](const Input_Item& item, Parameter& para) {
                const size_t count = item.get_size();
                if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_dmk needs at least 1 value");
                para.input.out_dmk[0] = assume_as_boolean(item.str_values[0]);
            para.input.out_dmk[1] = 8;
            if (count >= 2) try { para.input.out_dmk[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) {/* do nothing */}
            };
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.calculation == "get_wf" || para.input.calculation == "get_pchg")
            {
                para.input.out_dmk[0] = 0;
            }
        };
        sync_intvec(input.out_dmk, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_dmr");
        item.annotation = "output density matrix DM(R) in csr or npz format";
        item.category = "Output information";
        item.type = R"(Integer \[Integer\](optional))";
        item.description = R"(Controls whether the density matrix with Bravias lattice vector R index is written to files in the folder OUT.${suffix}. The first value selects the output format:
* 0: do not write DM(R);
* 1: write the sparse matrix in the csr text format; the optional second integer sets the text precision (default 8);
* 2: write the dense matrix in the npz format (requires a build with -DENABLE_CNPY=1); no precision is applied.

For format 1, the files are named as dmr{s}{spin index}{g}{geometry index}{_nao} + {".csr"}. Here, 's' refers to spin, where s1 means spin up channel while s2 means spin down channel, and the sparse matrix format 'csr' is mentioned in out_hsr. Finally, the file name is fixed for out_app_flag = 0 (truncated and overwritten at every write) and out_app_flag = 1 (the first written step truncates it and later steps append complete records); only out_app_flag = 2 inserts a one-based geometry-step index for each ionic step that may have different geometries:
* nspin = 1: dmrs1_nao.csr;
* nspin = 2: dmrs1_nao.csr and dmrs2_nao.csr for the two spin channels.

For format 2, the files are named dmrs{spin index}_nao.npz, where the spin index starts from 1. With out_app_flag = 2 the one-based geometry step is inserted, e.g. dmrs1g3_nao.npz.

[NOTE] In the 3.10-LTS version, the parameter is named out_dm1, and the file names are data-DMR-sparse_SPIN0.csr and data-DMR-sparse_SPIN1.csr, etc. The legacy boolean spelling is still accepted: true maps to format 1 and false maps to format 0.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao and gamma_only==0");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_dmr needs at least 1 value");
            // The first token is the output format: 0 = off, 1 = csr text, 2 = npz.
            // The historical boolean spelling is still accepted for on/off.
            int format = 0;
            bool parsed_as_int = false;
            try
            {
                size_t consumed = 0;
                const int value = std::stoi(item.str_values[0], &consumed);
                if (consumed == item.str_values[0].size())
                {
                    format = value;
                    parsed_as_int = true;
                }
            }
            catch (const std::invalid_argument&)
            {
            }
            catch (const std::out_of_range&)
            {
            }
            if (!parsed_as_int)
            {
                format = assume_as_boolean(item.str_values[0]) ? 1 : 0;
            }
            para.input.out_dmr[0] = format;
            para.input.out_dmr[1] = 8;
            if (count >= 2)
            {
                try
                {
                    para.input.out_dmr[1] = std::stoi(item.str_values[1]);
                }
                catch (const std::invalid_argument&)
                {
                }
                catch (const std::out_of_range&)
                {
                }
            }
        };
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.calculation == "get_wf" || para.input.calculation == "get_pchg")
            {
                para.input.out_dmr[0] = 0;
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const int format = para.input.out_dmr[0];
            if (format < 0 || format > 2)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_dmr format must be 0 (off), 1 (csr) or 2 (npz)");
            }
            if (format == 2)
            {
#ifndef __CNPY
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "to write in npz format, please "
                                         "recompile with -DENABLE_CNPY=1");
#endif
            }
            if (para.sys.gamma_only_local == true && format != 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_dmr is only valid for multi-k calculation");
            }
        };

        sync_intvec(input.out_dmr, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_wfc_pw");
        item.domain.set_choices({"0", "1", "2"});
        item.domain.add_requirement("out_wfc_pw!=0", "basis_type==pw");
        item.annotation = "output wave functions";
        item.category = "Output information";
        item.type = "Integer";
        item.description = R"(Controls whether plane-wave wavefunction coefficients are written to `OUT.${suffix}/`.
For `esolver_type=ksdft` the Kohn-Sham coefficients are written. For `esolver_type=sdft` this
parameter switches on the same writer for the SDFT/MDFT orbitals, once per selected ionic step
after the last electronic iteration (`out_freq_elec` has no effect and no `e` block is added).
In MDFT (`nbands > 0`) the KS orbitals keep the plain KSDFT name,
`wfk{k}[s{spin}][g{ionic step}]_pw.dat`, and are written only when `bndpar = 1`; the stochastic
orbitals orthogonalized against the KS subspace are
`wfk{k}[s{spin}][b{band group}][g{ionic step}]_sto_ortho_pw.dat`. In pure SDFT (`nbands = 0`) the
raw stochastic orbitals are `wfk{k}[s{spin}][b{band group}][g{ionic step}]_sto_pw.dat`. Both
stochastic sets are inspection samples: at most two stochastic rows per band group are written,
while the MDFT KS file keeps every KS band. The suffix is `.txt` for `out_wfc_pw=1`; the
`b{band group}` label is present only for `bndpar > 1`
and counts from 1 (a band group without orbitals writes a header-only file). With
`out_app_flag = 2` the SDFT files are placed in the `PSI/` subdirectory.

Available values are:
* `0`: Do not write wavefunction coefficients.
* `1`: Write text files with the `.txt` suffix.
* `2`: Write binary files with the `.dat` suffix.

The file-name pattern is `wfk{k}[s{spin}][g{geometry step}][e{electronic iteration}]_pw.txt` for `out_wfc_pw=1` and `wfk{k}[s{spin}][g{geometry step}][e{electronic iteration}]_pw.dat` for `out_wfc_pw=2`. All PW output files include a `k*` label, including Gamma-only calculations. Without geometry-step or electronic-iteration indices, representative names are `wfk1_pw.txt` or `wfk1_pw.dat` for `nspin=1`, `wfk1s1_pw.txt` and `wfk1s2_pw.txt` or their `.dat` equivalents for `nspin=2`, and `wfk1s4_pw.txt` or `wfk1s4_pw.dat` for `nspin=4`.

For KSDFT, with `out_freq_ion=0`, files are written only when the electronic calculation converges or reaches `scf_nmax`; no `g*` or `e*` index is added. During structural relaxation or molecular dynamics with `out_app_flag=1`, the first written step truncates the unindexed files and later ionic steps append one frame per step (mirroring `out_wfc_lcao`); with `out_app_flag=0` the unindexed files are overwritten each step. With `out_freq_ion` > 0, output is restricted to the ionic steps selected by `out_freq_ion`. For `out_app_flag=0` or `2`, output is written when the electronic iteration is a multiple of `out_freq_elec`, when the calculation converges, or when it reaches `scf_nmax`; for `out_app_flag=1` only the last electronic iteration of each selected ionic step is written (out_freq_elec is ignored), so the appended file holds exactly one frame per step. Both `g*` and `e*` indices are then added only when `out_app_flag=2`; with `out_app_flag=0` the fixed files are truncated and overwritten at every write, and with `out_app_flag=1` they accumulate one frame per written step.

For KSDFT, with `init_wfc file binary`, ABACUS reads only unindexed binary `wf*_pw.dat` files from `read_file_dir`, starting from the first frame. Such directly reusable files are normally generated with `out_wfc_pw=2` and `out_freq_ion=0`; multi-frame files accumulated under `out_app_flag=1` are trajectories and only their first frame is visible to the reader. Text `wf*_pw.txt` files and files containing `g*` or `e*` indices are not matched automatically.

[NOTE] In the 3.10-LTS version, the binary files are named `WAVEFUNC1.dat`, `WAVEFUNC2.dat`, etc.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==pw and (esolver_type==ksdft or esolver_type==sdft)");
        read_sync_int(input.out_wfc_pw);
        this->add_item(item);
    }
    {
        Input_Item item("out_wfc_lcao");
        item.domain.set_choices({"0", "1", "2"});
        item.domain.add_requirement("out_wfc_lcao!=0", "basis_type==lcao");
        item.annotation = "ouput LCAO wave functions, 0, no output 1: text, 2: binary";
        item.category = "Output information";
        item.type = "Integer";
        item.description = R"(Whether to output the electronic wavefunction coefficients into files and store them in the folder OUT.${suffix} (or its PSI/ subdirectory when out_app_flag is 2). The files are named as wf{s}{spin index}{k(optional)}{k-point index}{g(optional)}{geometry index1}{_nao} + {".txt"/".dat"}. Here, 's' refers to spin, where s1 means spin up channel while s2 means spin down channel, and 's12' refer to spinor wave functions that contains both spin channels with spin-orbital coupling or noncollinear calculations enabled. In addition, if 'gamma_only' is set to 0, then the optinoal k-point sampling index appears with the k-point index attached to the electronic wave function file names. Finally, only out_app_flag = 2 adds the optional 'g' index for each ionic step that may have different geometries, and the wave function files are saved into the PSI/ subdirectory of OUT.${suffix}; with out_app_flag = 0 the fixed file is truncated and overwritten at every write, and with out_app_flag = 1 the wave functions accumulate during ionic steps.
* 0: no output
* 1: (txt format)
 * gamma-only: wfs1_nao.txt or wfs2_nao.txt, ...;
 * non-gamma-only: wfs1k1_nao.txt or wfs1k2_nao.txt, ...;
* 2: (binary format)
 * gamma-only: wfs1_nao.dat or wfs2_nao.dat, ...;
 * non-gamma-only: wfs1k1_nao.dat or wfs1k2_nao.dat, ....

The corresponding sequence of the orbitals can be seen in Basis Set.

Also controled by out_freq_ion and out_app_flag.

[NOTE] In the 3.10-LTS version, the file names are WFC_NAO_GAMMA1_ION1.txt and WFC_NAO_K1_ION1.txt, etc.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_int(input.out_wfc_lcao);
        this->add_item(item);
    }
    {
        Input_Item item("out_dos");
        item.annotation = "output energy and dos";
        item.category = "Output information";
        item.type = R"(Integer \[Integer\](optional))";
        item.description = R"(Whether to output the density of states (DOS) and projected density of states (PDOS). For more information, refer to the dos.md.
* 0: no output
* 1: output the density of states (DOS) and projected density of states (PDOS, LCAO only)
 * With out_app_flag = 0: fixed-name files (`doss{s}.txt`, `pdoss{s}.txt`) are truncated and overwritten at every write.
 * With out_app_flag = 1: the same fixed-name files are reused; the first written step truncates them and later steps append one record per step (prefixed with a `# Ionic_Step N` header, one-based).
 * With out_app_flag = 2: per-step files are named `doss{s}g{geom}.txt` and `pdoss{s}g{geom}.txt` where `{geom}` is the one-based geometry index (e.g. `doss1g3.txt` for the third ionic step).
 * nspin=1 or 4: one spin channel (`s1`). nspin=2: two channels (`s1`, `s2`). PW and LCAO use the same naming.
 * SDFT (`esolver_type = sdft`): the stochastic DOS is written once at the end of the calculation as `dos_sdft.txt`, or `dosg{geom}_sdft.txt` when `out_app_flag = 2`, in the same DOS directory. It is a single combined channel and is not written per ionic step.
* 2: write total DOS (`dos.npy`) and projected DOS (`pdos.npy`) as NumPy arrays for a single-point LCAO KSDFT SCF or NSCF calculation. Both spin channels for nspin=2 share the same files.
    NumPy output preserves double-precision (`float64`) spectral values.
    For large PDOS datasets, NumPy output can also reduce write time and file size.
    If an older input uses `out_dos 2` for text PDOS, change it to `out_dos 1` to keep text output.
* 3: Fermi surface output has been removed.
The optional second integer controls the number of decimal places of the DOS and PDOS values in `doss{s}.txt` and `pdoss{s}.txt`, and defaults to 6.)";
        item.default_value = "0 6";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_dos needs at least 1 value");
            }
            try
            {
                para.input.out_dos[0] = std::stoi(item.str_values[0]);
                para.input.out_dos[1] = 6;
                if (count >= 2) try { para.input.out_dos[1] = std::stoi(item.str_values[1]); }
                catch (const std::exception& e) {
                    ModuleBase::WARNING("Input", "out_dos precision must be an integer, using default 6");
                }
            }
            catch (const std::exception& e) {
                ModuleBase::WARNING("Input", "out_dos must be an integer, using default 0");
            }
        };
        sync_intvec(input.out_dos, 2, 6);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.out_dos[0] != 2 && (para.input.calculation == "get_wf" || para.input.calculation == "get_pchg"))
            {
                para.input.out_dos[0] = 0;
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const Input_para& in = para.input;
            if (in.out_dos[0] == 2 && (in.basis_type != "lcao" || in.esolver_type != "ksdft"
                                    || (in.calculation != "scf" && in.calculation != "nscf")))
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "out_dos = 2 requires a single-point LCAO KSDFT SCF or NSCF calculation.");
            }
            if (para.input.out_dos[0] == 3)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "out_dos = 3 (Fermi surface output) has been removed. "
                                         "Please use out_dos = 1 for DOS output.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("out_ldos");
        item.annotation = "output mode of local density of states, second parameter controls the precision";
        item.category = "Output information";
        item.type = R"(Integer \[Integer\](optional))";
        item.description = R"(Whether to output the local density of states (LDOS), optionally output precision can be set by a second parameter, default is 3.
* 0: no output
* 1: output the partial charge density for given bias (controlled by stm_bias) in cube file format, which can be used to plot scanning tunneling spectroscopys to mimick STM images using the Python script plot.py.
* 2: output LDOS along a line in real space (controlled by ldos_line). Parameters used to control DOS output are also valid for LDOS.
* 3: output both two LDOS modes above.

The LDOS is evaluated once after all ionic steps finish; the cube header records the final one-based ionic step as "Ionic_Step N".)";
        item.default_value = "0";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count != 1 && count != 2)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_ldos should have 1 or 2 values");
            }
            para.input.out_ldos[0] = std::stoi(item.str_values[0]);
            para.input.out_ldos[1] = (count == 2) ? std::stoi(item.str_values[1]) : 3;
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_ldos[0] < 0 || para.input.out_ldos[0] > 3)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_ldos should be 0, 1, 2 or 3");
            }
        };
        sync_intvec(input.out_ldos, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_band");
        item.annotation = "output energy and band structure (with precision 8)";
        item.category = "Output information";
        item.type = R"(Boolean \[Integer\](optional))";
        item.description = R"(Whether to output the eigenvalues of the Hamiltonian matrix (in eV) into the running log during electronic iterations and into a file at the end of calculations. The former can be used with the 'out_freq_elec' parameter while the latter option allows the output precision to be set via a second parameter, with a default value of 8. The output file names are:
 * nspin = 1 or 4: band.txt;
 * nspin = 2: bands1.txt and bands2.txt;
 * with out_app_flag = 2 the files are written to OUT.${suffix}/BANDS/ and carry a g{step} suffix (for example bands1g2.txt), while modes 0/1 reuse the fixed name (mode 0 truncates, mode 1 appends each written step);
 * For more information, refer to the band.md)";
        item.default_value = "False";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count != 1 && count != 2)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_band should have 1 or 2 values");
            }
            para.input.out_band[0] = assume_as_boolean(item.str_values[0]);
            para.input.out_band[1] = (count == 2) ? std::stoi(item.str_values[1]) : 8;
        };
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.calculation == "get_wf" || para.input.calculation == "get_pchg")
            {
                para.input.out_band[0] = 0;
            }
        };
        sync_intvec(input.out_band, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_proj_band");
        item.annotation = "output projected band structure";
        item.category = "Output information";
        item.type = "Boolean";
        item.description = "Whether to output the projected band structure. For more information, refer to the band.md. The files pbands{spin}.xml (out_app_flag = 0 and 1) or pbands{spin}g{step}.xml (out_app_flag = 2) describe the final ionic step only, because the projection is evaluated once after all ionic steps have finished.";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.out_proj_band);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.basis_type == "pw" && para.input.out_proj_band)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_proj_band is only for lcao");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("out_stru");
        item.annotation = "output the structure files per ion step";
        item.category = "Output information";
        item.type = R"(Integer \[Integer\](optional))";
        item.description = "The first integer controls ordinary structure output in scf/nscf/relax/cell-relax and md calculations: 0 disables it, 1 selects ABACUS STRU format, and 2 selects CIF format. The optional second integer controls the periodic MD structure-frame interval and defaults to 1. For example, 'out_stru 1 5' writes a STRU frame every 5 steps, while 'out_stru 1 0' disables periodic frames but still writes STRU_FINAL. The out_app_flag parameter controls whether periodic structure output overwrites a fixed file, appends frames, or writes numbered files. STRU_restart and Restart_md.txt follow md_restartfreq independently, including when out_stru is 0. For relax, STRU_NOW is overwritten each step, STRU_FINAL is written at completion, and positive out_freq_ion selects additional periodic files when out_app_flag is 1 or 2. For scf/nscf only STRU_FINAL (or STRU_FINAL.cif) is written.\n\n"
                          "    - 0: No ordinary structure files are output. MD restart checkpoints remain controlled by md_restartfreq.\n"
                          "    - 1: ABACUS STRU format files are output. In relax/cell-relax the latest structure is written to STRU_NOW (overwritten each step), periodic STRU files are written when out_freq_ion is positive and out_app_flag is 1 or 2, and the final structure is written to STRU_FINAL. For scf/nscf only STRU_FINAL is written. In MD, the optional second integer selects periodic STRU frames and defaults to every step. File overwrite, append, and numbering behavior is controlled by out_app_flag.\n"
                          "    - 2: CIF format files are output. In relax/cell-relax, STRU_NOW.cif is overwritten each step and STRU_FINAL.cif is written at completion; periodic CIF files are written with positive out_freq_ion when out_app_flag is 1 or 2. In MD, the optional second integer selects periodic CIF frames and defaults to every step. File overwrite and numbering behavior is controlled by out_app_flag; CIF frames overwrite a fixed file for out_app_flag 0 or 1. CIF contains geometry but no per-atom forces or velocities. MD restart checkpoints remain ABACUS STRU files.\n"
                          "[NOTE] For MD with out_stru 1 or 2, STRU_FINAL or STRU_FINAL.cif is written at the end. Set the optional second integer to 0 to disable periodic structure frames while keeping the final structure. For ABACUS STRU, out_app_flag=0 overwrites STRU, out_app_flag=1 appends marked frames to STRU, and out_app_flag=2 writes numbered STRU{istep} files under STRUC/. For CIF, out_app_flag 0 and 1 overwrite STRU.cif, while out_app_flag=2 writes numbered STRU{istep}.cif files. MD does not write STRU_NOW. Ordinary MD STRU structures include forces in eV/Angstrom and velocities in atomic units; STRU_restart keeps velocities but omits forces, and is written with Restart_md.txt according to md_restartfreq even when out_stru=0.\n"
                          "[NOTE] For backward compatibility, true/false (case insensitive) are accepted and converted to 1/0.";
        item.default_value = "1";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            const std::string val = FmtCore::lower(item.str_values[0]);
            if (val == "true" || val == "t" || val == "yes" || val == "y" || val == "on" || val == ".true.")
            {
                para.input.out_stru[0] = 1;
            }
            else if (val == "false" || val == "f" || val == "no" || val == "n" || val == "off" || val == ".false.")
            {
                para.input.out_stru[0] = 0;
            }
            else
            {
                try
                {
                    size_t pos = 0;
                    const int parsed = std::stoi(item.str_values[0], &pos);
                    if (pos != item.str_values[0].size())
                    {
                        ModuleBase::WARNING_QUIT("ReadInput",
                            "out_stru must be one of 0, 1, 2. For backward compatibility, true/false are also accepted. Got: '" + item.str_values[0] + "'.");
                    }
                    para.input.out_stru[0] = parsed;
                }
                catch (const std::invalid_argument&)
                {
                    ModuleBase::WARNING_QUIT("ReadInput",
                        "out_stru must be one of 0, 1, 2. For backward compatibility, true/false are also accepted. Got: '" + item.str_values[0] + "'.");
                }
                catch (const std::out_of_range&)
                {
                    ModuleBase::WARNING_QUIT("ReadInput",
                        "out_stru must be one of 0, 1, 2. For backward compatibility, true/false are also accepted. Got: '" + item.str_values[0] + "'.");
                }
            }
            para.input.out_stru[1] = 1;
            if (count == 2)
            {
                para.input.out_stru[1] = std::stoi(item.str_values[1]);
            }
        };
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            // For scf/nscf/get_s/get_pchg/get_wf the default is no structure
            // output; an explicitly user-set out_stru value is preserved.
            const std::vector<std::string> offlist = {"scf", "nscf", "get_s", "get_pchg", "get_wf"};
            if (std::find(offlist.begin(), offlist.end(), para.input.calculation) != offlist.end()
                && !item.is_read())
            {
                para.input.out_stru[0] = 0;
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_stru[0] < 0 || para.input.out_stru[0] > 2)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "out_stru must be one of 0, 1, 2. For backward compatibility, true/false are also accepted.");
            }
        };
        sync_int(input.out_stru[0]);
        item.get_final_value = [](Input_Item& item, const Parameter& para) {
            item.final_value << para.input.out_stru[0] << " " << para.input.out_stru[1];
        };
        add_int_bcast(input.out_stru[1]);
        this->add_item(item);
    }
    {
        Input_Item item("out_level");
        item.annotation = "ie(for electrons); i(for ions);";
        item.category = "Output information";
        item.type = "String";
        item.description = R"(Control the output level of information in OUT.{calculation}.log.
* ie: electronic iteration level, which prints useful information for electronic iterations;
* i: geometry relaxation level, which prints some information for geometry relaxations additionally;
* m: molecular dynamics level, which does not print some information for simplicity.)";
        item.default_value = "ie";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.out_level = strvalue;
            para.sys.out_md_control = true;
        };
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (!para.sys.out_md_control && para.input.calculation == "md")
            {
                para.input.out_level = "m"; // zhengdy add 2019-04-07
            }
        };
        sync_string(input.out_level);
        add_bool_bcast(sys.out_md_control);
        this->add_item(item);
    }
    {
        Input_Item item("out_hsk");
        item.annotation = "output H(k) and S(k) matrices in reciprocal space";
        item.category = "Output information";
        item.type = R"(Integer \[Integer\](optional))";
        item.description = R"(Output the Hamiltonian and overlap matrices in reciprocal space for each k-point into files in the directory OUT.${suffix}. The first integer selects the format:
* 0: disabled;
* 1: text output; the optional second integer controls precision (must be a positive integer) and defaults to 8;
* 2: binary output in the native ABACUS .dat format;
* 3: NPZ output, which is not implemented for H(k)/S(k).

Text output (format 1) writes one self-describing record per ionic step: an Ionic_Step header, the k-point and basis metadata, a user_defined_lattice block, and then the complete dense N x N matrix in row-major order (all rows and columns, including both triangles), with four complex values for multi-k/spinor or eight real values for gamma-only per line. Binary output (format 2) stores the matrix dimension as an int followed by the row-major upper triangle; gamma-only elements are doubles, multi-k and spinor elements are pairs of doubles containing the real and imaginary parts. Native integer representation and byte order are used by the binary format.

The output is also controlled by out_freq_ion and out_app_flag. For more information, refer to hs_matrix.md.
* Gamma-only, nspin = 1: text writes h_nao.txt and s_nao.txt; binary writes hk_nao.dat and sk_nao.dat.
* Gamma-only, nspin = 2: text writes hs1_nao.txt and hs2_nao.txt for the two spin channels of the Hamiltonian matrix and s_nao.txt for the overlap matrix; binary writes hks1_nao.dat, hks2_nao.dat and sk_nao.dat. Only one overlap matrix is written because it is identical for both spin channels.
* Gamma-only, nspin = 4: not available with the gamma-only algorithm.
* Multi-k, nspin = 1: text writes hk1_nao.txt and sk1_nao.txt for the first k-point; binary writes hk1_nao.dat and sk1_nao.dat.
* Multi-k, nspin = 2: text writes hk1s1_nao.txt, hk1s2_nao.txt and sk1_nao.txt; binary writes the same names with the .dat suffix. Only one overlap matrix is written because it is identical for both spin channels.
* Multi-k, nspin = 4: text writes one complex spinor matrix hk1_nao.txt and sk1_nao.txt; binary writes hk1s4_nao.dat and sk1_nao.dat.
When out_app_flag is 0, the fixed file is truncated and overwritten at every write.
When out_app_flag is 1, the first ionic step truncates the file and later steps append complete records.
When out_app_flag is 2, g followed by the one-based ionic-step index is inserted before _nao, for example hk1s1g1_nao.txt or hg1_nao.txt.

[NOTE] In the 3.10-LTS version, the file names are data-0-H and data-0-S, etc.)";
        item.default_value = "0 8";
        item.unit = "Ry";
        item.set_availability("basis_type==lcao");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1 || count > 2)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_hsk expects a format and optional precision");
            }
            try
            {
                para.input.out_hsk[0] = std::stoi(item.str_values[0]);
                para.input.out_hsk[1] = count == 2 ? std::stoi(item.str_values[1]) : 8;
            }
            catch (const std::exception&)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_hsk format and precision must be integers");
            }
            if (count == 2 && para.input.out_hsk[0] != 1)
            {
                ModuleBase::WARNING("ReadInput", "out_hsk precision is ignored unless format is 1");
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const int format = para.input.out_hsk[0];
            if (format < 0 || format > 3)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_hsk format must be 0, 1, 2, or 3");
            }
            if (format == 3)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_hsk NPZ output is not implemented");
            }
        };
        sync_intvec(input.out_hsk, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_hs");
        item.annotation = "legacy alias for text H(k) and S(k) output in reciprocal space";
        item.category = "Output information";
        item.type = R"(Boolean \[Integer\](optional))";
        item.description = "Legacy alias for out_hsk 1, which outputs Hamiltonian and overlap matrices in reciprocal space for each k-point. The optional second integer controls text precision. If both out_hsk and out_mat_hs are present, out_hsk takes precedence.";
        item.default_value = "False 8";
        item.unit = "Ry";
        item.set_availability("basis_type==lcao");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_mat_hs needs at least 1 value");
            para.input.out_mat_hs[0] = assume_as_boolean(item.str_values[0]);
            para.input.out_mat_hs[1] = 8;
            if (count >= 2) try { para.input.out_mat_hs[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) {/* do nothing */}
        };
        this->add_item(item);
    }
    {
        Input_Item item("out_hsr");
        item.annotation = "output H(R) and S(R) matrices in real space";
        item.category = "Output information";
        item.type = R"(Integer \[Integer\](optional))";
        item.description = R"(Output Hamiltonian and overlap matrices in real space, indexed by the Bravais lattice vector R, in the directory OUT.${suffix}. The first integer selects the format:
* 0: disabled;
* 1: text CSR output; the optional second integer controls precision and defaults to 8;
* 2: native binary CSR output using .dat files;
* 3: NPZ output using hrs1_nao.npz, hrs2_nao.npz when needed, and sr_nao.npz;
* 4: compact text CSR output for DeepH: only (atom-pair, R) blocks that exist in S(R) (i.e. atom pairs with non-zero orbital overlap) are written, to hrs1_comp_nao.csr / hrs2_comp_nao.csr; the overlap matrix is written to sr_nao.csr; the optional second integer controls precision and defaults to 8. Supports nspin = 1, 2, and 4; for nspin = 4 the single spinor (2N x 2N) complex matrix is written to hrs1_comp_nao.csr.

For multi-k calculations, the output contains the individual real-space blocks stored for the Bravais lattice vectors R. For gamma-only calculations, the internal real-space contributions are folded into a single R = (0, 0, 0) block. This folded result cannot recover the original R-resolved contributions or interpolate arbitrary k points. Terms added only while constructing H(k) are not guaranteed to be present.

Standalone LCAO LR-TDDFT with [abs_gauge](#abs_gauge) set to `velocity_comm` reads the text CSR matrices from this output. For example, use `out_hsr 1 12`, `out_app_flag 0`, and `gamma_only 0` in the SCF or NSCF run supplying the wavefunctions. Copy `hrs1_nao.csr` and `sr_nao.csr` to `read_file_dir` for LR, with `hrs2_nao.csr` for `nspin 2`. With `nspin 1`, `hrs1_nao.csr` stores the common one-electron Hamiltonian block at its original scale.

For binary output, each file uses the same basename as text output with a .dat suffix. Every native record starts with a five-int versioned header: the magic 0x48535242, the format version (currently 2), the one-based ionic step, the matrix dimension, and the number of R blocks. Files written before this versioned header was introduced (v3.11.0-beta9/beta10 stored a zero-based step, and development builds after that stored a one-based step without any version marker) cannot be interpreted from their content alone, so readers must not assume the current layout for old .dat files. Each R block contains three int coordinates, an int nonzero count, native double values (real/imaginary double pairs for complex matrices), int column indices, and long long row pointers. Native integer representation and byte order are used. When out_app_flag is 0, the fixed file is truncated and overwritten at every write; when out_app_flag is 1, the first ionic step truncates the file and later steps append complete records.

[NOTE] In the 3.10-LTS version, the file names are data-HR-sparse_SPIN0.csr and data-SR-sparse_SPIN0.csr, etc.)";
        item.default_value = "0 8";
        item.unit = "Ry";
        item.set_availability("basis_type==lcao");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1 || count > 2)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_hsr expects a format and optional precision");
            }
            try
            {
                para.input.out_hsr[0] = std::stoi(item.str_values[0]);
                para.input.out_hsr[1] = count == 2 ? std::stoi(item.str_values[1]) : 8;
            }
            catch (const std::exception&)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_hsr format and precision must be integers");
            }
            if (count == 2 && para.input.out_hsr[0] != 1 && para.input.out_hsr[0] != 4)
            {
                ModuleBase::WARNING("ReadInput", "out_hsr precision is ignored unless format is 1 or 4");
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const int format = para.input.out_hsr[0];
            if (format < 0 || format > 4)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_hsr format must be 0, 1, 2, 3, or 4");
            }
            if (format == 3)
            {
#ifndef __CNPY
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "to write in npz format, please "
                                         "recompile with -DENABLE_CNPY=1");
#endif
            }
        };
        sync_intvec(input.out_hsr, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_hs2");
        item.annotation = "legacy alias for text H(R) and S(R) output in real space";
        item.category = "Output information";
        item.type = R"(Boolean \[Integer\](optional))";
        item.description = "Legacy alias for out_hsr 1, which outputs Hamiltonian and overlap matrices in real space indexed by the Bravais lattice vector R. The optional second integer controls text precision. If both out_hsr and out_mat_hs2 are present, out_hsr takes precedence.";
        item.default_value = "False 8";
        item.unit = "Ry";
        item.set_availability("basis_type==lcao");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_mat_hs2 needs at least 1 value");
            para.input.out_mat_hs2[0] = assume_as_boolean(item.str_values[0]);
            para.input.out_mat_hs2[1] = 8;
            if (count >= 2) try { para.input.out_mat_hs2[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) {/* do nothing */}
        };
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_tk");
        item.annotation = "output kinetic matrix of electrons T(k)";
        item.category = "Output information";
        item.type = R"(Boolean \[Integer\](optional))";
        item.description = "Whether to print the kinetic-energy matrices T(k) for each k-point into OUT.${suffix}. Text output uses the same self-describing layout as out_hsk 1: an Ionic_Step header, the k-point and basis metadata, a user_defined_lattice block, and then the complete dense N x N matrix in row-major order, with four complex values for multi-k or eight real values for gamma-only per line. T(k) is spin-independent, so no spin suffix is used: gamma-only calculations write t_nao.txt, multi-k calculations write tk{k}_nao.txt, where {k} is the one-based k-point index, and out_app_flag = 2 inserts a g{step} index before _nao. The optional second parameter specifies the text precision (must be a positive integer)."
                          "\n\n[NOTE] In the 3.10-LTS version, the file names are data-TR-sparse_SPIN0.csr, etc.";
        item.default_value = "False [8]";
        item.unit = "Ry";
        item.set_availability("basis_type==lcao");
            item.read_value = [](const Input_Item& item, Parameter& para) {
                const size_t count = item.get_size();
                if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_mat_tk needs at least 1 value");
                para.input.out_mat_tk[0] = assume_as_boolean(item.str_values[0]);
            para.input.out_mat_tk[1] = 8;
            if (count >= 2) try { para.input.out_mat_tk[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) {/* do nothing */}
        };
        sync_intvec(input.out_mat_tk, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_r");
        item.annotation = "output r(R) matrix";
        item.category = "Output information";
        item.type = R"(Boolean \[Integer\](optional))";
        item.description = "Whether to print the matrix representation of the position matrix. The three Cartesian components are written to rrx_nao.csr, rry_nao.csr and rrz_nao.csr in the matrix output directory (OUT.${suffix}/ when out_app_flag is 0 or 1, MAT/ when it is 2); with out_app_flag = 2 a g{step} index is inserted before _nao.csr, where {step} is the one-based ionic-step index. With out_app_flag = 0 or 1 the fixed file names are used (mode 0 overwrites them at every write, mode 1 appends one record per written ionic step). Each file uses the same self-describing header and CSR layout as H(R)/S(R): an ionic-step record, the matrix label, the number of spin directions and the spin index, the basis size, the number of non-empty Bravais lattice vectors actually written, the user_defined_lattice cell block, and one CSR block per non-empty Bravais lattice vector (an R vector is kept when at least one of its three Cartesian components has an element above the sparse threshold). The optional second parameter controls text output precision. If calculation is set to get_s, the position matrix can be obtained without scf iterations. For more information, please refer to position_matrix.md."
                          "\n\n[NOTE] In the 3.10-LTS version, the file name is data-rR-sparse.csr.";
        item.default_value = "False 8";
        item.unit = "Bohr";
        item.set_availability("basis_type==lcao and gamma_only==0");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_mat_r needs at least 1 value");
            try {
                para.input.out_mat_r[0] = assume_as_boolean(item.str_values[0]);
                para.input.out_mat_r[1] = 8;
                if (count >= 2) try { para.input.out_mat_r[1] = std::stoi(item.str_values[1]); }
                catch (const std::invalid_argument& e) {
                    ModuleBase::WARNING("Input", "out_mat_r precision must be an integer, using default 8");
                }
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_r enable flag must be 0/1, using default 0");
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if ((para.inp.out_mat_r[0] || para.inp.out_mat_t[0]
                 || para.inp.dm_to_rho)
                && para.sys.gamma_only_local)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "output of r(R)/T(R) or conversion "
                                         "from DM(R) to rho is not "
                                         "available for gamma only calculations");
            }
        };
        sync_intvec(input.out_mat_r, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_t");
        item.annotation = "output T(R) matrix";
        item.category = "Output information";
        item.type = R"(Boolean \[Integer\](optional))";
        item.description = "Generate files containing the kinetic energy matrix. The optional second parameter controls text output precision. A single file tr_nao.csr is written per ionic step: its header records the ionic step, the spin count (1, since T(R) is spin independent), the basis size, the number of non-empty Bravais lattice vectors actually written, and the unit cell, followed by one CSR block per non-empty R vector (values, column indices, row pointers). R vectors whose elements all fall below the sparse threshold are omitted. The name is trg{step}_nao.csr when out_app_flag = 2. Also controlled by out_freq_ion and out_app_flag."
                          "\n\n[NOTE] In the 3.10-LTS version, the file name is data-TR-sparse_SPIN0.csr.";
        item.default_value = "False 8";
        item.unit = "Ry";
        item.set_availability("basis_type==lcao and gamma_only==0");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_mat_t needs at least 1 value");
            try {
                para.input.out_mat_t[0] = assume_as_boolean(item.str_values[0]);
                para.input.out_mat_t[1] = 8;
                if (count >= 2) try { para.input.out_mat_t[1] = std::stoi(item.str_values[1]); }
                catch (const std::invalid_argument& e) {
                    ModuleBase::WARNING("Input", "out_mat_t precision must be an integer, using default 8");
                }
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_t enable flag must be 0/1, using default 0");
            }
        };
        sync_intvec(input.out_mat_t, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_dh");
        item.annotation = "output Hamiltonian derivatives dH/dR matrices";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Whether to print files containing the Hamiltonian derivatives dH/dR. Only the k-space matrices are currently written, to MAT/ as dhk{k}{xyz}_ia{I}[s{spin}][g{step}]_nao.txt: one file per k point k (1-based, always present in the name), differentiated atom I, and Cartesian direction, with the s{spin} suffix when nspin = 2 and the g{step} suffix only when out_app_flag = 2. Also controlled by out_freq_ion and out_app_flag."
                          "\n\nFormat: <enable> [precision] [iat1 iat2 ...]. The first value (0/1) enables/disables output. The second optional value sets the output precision (default: 8). Starting from the third value, 1-based atom indices can be listed to restrict output to derivatives with respect to those specific atoms only; if no atom indices are given, all atoms are written."
                          "\n\n[NOTE] In the 3.10-LTS version, the file name is data-dHRx-sparse_SPIN0.csr and so on.";
        item.default_value = "0 8";
        item.unit = "Ry/Bohr";
        item.set_availability("basis_type==lcao and gamma_only==0");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_mat_dh needs at least 1 value");
            try {
                para.input.out_mat_dh[0] = assume_as_boolean(item.str_values[0]);
                para.input.out_mat_dh[1] = 8;
                if (count >= 2) try { para.input.out_mat_dh[1] = std::stoi(item.str_values[1]); }
                catch (const std::invalid_argument& e) {
                    ModuleBase::WARNING("Input", "out_mat_dh precision must be an integer, using default 8");
                }
                for (size_t i = 2; i < count; ++i)
                    try { para.input.out_mat_dh.push_back(std::stoi(item.str_values[i]) - 1); }
                    catch (const std::invalid_argument&) {
                        ModuleBase::WARNING("Input", "out_mat_dh atom index must be an integer, skipping");
                    }
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_dh enable flag must be 0/1, using default 0");
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_mat_dh[0] && para.input.nspin == 4)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_dh is not available for nspin = 4");
            }
        };
        sync_intvec(input.out_mat_dh, para.input.out_mat_dh.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_dh_t");
        item.annotation = "output kinetic energy dH/dR (dT/dR) matrices";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Whether to print files containing the derivatives of the kinetic energy matrix dT/dR."
                          "\n\nSee out_mat_dh for format details (enable, precision, atom indices).";
        item.default_value = "0 8";
        item.unit = "Ry/Bohr";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_dh_t[0] = assume_as_boolean(item.str_values[0]);
                para.input.out_mat_dh_t[1] = 8;
                if (count >= 2) try { para.input.out_mat_dh_t[1] = std::stoi(item.str_values[1]); }
                catch (const std::invalid_argument&) {
                    ModuleBase::WARNING("Input", "out_mat_dh_t precision must be an integer, using default 8");
                }
                for (size_t i = 2; i < count; ++i)
                    try { para.input.out_mat_dh_t.push_back(std::stoi(item.str_values[i]) - 1); }
                    catch (const std::invalid_argument&) {
                        ModuleBase::WARNING("Input", "out_mat_dh_t atom index must be an integer, skipping");
                    }
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_dh_t enable flag must be 0/1, using default 0");
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_mat_dh_t[0] && para.input.nspin == 4)
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_dh_t is not available for nspin = 4");
        };
        sync_intvec(input.out_mat_dh_t, para.input.out_mat_dh_t.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_dh_vl");
        item.annotation = "output local pseudopotential dH/dR (dV^L/dR) matrices";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Whether to print files containing the derivatives of the local pseudopotential matrix dV^L/dR."
                          "\n\nSee out_mat_dh for format details.";
        item.default_value = "0 8";
        item.unit = "Ry/Bohr";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_dh_vl[0] = assume_as_boolean(item.str_values[0]);
                para.input.out_mat_dh_vl[1] = 8;
                if (count >= 2) try { para.input.out_mat_dh_vl[1] = std::stoi(item.str_values[1]); }
                catch (const std::invalid_argument&) {
                    ModuleBase::WARNING("Input", "out_mat_dh_vl precision must be an integer, using default 8");
                }
                for (size_t i = 2; i < count; ++i)
                    try { para.input.out_mat_dh_vl.push_back(std::stoi(item.str_values[i]) - 1); }
                    catch (const std::invalid_argument&) {
                        ModuleBase::WARNING("Input", "out_mat_dh_vl atom index must be an integer, skipping");
                    }
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_dh_vl enable flag must be 0/1, using default 0");
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_mat_dh_vl[0] && para.input.nspin == 4)
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_dh_vl is not available for nspin = 4");
        };
        sync_intvec(input.out_mat_dh_vl, para.input.out_mat_dh_vl.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_dh_vnl");
        item.annotation = "output nonlocal pseudopotential dH/dR (dV^NL/dR) matrices";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Whether to print files containing the derivatives of the nonlocal pseudopotential matrix dV^NL/dR."
                          "\n\nSee out_mat_dh for format details.";
        item.default_value = "0 8";
        item.unit = "Ry/Bohr";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_dh_vnl[0] = assume_as_boolean(item.str_values[0]);
                para.input.out_mat_dh_vnl[1] = 8;
                if (count >= 2) try { para.input.out_mat_dh_vnl[1] = std::stoi(item.str_values[1]); }
                catch (const std::invalid_argument&) {
                    ModuleBase::WARNING("Input", "out_mat_dh_vnl precision must be an integer, using default 8");
                }
                for (size_t i = 2; i < count; ++i)
                    try { para.input.out_mat_dh_vnl.push_back(std::stoi(item.str_values[i]) - 1); }
                    catch (const std::invalid_argument&) {
                        ModuleBase::WARNING("Input", "out_mat_dh_vnl atom index must be an integer, skipping");
                    }
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_dh_vnl enable flag must be 0/1, using default 0");
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_mat_dh_vnl[0] && para.input.nspin == 4)
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_dh_vnl is not available for nspin = 4");
        };
        sync_intvec(input.out_mat_dh_vnl, para.input.out_mat_dh_vnl.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_dh_vh");
        item.annotation = "output Hartree dH/dR (dV^H/dR) matrices";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Whether to print files containing the derivatives of the Hartree matrix dV^H/dR."
                          "\n\nSee out_mat_dh for format details.";
        item.default_value = "0 8";
        item.unit = "Ry/Bohr";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_dh_vh[0] = assume_as_boolean(item.str_values[0]);
                para.input.out_mat_dh_vh[1] = 8;
                if (count >= 2) try { para.input.out_mat_dh_vh[1] = std::stoi(item.str_values[1]); }
                catch (const std::invalid_argument&) {
                    ModuleBase::WARNING("Input", "out_mat_dh_vh precision must be an integer, using default 8");
                }
                for (size_t i = 2; i < count; ++i)
                    try { para.input.out_mat_dh_vh.push_back(std::stoi(item.str_values[i]) - 1); }
                    catch (const std::invalid_argument&) {
                        ModuleBase::WARNING("Input", "out_mat_dh_vh atom index must be an integer, skipping");
                    }
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_dh_vh enable flag must be 0/1, using default 0");
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_mat_dh_vh[0] && para.input.nspin == 4)
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_dh_vh is not available for nspin = 4");
        };
        sync_intvec(input.out_mat_dh_vh, para.input.out_mat_dh_vh.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_dh_vxc");
        item.annotation = "output exchange-correlation dH/dR (dV^XC/dR) matrices";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Whether to print files containing the derivatives of the XC matrix dV^XC/dR."
                          "\n\nSee out_mat_dh for format details.";
        item.default_value = "0 8";
        item.unit = "Ry/Bohr";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_dh_vxc[0] = assume_as_boolean(item.str_values[0]);
                para.input.out_mat_dh_vxc[1] = 8;
                if (count >= 2) try { para.input.out_mat_dh_vxc[1] = std::stoi(item.str_values[1]); }
                catch (const std::invalid_argument&) {
                    ModuleBase::WARNING("Input", "out_mat_dh_vxc precision must be an integer, using default 8");
                }
                for (size_t i = 2; i < count; ++i)
                    try { para.input.out_mat_dh_vxc.push_back(std::stoi(item.str_values[i]) - 1); }
                    catch (const std::invalid_argument&) {
                        ModuleBase::WARNING("Input", "out_mat_dh_vxc atom index must be an integer, skipping");
                    }
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_dh_vxc enable flag must be 0/1, using default 0");
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_mat_dh_vxc[0] && para.input.nspin == 4)
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_dh_vxc is not available for nspin = 4");
        };
        sync_intvec(input.out_mat_dh_vxc, para.input.out_mat_dh_vxc.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_h_t");
        item.annotation = "legacy alias for out_mat_tk";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Legacy alias for out_mat_tk, which outputs the kinetic energy matrix T(k) for each k-point in the NAO basis. The optional second integer controls text precision. If both out_mat_tk and out_mat_h_t are present, out_mat_tk takes precedence.";
        item.default_value = "0 8";
        item.unit = "Ry";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_h_t[0] = assume_as_boolean(item.str_values[0]);
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_h_t enable flag must be 0/1, using default 0");
            }
            if (count >= 2) try { para.input.out_mat_h_t[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) { /* do nothing */ }
        };
        sync_intvec(input.out_mat_h_t, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_vnlk");
        item.annotation = "output nonlocal pseudopotential Vnl(k) matrix";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Whether to print the nonlocal pseudopotential matrix Vnl(k) for each k-point in the NAO basis, into text files OUT.${suffix}/vnlk*_nao.txt."
                          "\n\nThe optional second integer controls text precision (default 8).";
        item.default_value = "0 8";
        item.unit = "Ry";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_vnlk[0] = assume_as_boolean(item.str_values[0]);
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_vnlk enable flag must be 0/1, using default 0");
            }
            if (count >= 2) try { para.input.out_mat_vnlk[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) { /* do nothing */ }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_mat_vnlk[0] && para.input.nspin == 4)
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_vnlk is not available for nspin = 4");
        };
        sync_intvec(input.out_mat_vnlk, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_h_vnl");
        item.annotation = "legacy alias for out_mat_vnlk";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Legacy alias for out_mat_vnlk, which outputs the nonlocal pseudopotential matrix Vnl(k) for each k-point in the NAO basis. The optional second integer controls text precision. If both out_mat_vnlk and out_mat_h_vnl are present, out_mat_vnlk takes precedence.";
        item.default_value = "0 8";
        item.unit = "Ry";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_h_vnl[0] = assume_as_boolean(item.str_values[0]);
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_h_vnl enable flag must be 0/1, using default 0");
            }
            if (count >= 2) try { para.input.out_mat_h_vnl[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) { /* do nothing */ }
        };
        sync_intvec(input.out_mat_h_vnl, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_vlk");
        item.annotation = "output local pseudopotential Vl(k) matrix";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Whether to print the local pseudopotential matrix Vl(k) for each k-point in the NAO basis, into text files OUT.${suffix}/vlk*_nao.txt."
                          "\n\nThe optional second integer controls text precision (default 8).";
        item.default_value = "0 8";
        item.unit = "Ry";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_vlk[0] = assume_as_boolean(item.str_values[0]);
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_vlk enable flag must be 0/1, using default 0");
            }
            if (count >= 2) try { para.input.out_mat_vlk[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) { /* do nothing */ }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_mat_vlk[0] && para.input.nspin == 4)
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_vlk is not available for nspin = 4");
        };
        sync_intvec(input.out_mat_vlk, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_h_vl");
        item.annotation = "legacy alias for out_mat_vlk";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Legacy alias for out_mat_vlk, which outputs the local pseudopotential matrix Vl(k) for each k-point in the NAO basis. The optional second integer controls text precision. If both out_mat_vlk and out_mat_h_vl are present, out_mat_vlk takes precedence.";
        item.default_value = "0 8";
        item.unit = "Ry";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_h_vl[0] = assume_as_boolean(item.str_values[0]);
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_h_vl enable flag must be 0/1, using default 0");
            }
            if (count >= 2) try { para.input.out_mat_h_vl[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) { /* do nothing */ }
        };
        sync_intvec(input.out_mat_h_vl, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_vhk");
        item.annotation = "output Hartree Vh(k) matrix";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Whether to print the Hartree matrix Vh(k) for each k-point in the NAO basis, into text files OUT.${suffix}/vhk*_nao.txt."
                          "\n\nThe optional second integer controls text precision (default 8).";
        item.default_value = "0 8";
        item.unit = "Ry";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_vhk[0] = assume_as_boolean(item.str_values[0]);
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_vhk enable flag must be 0/1, using default 0");
            }
            if (count >= 2) try { para.input.out_mat_vhk[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) { /* do nothing */ }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_mat_vhk[0] && para.input.nspin == 4)
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_vhk is not available for nspin = 4");
        };
        sync_intvec(input.out_mat_vhk, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_h_vh");
        item.annotation = "legacy alias for out_mat_vhk";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Legacy alias for out_mat_vhk, which outputs the Hartree matrix Vh(k) for each k-point in the NAO basis. The optional second integer controls text precision. If both out_mat_vhk and out_mat_h_vh are present, out_mat_vhk takes precedence.";
        item.default_value = "0 8";
        item.unit = "Ry";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_h_vh[0] = assume_as_boolean(item.str_values[0]);
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_h_vh enable flag must be 0/1, using default 0");
            }
            if (count >= 2) try { para.input.out_mat_h_vh[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) { /* do nothing */ }
        };
        sync_intvec(input.out_mat_h_vh, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_vxck");
        item.annotation = "output exchange-correlation Vxc(k) matrix";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Whether to print the exchange-correlation matrix Vxc(k) for each k-point in the NAO basis, into text files OUT.${suffix}/vxck*_nao.txt."
                          "\n\nThe optional second integer controls text precision (default 8).";
        item.default_value = "0 8";
        item.unit = "Ry";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_vxck[0] = assume_as_boolean(item.str_values[0]);
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_vxck enable flag must be 0/1, using default 0");
            }
            if (count >= 2) try { para.input.out_mat_vxck[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) { /* do nothing */ }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_mat_vxck[0] && para.input.nspin == 4)
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_vxck is not available for nspin = 4");
        };
        sync_intvec(input.out_mat_vxck, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_h_vxc");
        item.annotation = "legacy alias for out_mat_vxck";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Legacy alias for out_mat_vxck, which outputs the exchange-correlation matrix Vxc(k) for each k-point in the NAO basis. The optional second integer controls text precision. If both out_mat_vxck and out_mat_h_vxc are present, out_mat_vxck takes precedence.";
        item.default_value = "0 8";
        item.unit = "Ry";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_h_vxc[0] = assume_as_boolean(item.str_values[0]);
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_h_vxc enable flag must be 0/1, using default 0");
            }
            if (count >= 2) try { para.input.out_mat_h_vxc[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) { /* do nothing */ }
        };
        sync_intvec(input.out_mat_h_vxc, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_exxk");
        item.annotation = "output exact-exchange Vexx(k) matrix";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Whether to print the exact-exchange matrix Vexx(k) for each k-point in the NAO basis, into text files OUT.${suffix}/vexxk*_nao.txt."
                          "\n\nThe optional second integer controls text precision (default 8). Only available for gamma-only calculations with exact exchange enabled.";
        item.default_value = "0 8";
        item.unit = "Ry";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_exxk[0] = assume_as_boolean(item.str_values[0]);
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_exxk enable flag must be 0/1, using default 0");
            }
            if (count >= 2) try { para.input.out_mat_exxk[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) { /* do nothing */ }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_mat_exxk[0] && para.input.nspin == 4)
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_exxk is not available for nspin = 4");
        };
        sync_intvec(input.out_mat_exxk, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_h_exx");
        item.annotation = "legacy alias for out_mat_exxk";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Legacy alias for out_mat_exxk, which outputs the exact-exchange matrix Vexx(k) for each k-point in the NAO basis. The optional second integer controls text precision. If both out_mat_exxk and out_mat_h_exx are present, out_mat_exxk takes precedence.";
        item.default_value = "0 8";
        item.unit = "Ry";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            try {
                para.input.out_mat_h_exx[0] = assume_as_boolean(item.str_values[0]);
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_h_exx enable flag must be 0/1, using default 0");
            }
            if (count >= 2) try { para.input.out_mat_h_exx[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) { /* do nothing */ }
        };
        sync_intvec(input.out_mat_h_exx, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_exx");
        item.annotation = "output Hexx(R) CSR matrix for EXX restart";
        item.category = "Output information";
        item.type = R"(Boolean \[Integer\](optional))";
        item.description = "Whether to write the exact-exchange Hamiltonian matrix Hexx(R) in CSR text format, together with the EXX energy embedded in the file header, into OUT.${suffix}/hrs{is}_exx.csr (one file per spin channel, is = 1, 2, ...). The optional second integer controls the text precision (default 16). This output is the counterpart read back by init_exx = file. Like the other out_mat_* outputs it follows out_freq_ion and out_app_flag: out_app_flag = 2 inserts a g{step} index before _exx.csr, and out_app_flag = 1 appends later ionic steps to the same file. It only takes effect for LCAO calculations with exact exchange (dft_functional / xc_functional selects a hybrid functional)."
                          "\n\n[NOTE] With positive out_freq_ion, an off-cadence final geometry is not written to the EXX file, while the automatic charge checkpoint can advance to that geometry. To obtain matching geometry, charge and EXX snapshots for NSCF, set out_freq_ion = 0 so the final geometry is written.";
        item.default_value = "0 16";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_exx needs at least 1 value (0/1)");
            }
            try {
                para.input.out_mat_exx[0] = assume_as_boolean(item.str_values[0]);
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_exx enable flag must be 0/1, using default 0");
            }
            if (count >= 2) try { para.input.out_mat_exx[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) { /* do nothing */ }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_mat_exx[0] && para.input.out_mat_exx[1] <= 0)
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_exx precision must be positive");
        };
        sync_intvec(input.out_mat_exx, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_ds");
        item.annotation = "output of derivative of S(R) matrix";
        item.category = "Output information";
        item.type = R"(Boolean \[Integer\](optional))";
        item.description = "Whether to print files containing the derivatives of the overlap matrix. The optional second parameter controls text output precision. The format will be the same as the overlap matrix as mentioned in out_mat_dh. The name of the files will be dsrx_nao.csr, dsry_nao.csr and dsrz_nao.csr (a g{step} index is inserted when out_app_flag = 2); the output is spin-independent. Also controlled by out_freq_ion and out_app_flag. This feature can be used with calculation get_s."
                          "\n\n[NOTE] In the 3.10-LTS version, the file name is data-dSRx-sparse_SPIN0.csr and so on.";
        item.default_value = "False 8";
        item.unit = "1/Bohr";
        item.set_availability("basis_type==lcao and gamma_only==0");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_mat_ds needs at least 1 value");
            try {
                para.input.out_mat_ds[0] = assume_as_boolean(item.str_values[0]);
                para.input.out_mat_ds[1] = 8;
                if (count >= 2) try { para.input.out_mat_ds[1] = std::stoi(item.str_values[1]); }
                catch (const std::invalid_argument& e) {
                    ModuleBase::WARNING("Input", "out_mat_ds precision must be an integer, using default 8");
                }
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_ds enable flag must be 0/1, using default 0");
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_mat_ds[0] && para.input.nspin == 4)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_ds is not available for nspin = 4");
            }
        };
        sync_intvec(input.out_mat_ds, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_xc");
        item.annotation = "output exchange-correlation matrix in KS-orbital representation";
        item.category = "Output information";
        item.type = R"(Boolean \[Integer\](optional))";
        item.description = "Write exchange-correlation matrices in the Kohn-Sham orbital basis and their diagonal expectation values. The diagonal energies are saved in OUT.${suffix}/eband_vxc.txt. When out_app_flag = 2 the energy files carry a g{step} suffix (for example eband_vxcg2.txt) and the full matrices are written to OUT.${suffix}/MAT/, while modes 0/1 reuse the fixed names (mode 0 truncates, mode 1 appends one frame per written step). When EXX is calculated, its local and EXX contributions are also saved as eband_vxc_local.txt and eband_vxc_exx.txt in the same directory. The full MO-basis matrices are named vxcmok{ik}s{spin}_nao.txt, where ik is the one-based k-point index and spin is omitted for nspin = 1; with gamma_only the k-point index is dropped (vxcmo_nao.txt). With basis_type = lcao_in_pw the matrices and eband_vxc*.txt files are written once to the MAT directory (OUT.${suffix}/MAT/ when out_app_flag = 2, else OUT.${suffix}/), as fixed names without a g{step} suffix: vxc_nao.txt for Gamma-only, vxck{ik}_nao.txt for multi-k (spin-resolved as vxck{ik}s{spin}_nao.txt for nspin = 2). Each energy file begins with nk, nspin, and nbands, followed by nk*nspin*nbands rows of energies in Hartree and eV. The optional second integer controls the precision of the MO-basis matrices (vxcmok*_nao.txt) and defaults to 8; the eband_vxc*.txt energy files keep their full precision."
                          "\n\n[NOTE] In the 3.10-LTS version, the file name is k-$k-Vxc and so on.";
        item.default_value = "False 8";
        item.unit = "Ry";
        item.set_availability("basis_type in [lcao, lcao_in_pw]");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_mat_xc needs at least 1 value");
            }
            try
            {
                para.input.out_mat_xc[0] = assume_as_boolean(item.str_values[0]);
                para.input.out_mat_xc[1] = 8;
                if (count >= 2) try { para.input.out_mat_xc[1] = std::stoi(item.str_values[1]); }
                catch (const std::exception& e) {
                    ModuleBase::WARNING("Input", "out_mat_xc precision must be an integer, using default 8");
                }
            }
            catch (const std::exception& e) {
                ModuleBase::WARNING("Input", "out_mat_xc enable flag must be 0/1, using default 0");
            }
        };
        sync_intvec(input.out_mat_xc, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_xc2");
        item.annotation = "output exchange-correlation matrix in NAO representation";
        item.category = "Output information";
        item.type = R"(Boolean \[Integer\](optional))";
        item.description = "Whether to print the exchange-correlation matrices in numerical orbital representation: in CSR format in the directory OUT.${suffix}. The name of the files will be vxcrs1_nao.csr and so on, with a one-based spin index. The matrix is a final-step snapshot, so no g{step} suffix is added."
                          "\n\n[NOTE] In the 3.10-LTS version, the file name is Vxc_R_spin$s and so on.";
        item.default_value = "False 8";
        item.unit = "Ry";
        item.set_availability("basis_type==lcao");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_mat_xc2 needs at least 1 value");
            try {
                para.input.out_mat_xc2[0] = assume_as_boolean(item.str_values[0]);
                para.input.out_mat_xc2[1] = 8;
                if (count >= 2) try { para.input.out_mat_xc2[1] = std::stoi(item.str_values[1]); }
                catch (const std::invalid_argument& e) {
                    ModuleBase::WARNING("Input", "out_mat_xc2 precision must be an integer, using default 8");
                }
            }
            catch (const std::invalid_argument& e) {
                ModuleBase::WARNING("Input", "out_mat_xc2 enable flag must be 0/1, using default 0");
            }
        };
        sync_intvec(input.out_mat_xc2, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_l");
        item.annotation = "output the expectation values of angular momentum operators";
        item.category = "Output information";
        item.type = R"(Boolean \[Integer\](optional))";
        item.description = "Whether to print the expectation value of the angular momentum operators Lx, Ly and Lz in the basis of the localized atomic orbitals. The three components are written as sparse matrices into lrx_nao.csr, lry_nao.csr and lrz_nao.csr (or lrxg{step+1}_nao.csr etc. when out_app_flag = 2), using the same self-describing header and CSR layout as the H(R)/S(R) output, so the values are indexed by the global NAO orbital indices. Because the NAO basis functions are real, every matrix element is purely imaginary: the files store only the imaginary part of the matrix element, and its real part is identically zero. This output is not supported for nspin = 4; an INPUT file that enables out_mat_l with nspin = 4 is rejected during parameter parsing. It is also honored when calculation = get_s, where the matrices are built directly from the orbital tables without an SCF cycle. The second integer controls the precision of the output.";
        item.default_value = "False 8";
        item.unit = "";
        item.set_availability("basis_type==lcao");
            item.read_value = [](const Input_Item& item, Parameter& para) {
                const size_t count = item.get_size();
                if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_mat_l needs at least 1 value");
                para.input.out_mat_l[0] = assume_as_boolean(item.str_values[0]);
            para.input.out_mat_l[1] = 8;
            if (count >= 2) try { para.input.out_mat_l[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) {/* do nothing */}
        };
        sync_intvec(input.out_mat_l, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_mat_p");
        item.annotation = "output the momentum operator matrices in the local basis";
        item.category = "Output information";
        item.type = R"(Boolean \[Integer\](optional))";
        item.description = "Whether to print the momentum operator matrices px, py and pz in the basis of the localized atomic orbitals, including the nonlocal pseudopotential commutator term i[V_nl, r]. The three components are written as sparse matrices into prx_nao.csr, pry_nao.csr and prz_nao.csr (or prxg{step+1}_nao.csr etc. when out_app_flag = 2), using the same self-describing header and CSR layout as the H(R)/S(R) output. Because the NAO basis functions are real, every matrix element is purely imaginary: the files store the complex element with its real part identically zero. This output is not supported for nspin = 4; an INPUT file that enables out_mat_p with nspin = 4 is rejected during parameter parsing. The second integer controls the precision of the output.";
        item.default_value = "False 8";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_mat_p needs at least 1 value");
            para.input.out_mat_p[0] = assume_as_boolean(item.str_values[0]);
            para.input.out_mat_p[1] = 8;
            if (count >= 2) try { para.input.out_mat_p[1] = std::stoi(item.str_values[1]); }
            catch (const std::invalid_argument&) { /* do nothing */ }
            catch (const std::out_of_range&) {/* do nothing */}
        };
        sync_intvec(input.out_mat_p, 2, 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_xc_r");
        item.annotation = "if >=0, output the derivatives of exchange correlation in realspace, second parameter controls the precision";
        item.category = "Output information";
        item.type = R"(Integer \[Integer\](optional))";
        item.description = R"(The first integer controls whether to output the exchange-correlation (in Bohr^-3) on real space grids using Libxc:
* 0: rho, amag, sigma, exc
* 1: vrho, vsigma
* 2: v2rho2, v2rhosigma, v2sigma2
* 3: v3rho3, v3rho2sigma, v3rhosigma2, v3sigma3
* 4: v4rho4, v4rho3sigma, v4rho2sigma2, v4rhosigma3, v4sigma4 The meaning of the files is presented in Libxc

The files are written to OUT.${suffix}/CHG/ when out_app_flag = 2 and to OUT.${suffix}/ otherwise, as xc_<quantity>[<channel>][g{step}].cube, where <channel> depends on the quantity:
* scalar quantities (exc, amag) carry no channel suffix, for example xc_exc.cube;
* spin-resolved rho and vrho carry _s{spin} with the one-based spin index, for example xc_rho_s1.cube;
* density-gradient channels carry their Libxc component tuple joined by "_": _00/_01/_11 for sigma, vsigma and v2rho2, _0_00 for v2rhosigma, _00_00 for v2sigma2, and the analogous multi-segment tuples for the mixed v3* and v4* quantities, for example xc_v2rhosigma_0_00.cube and xc_v3rhosigma2_0_00_01.cube.
Each file is a standard Gaussian cube file whose header carries the one-based ionic step as "Ionic_Step N"; with out_app_flag = 2 the g{step} suffix selects one file per written step, and with out_app_flag = 1 every written step appends one complete cube frame while the first written step truncates the file.

The second integer controls the precision of the charge density output, if not given, will use 3 as default.

The circle order of the charge density on real space grids is: x is the outer loop, then y and finally z (z is moving fastest).)";
        item.default_value = "-1 3";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count >= 1)
            {
                para.input.out_xc_r[0] = std::stoi(item.str_values[0]);
            }
            if (count >= 2)
            {
                para.input.out_xc_r[1] = std::stoi(item.str_values[1]);
            }
        };
        // check value
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_xc_r[0] >= 0)
            {
#ifndef __LIBXC
                ModuleBase::WARNING_QUIT("ReadInput", "INPUT out_xc_r is only aviailable with Libxc");
#endif
            }
        };
        sync_intvec(input.out_xc_r, 2, -1);
        this->add_item(item);
    }
    {
        Input_Item item("out_eband");
        item.annotation = "output the band energy terms separately";
        item.category = "Output information";
        item.type = "Boolean";
        item.description = "Whether to print the band-decomposed energy of each Hamiltonian term in the files eband_kin.txt, eband_vl.txt, eband_vnl.txt, eband_hart.txt and eband_vxc.txt under the output directory. With out_app_flag = 2 each written step gets its own file with a g{step} suffix (for example eband_king2.txt), while modes 0/1 reuse the fixed names (mode 0 truncates, mode 1 appends one frame per written step). Each file starts with comment lines giving the ABACUS version, the timestamp, the ionic step and total energy, the expectation-value formula, and the units. The terms include the kinetic, pseudopotential (local + nonlocal), Hartree and exchange-correlation (including exact exchange if calculated).";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.out_eband);
        this->add_item(item);
    }
    {
        Input_Item item("out_eband_terms");
        item.annotation = "legacy alias for out_eband";
        item.category = "Output information";
        item.type = "Boolean";
        item.description = "Legacy alias for out_eband, which outputs the band-decomposed energy of each Hamiltonian term. If both out_eband and out_eband_terms are present, out_eband takes precedence.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.out_eband_terms_compat = assume_as_boolean(item.str_values[0]);
        };
        add_bool_bcast(input.out_eband_terms_compat);
        this->add_item(item);
    }
    {
        Input_Item item("out_hsr_npz");
        item.annotation = "legacy alias for H(R) and S(R) NPZ output";
        item.category = "Output information";
        item.type = "Boolean";
        item.description = "Legacy alias for out_hsr 3, writing hrs1_nao.npz, hrs2_nao.npz when needed, and sr_nao.npz. If both out_hsr and out_hsr_npz are present, out_hsr takes precedence."
                          "\n\nFor gamma-only calculations, the internal real-space contributions are folded into a single R = (0, 0, 0) block. This folded result cannot recover the original R-resolved contributions or interpolate arbitrary k points.";
        item.default_value = "False";
        item.unit = "Ry";
        item.set_availability("basis_type==lcao");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_hsr_npz needs at least 1 value");
            para.input.out_hsr_npz = assume_as_boolean(item.str_values[0]);
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_hsr_npz)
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
        Input_Item item("out_dm_npz");
        item.annotation = "deprecated alias for out_dmr 2 (DM(R) in npz format)";
        item.category = "Output information";
        item.type = "Boolean";
        item.description = "Deprecated alias for writing DM(R) in npz format. Use out_dmr 2 instead. When out_dmr is not set explicitly, this flag is mapped to out_dmr with format 2; if both are present, out_dmr takes precedence. This feature does not work for gamma-only calculations.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao and gamma_only==0");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count < 1) ModuleBase::WARNING_QUIT("ReadInput", "out_dm_npz needs at least 1 value");
            para.input.out_dm_npz_compat = assume_as_boolean(item.str_values[0]);
        };
        add_bool_bcast(input.out_dm_npz_compat);
        this->add_item(item);
    }
    {
        Input_Item item("out_mul");
        item.annotation = "mulliken charge or not";
        item.category = "Output information";
        item.type = "Boolean";
        item.description = "Whether to print the Mulliken population analysis result into OUT.${suffix}/mulliken.txt. In molecular dynamics calculations, the output frequency is controlled by out_freq_ion.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.out_mul);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.basis_type == "pw" && para.input.out_mul)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_mul is only for lcao");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("out_app_flag");
        item.annotation = "output directory layout and append behavior "
                          "during multi-step calculations (0/1/2)";
        item.category = "Output information";
        item.type = "Integer";
        item.description = R"(Controls output file organization during multi-step calculations (MD, relax, RT-TDDFT). The directory routing applies to both LCAO and PW basis calculations.
* 0: Write directly to the OUT directory under a fixed filename. Every write truncates the previous content, so only the most recently written step is kept on disk. out_freq_ion only controls how often a write happens; it does not change the number of fixed-name files (default, disk-friendly). MD periodic structure frames overwrite STRU in this mode.
* 1: Reuse fixed filenames across steps: text outputs append new records, cube outputs accumulate one frame per written step
  In mode 1 the first output step of a fresh (non-restart) run truncates the fixed-name file so a rerun does not keep stale records from a previous run; later steps and restarted runs keep appending.
* 2: Write to subdirectory (STRUC/ for structure files, PSI/, CHG/, POT/, ELF/, DOS/, DIP/, OCC/, MAT/, BANDS/), output data files carry a g{step} suffix (structures use STRU{istep})
RT-TDDFT time-series outputs (`current_tot.txt`, `current_s[spin]k[kpoint].txt`, `efield_total.txt`, `efield_[index].txt`, `vector_pot.txt`, and the spin-current/magnetization files) are exempt from these modes: they keep a fixed filename in OUT.{suffix}/ and append one record per completed electronic step, independently of out_freq_ion.
For MD periodic ABACUS STRU frames, modes 0 and 1 both use STRU (overwritten or appended respectively), while mode 2 writes numbered files under STRUC/. With out_stru=2, MD writes CIF geometry instead: modes 0 and 1 overwrite STRU.cif and mode 2 writes numbered STRU{istep}.cif files. MD also writes STRU_FINAL or STRU_FINAL.cif when out_stru is positive, and a separate STRU_restart checkpoint according to md_restartfreq; see out_stru.
The legacy Boolean spellings (true/false, yes/no, on/off, t/f, y/n, and the dotted forms) are still accepted: true maps to mode 1 and preserves the old append behavior; false maps to mode 0, which now overwrites a fixed file instead of the old g{step} per-step files, so use mode 2 to reproduce that old behavior.
For more information, refer to the documentation of out_mat_r, out_hsr, out_mat_t, out_mat_dh, out_hsk, out_wfc_lcao, out_chg, out_pot, out_elf, out_dos, out_dipole, out_stru.)";
        item.default_value = "0";
        item.unit = "";
        // out_app_flag applies to both LCAO and PW bases, and gamma-only runs
        // follow the same directory routing rules as multi-k runs. An empty
        // availability expression means "always available".
        item.set_availability("");
        // Keep the previously accepted Boolean spellings working: the legacy
        // parser treated out_app_flag as a Boolean, so INPUT files containing
        // "true"/"false"/"yes"/"no"/"on"/"off" (case-insensitive) must keep
        // parsing instead of reaching std::stoi and throwing.
        item.read_value = [](const Input_Item& item, Parameter& para) {
            try
            {
                para.input.out_app_flag = std::stoi(item.str_values[0]);
            }
            catch (const std::invalid_argument&)
            {
                para.input.out_app_flag = assume_as_boolean(item.str_values[0]) ? 1 : 0;
            }
            catch (const std::out_of_range&)
            {
                para.input.out_app_flag = assume_as_boolean(item.str_values[0]) ? 1 : 0;
            }
        };
        sync_int(input.out_app_flag);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_app_flag < 0 || para.input.out_app_flag > 2)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "out_app_flag should be 0, 1, or 2");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("out_element_info");
        item.annotation = "output (projected) wavefunction of each element";
        item.category = "Output information";
        item.type = "Boolean";
        item.description = "Whether to print element information into files in the directory OUT.{element_label}, including pseudopotential and orbital information of the element (in atomic Ryberg units).";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.out_element_info);
        this->add_item(item);
    }
    {
        Input_Item item("rpa");
        item.annotation = "true:generate output files used in rpa calculation; "
                          "false:(default)";
        item.category = "Output information";
        item.type = "Boolean";
        item.description = "Generate output files used in rpa calculations."
                          "\n\n[NOTE] If symmetry is set to 1, additional files containing the necessary information for "
                          "exploiting symmetry in the subsequent rpa calculation will be output: "
                          "irreducible_sector.txt, symrot_k.txt and symrot_R.txt.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.rpa);
        this->add_item(item);
    }
    {
        Input_Item item("rpa_out_vel");
        item.annotation = "whether to output velocity matrix for librpa";
        item.category = "Output information";
        item.type = "Boolean";
        item.description = " Velocity matrix in KS basis (in unit of eV *Angstrom). Loop layer: spin -> k -> direction -> KS_basis1 -> KS_basis2.";
        item.default_value = "False";
        item.unit = "eV * A";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.rpa_out_vel);
        this->add_item(item);
    }
    {
        Input_Item item("rpa_outdir");
        item.annotation = "output directory for librpa";
        item.category = "Output information";
        item.type = "String";
        item.description = "The directory to save files for LibRPA. By default the files are written "
                          "to the librpa directory of the ABACUS output directory (OUT.<suffix>/librpa/).";
        item.default_value = "\"\"";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_string(input.rpa_outdir);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            // An empty value selects the librpa directory of the output directory.
            if (para.input.rpa_outdir.empty())
            {
                para.input.rpa_outdir = "OUT." + para.input.suffix + "/librpa";
            }
            para.input.rpa_outdir = to_dir(para.input.rpa_outdir);
        };
        this->add_item(item);
    }
    {
        Input_Item item("out_librpa_ver");
        item.domain.set_choices({"0", "1"});
        item.annotation = "LibRPA output reader version";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Select the LibRPA file protocol: 0 for legacy text output and 1 for reader-v1 output. Reader-v1 supports symmetry-reduced Monkhorst-Pack grids and requires a uniform Monkhorst-Pack KPT grid.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_int(input.out_librpa_ver);
        this->add_item(item);
    }
    {
        Input_Item item("out_pchg");
        item.annotation = "specify the bands to be calculated for the partial (band-decomposed) charge densities";
        item.category = "Output information";
        item.type = "String";
        item.description = R"(Selects electronic states for partial (band-decomposed) charge-density output using a space-separated string of `0`s and `1`s, where `1` selects a state and `0` skips it. Repetition follows the `ocp_set` syntax, for example `1 4*0 5*1 0`; the expanded list must not exceed `nbands`. Each output represents a complete one-particle state. The spin degeneracy is 2 for `nspin=1` and 1 for `nspin=2` or `nspin=4`. For `nspin=1`, `s1` contains the charge density. For `nspin=2`, `s1` and `s2` contain the spin-up and spin-down charge densities, respectively. For `nspin=4`, `s1`, `s2`, `s3`, and `s4` respectively contain $\rho_0$, $m_x$, $m_y$, and $m_z$. With `if_separate_k=true`, files are named `pchgi[state]s[component]k[kpoint].cube`; otherwise, the weighted k-point sum is named `pchgi[state]s[component].cube`.

For PW calculations with ultrasoft pseudopotentials (USPP), the single-state valence density includes the augmentation contribution:

$$
\rho_{n\boldsymbol{k}}(\boldsymbol{r})=\left\vert\tilde{\psi}_{n\boldsymbol{k}}(\boldsymbol{r})\right\vert^2+\sum_{Iij}Q_{ij}^{I}(\boldsymbol{r})\Braket{\tilde{\psi}_{n\boldsymbol{k}} | \beta_i^I}\Braket{\beta_j^I | \tilde{\psi}_{n\boldsymbol{k}}}.
$$

Here $\tilde{\psi}$ is the pseudo-wavefunction, $\beta_i^I$ are the atomic projectors, and $Q_{ij}^I$ are the augmentation functions. Each separate-k output has a cell integral equal to the spin degeneracy. The merged output uses k-point weights including spin degeneracy, and its integral equals their sum for the corresponding spin channel.

[NOTE] Enabling symmetry may produce unintended partial charge densities because of reduced k-point weights and real-space symmetry operations. If the desired symmetry treatment is uncertain, set `symmetry = -1`. Use the same symmetry setting as in the SCF calculation. In PW calculations each write follows `out_freq_ion` (in RT-TDDFT the counter is the completed electronic step). `out_app_flag=0` overwrites the fixed filename, `1` appends one complete cube frame per written step, and `2` adds a `g[step]` suffix, for example `pchgi1s1k1g2.cube`.)";
        item.default_value = "none";
        item.unit = "";
        item.set_availability("basis_type==pw or (basis_type==lcao and calculation==get_pchg)");
        item.read_value
            = [](const Input_Item& item, Parameter& para) { parse_expression(item.str_values, para.input.out_pchg); };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.basis_type == "pw" && para.input.calculation == "nscf" && para.input.mem_saver == 1
                && !para.input.out_pchg.empty())
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                        "out_pchg is incompatible with mem_saver=1 in PW NSCF calculations: "
                                        "wavefunctions are overwritten between k points. Set mem_saver=0 for this output.");
            }
        };
        item.get_final_value = [](Input_Item& item, const Parameter& para) {
            if (item.is_read())
            {
                item.final_value.str(longstring(item.str_values));
            }
        };
        add_intvec_bcast(input.out_pchg, para.input.out_pchg.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_wfc_norm");
        item.annotation = "specify the bands to be calculated for the norm of wavefunctions";
        item.category = "Output information";
        item.type = "String";
        item.description = R"(Selects electronic states for real-space wavefunction-modulus output using the selection syntax of `out_pchg`. Each output contains single-particle wavefunction amplitudes. In PW calculations, norm-conserving pseudo-wavefunctions satisfy $\Braket{\psi_{n\boldsymbol{k}} | \psi_{n\boldsymbol{k}}}=1$, while USPP pseudo-wavefunctions satisfy $\Braket{\tilde{\psi}_{n\boldsymbol{k}} | \hat{S} | \tilde{\psi}_{n\boldsymbol{k}}}=1$, where $\hat{S}=1+\sum_{Iij}q_{ij}^I\Ket{\beta_i^I}\Bra{\beta_j^I}$ is the USPP overlap operator, $q_{ij}^I=\int Q_{ij}^I(\boldsymbol{r})\,\mathrm{d}\boldsymbol{r}$, and $\beta_i^I$ are the atomic projectors. For `nspin=1`, `s1` contains the wavefunction modulus. For `nspin=2`, `s1` and `s2` contain the spin-up and spin-down wavefunction moduli, respectively. For `nspin=4`, `s1` contains the total spinor modulus. Files are named `wfi[state]s[spin]k[kpoint].cube`. In PW calculations each write follows `out_freq_ion` (in RT-TDDFT the counter is the completed electronic step). `out_app_flag=0` overwrites the fixed filename, `1` appends one complete cube frame per written step, and `2` adds a `g[step]` suffix, for example `wfi1s1k1g2.cube`.)";
        item.default_value = "none";
        item.unit = "";
        item.set_availability("basis_type==pw or (basis_type==lcao and calculation==get_wf)");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.out_wfc_norm);
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.basis_type == "pw" && para.input.calculation == "nscf" && para.input.mem_saver == 1
                && !para.input.out_wfc_norm.empty())
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                        "out_wfc_norm is incompatible with mem_saver=1 in PW NSCF calculations: "
                                        "wavefunctions are overwritten between k points. Set mem_saver=0 for this output.");
            }
        };
        item.get_final_value = [](Input_Item& item, const Parameter& para) {
            if (item.is_read())
            {
                item.final_value.str(longstring(item.str_values));
            }
        };
        add_intvec_bcast(input.out_wfc_norm, para.input.out_wfc_norm.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("out_wfc_re_im");
        item.annotation = "specify the bands to be calculated for the real and imaginary parts of wavefunctions";
        item.category = "Output information";
        item.type = "String";
        item.description = R"(Selects electronic states for real-space wavefunction real- and imaginary-part output using the selection syntax of `out_pchg`. Each output contains single-particle wavefunction amplitudes. In PW calculations, norm-conserving pseudo-wavefunctions satisfy $\Braket{\psi_{n\boldsymbol{k}} | \psi_{n\boldsymbol{k}}}=1$, while USPP pseudo-wavefunctions satisfy $\Braket{\tilde{\psi}_{n\boldsymbol{k}} | \hat{S} | \tilde{\psi}_{n\boldsymbol{k}}}=1$, where $\hat{S}=1+\sum_{Iij}q_{ij}^I\Ket{\beta_i^I}\Bra{\beta_j^I}$ is the USPP overlap operator, $q_{ij}^I=\int Q_{ij}^I(\boldsymbol{r})\,\mathrm{d}\boldsymbol{r}$, and $\beta_i^I$ are the atomic projectors. For `nspin=1`, `s1` contains the wavefunction. For `nspin=2`, `s1` and `s2` contain the spin-up and spin-down wavefunctions, respectively. For `nspin=4`, `s1` and `s2` contain the upper and lower spinor components, respectively. Files are named `wfi[state]s[spin]k[kpoint][re/im].cube`. In PW calculations each write follows `out_freq_ion` (in RT-TDDFT the counter is the completed electronic step). `out_app_flag=0` overwrites the fixed filename, `1` appends one complete cube frame per written step, and `2` adds a `g[step]` suffix, for example `wfi1s1k1reg2.cube`.)";
        item.default_value = "none";
        item.unit = "";
        item.set_availability("basis_type==pw or (basis_type==lcao and calculation==get_wf)");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.out_wfc_re_im);
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.basis_type == "pw" && para.input.calculation == "nscf" && para.input.mem_saver == 1
                && !para.input.out_wfc_re_im.empty())
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                        "out_wfc_re_im is incompatible with mem_saver=1 in PW NSCF calculations: "
                                        "wavefunctions are overwritten between k points. Set mem_saver=0 for this output.");
            }
        };
        item.get_final_value = [](Input_Item& item, const Parameter& para) {
            if (item.is_read())
            {
                item.final_value.str(longstring(item.str_values));
            }
        };
        add_intvec_bcast(input.out_wfc_re_im, para.input.out_wfc_re_im.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("if_separate_k");
        item.annotation = "specify whether to write the partial charge densities for all k-points to individual files "
                          "or merge them";
        item.category = "Output information";
        item.type = "Boolean";
        item.description
            = "Specifies whether to write partial charge densities for individual k-points or merge them.";
        item.default_value = "false";
        item.unit = "";
        item.set_availability("(basis_type==pw and out_pchg!=none) or (basis_type==lcao and calculation==get_pchg and gamma_only==0)");
        read_sync_bool(input.if_separate_k);
        this->add_item(item);
    }
    {
        Input_Item item("out_elf");
        item.annotation = "> 0 output electron localization function (ELF) for selected electron steps"
                          ", second parameter controls the precision, default is 3.";
        item.category = "Output information";
        item.type = R"(Integer \[Integer\](optional))";
        item.description = R"(Whether to output the electron localization function (ELF) in the folder `OUT.${suffix}`. The files are named as
* nspin = 1:
    * elftot.cube: ${\rm{ELF}} = \frac{1}{1+\chi^2}$, $\chi = \frac{\frac{1}{2}\sum_{i}{f_i |\nabla\psi_{i}|^2} - \frac{|\nabla\rho|^2}{8\rho}}{\frac{3}{10}(3\pi^2)^{2/3}\rho^{5/3}}$;
* nspin = 2:
    * elfs1.cube, elfs2.cube: ${\rm{ELF}}_\sigma = \frac{1}{1+\chi_\sigma^2}$, $\chi_\sigma = \frac{\frac{1}{2}\sum_{i}{f_i |\nabla\psi_{i,\sigma}|^2} - \frac{|\nabla\rho_\sigma|^2}{8\rho_\sigma}}{\frac{3}{10}(6\pi^2)^{2/3}\rho_\sigma^{5/3}}$;
    * elftot.cube: ${\rm{ELF}} = \frac{1}{1+\chi^2}$, $\chi = \frac{\frac{1}{2}\sum_{i,\sigma}{f_i |\nabla\psi_{i,\sigma}|^2} - \sum_{\sigma}{\frac{|\nabla\rho_\sigma|^2}{8\rho_\sigma}}}{\sum_{\sigma}{\frac{3}{10}(6\pi^2)^{2/3}\rho_\sigma^{5/3}}}$;
* nspin = 4 (noncollinear):
    * elftot.cube: ELF for total charge density, ${\rm{ELF}} = \frac{1}{1+\chi^2}$, $\chi = \frac{\frac{1}{2}\sum_{i}{f_i |\nabla\psi_{i}|^2} - \frac{|\nabla\rho|^2}{8\rho}}{\frac{3}{10}(3\pi^2)^{2/3}\rho^{5/3}}$

With `out_app_flag=0` the fixed-name files (`elftot.cube`, `elfs1.cube`) are truncated and overwritten at every write.
With `out_app_flag=1` the geometry step suffix is omitted and the same ELF files accumulate one complete cube frame per written ionic step (`Ionic_Step {#}` as the first comment line, one-based); the first written step truncates them.
With `out_app_flag=2`, every written step gets its own suffixed file (e.g., `elftotg1.cube`, `elfs1g1.cube`) routed to the `ELF/` subdirectory.

The second integer controls the precision of the kinetic energy density output, if not given, will use 3 as default. For purpose restarting from this file and other high-precision involved calculation, recommend to use 10.

In molecular dynamics calculations, the output frequency is controlled by out_freq_ion.)";
        item.default_value = "0 3";
        item.unit = "";
        item.set_availability("esolver_type in [ksdft, ofdft]");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count >= 1)
            {
                para.input.out_elf[0] = std::stoi(item.str_values[0]);
            }
            if (count >= 2)
            {
                para.input.out_elf[1] = std::stoi(item.str_values[1]);
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_elf[0] > 0 && para.input.esolver_type != "ksdft" && para.input.esolver_type != "ofdft" && para.input.esolver_type != "tddft")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "ELF is only available for ksdft, ofdft and tddft");
            }
        };
        sync_intvec(input.out_elf, 2, 0);
        this->add_item(item);
    }
    {
        // refactored from the removal of wannier input file, ISSUE 6469
        Input_Item item("out_spillage");
        item.annotation = "output spillage of wavefunctions. This parameter only accepts 0 or 2.";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "This output is only intentively needed by the ABACUS numerical atomic orbital generation workflow. This parameter is used to control whether to output the overlap integrals between truncated spherical Bessel functions (TSBFs) and plane-wave basis expanded wavefunctions (named as OVERLAP_Q), and between TSBFs (named as OVERLAP_Sq), also their first order derivatives. The output files are named starting with orb_matrix. A value of 2 would enable the output.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==ksdft and basis_type==pw");
        read_sync_int(input.out_spillage);
        this->add_item(item);
    }
    {
        Input_Item item("out_dipole");
        item.annotation = "output dipole or not";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Boolean";
        item.description = R"(Output the electronic dipole moment to `OUT.{suffix}/dipole_s[spin].txt`. In Hartree atomic units,

$$\boldsymbol{P}(t)=-\int_{\Omega}\boldsymbol{r}\,\rho(\boldsymbol{r},t)\,\mathrm{d}^3r,$$

where the integral is over the simulation cell and $\rho$ is the electron number density. For `nspin=2`, the two spin channels are written separately; for `nspin=1` or `4`, a single file contains the dipole of the total electron density.

Each row contains the step index followed by $P_x$, $P_y$, and $P_z$. The running log additionally reports the ionic and combined dipoles.

In RT-TDDFT, this is a time series: one record is appended per completed electronic step to a fixed filename (`OUT.{suffix}/dipole_s[spin].txt`, or `OUT.{suffix}/DIP/` when `out_app_flag=2`), independently of `out_freq_ion` and without a `g[step]` suffix. In other calculations the dipole follows `out_freq_ion` and `out_app_flag`: `0` overwrites the fixed filename, `1` appends one record per written step, and `2` writes `dipole_s[spin]g[step].txt`.

* `True`: Enable dipole output.
* `False`: Disable dipole output.)";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.out_dipole);
        this->add_item(item);
    }
    {
        Input_Item item("out_current");
        item.domain.set_choices({"0", "1", "2"});
        item.domain.add_requirement("esolver_type==tddft and basis_type==pw", "out_current in [0, 1]");
        item.annotation = "output current or not";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = R"(Output the RT-TDDFT charge current density. In Hartree atomic units,

$$\boldsymbol{J}(t)=-\frac{1}{\Omega}\sum_{n\boldsymbol{k}}f_{n\boldsymbol{k}}\operatorname{Re}\Braket{\psi_{n\boldsymbol{k}}(t)|\hat{\boldsymbol{v}}(t)|\psi_{n\boldsymbol{k}}(t)},$$

where $\Omega$ is the cell volume, $f_{n\boldsymbol{k}}$ includes occupations and k-point weights, and $\hat{\boldsymbol{v}}$ is the velocity operator.

* `0`: Disable current output.
* `1`: Available for PW and LCAO. Evaluate the transport velocity from momentum and the nonlocal pseudopotential position commutator, including coupling to the vector potential in the velocity gauge. Other nonlocal terms, such as exact exchange, are not included. Write the total current to `OUT.{suffix}/current_tot.txt`.
* `2`: Available only for LCAO. Construct the velocity matrix from the full Hamiltonian in the nonorthogonal atomic-orbital basis: $\widetilde{v}_{\alpha}=\partial_{k_{\alpha}}H+\mathrm{i}HS^{-1}\mathcal{R}_{\alpha}-\mathrm{i}\mathcal{R}_{\alpha}S^{-1}H-HS^{-1}\partial_{k_{\alpha}}S$, where $H$, $S$, and $\mathcal{R}_{\alpha}$ are the Hamiltonian, overlap, and position matrices in k space. This automatically includes nonlocal contributions present in the Hamiltonian, including exact exchange. Write the total current to `OUT.{suffix}/current_tot_comm.txt`.

Each row contains the step index followed by $J_x$, $J_y$, and $J_z$. These files are RT-TDDFT time series: one record is appended per completed electronic step to a fixed filename in `OUT.{suffix}/`.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==tddft");
        read_sync_int(input.out_current);
        this->add_item(item);
    }
    {
        Input_Item item("out_current_k");
        item.annotation = "output current for each k";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Boolean";
        item.description = R"(Controls whether RT-TDDFT current density is also resolved by spin and k-point. PW supports `out_current=1`; LCAO supports `out_current=1` or `2`. The total-current file is always written when current output is enabled.
* `True`: In addition to the total, `out_current=1` writes `OUT.{suffix}/current_s[spin]k[kpoint].txt`; `out_current=2` writes `OUT.{suffix}/current_s[spin]k[kpoint]_comm.txt`. These weighted contributions sum to the total current.
* `False`: Output only `current_tot.txt` for `out_current=1` or `current_tot_comm.txt` for `out_current=2`.

These per-spin/k-point files are part of the same RT-TDDFT time series: fixed names, one record appended per completed electronic step.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==tddft and out_current>0");
        read_sync_bool(input.out_current_k);
        this->add_item(item);
    }
    {
        Input_Item item("out_efield");
        item.annotation = "output electric fields";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Boolean";
        item.description = R"(Controls time-dependent electric-field output in `OUT.{suffix}/`. `efield_total.txt` contains time in fs followed by the total-field components $E_x$, $E_y$, and $E_z$ in V/Angstrom. Each uniform analytic field is additionally written to `efield_[index].txt`, containing time in fs and the field value in V/Angstrom. The index follows the occurrence order in `td_ttype` and `td_vext_dire`; fields assigned to the same direction remain in separate files. For `td_stype=3`, the signed external source moments are written to `dfield_[index].txt` in e*Bohr and contribute zero to the macroscopic field. Samples include zeros outside the analytic time window. Fresh calculations overwrite the output; runs with `md_restart=True` append to it. These files are time series with fixed names; one record is appended per completed electronic step.
* `True`: Output electric-field values.
* `False`: Do not output electric-field values.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==tddft");
        read_sync_bool(input.out_efield);
        this->add_item(item);
    }
    {
        Input_Item item("out_vecpot");
        item.domain.add_requirement("out_vecpot==true",
                                    "esolver_type==tddft and td_stype in [1, 2]");
        item.annotation = "output endpoint vector potentials";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Boolean";
        item.description = R"(Controls vector-potential output to `OUT.{suffix}/vector_pot.txt`. Each row contains the step index followed by $A_x$, $A_y$, and $A_z$ in Hartree atomic units. The file can be used as input for `init_vecpot` with the same `td_dt`. Fresh calculations overwrite the output; runs with `md_restart=True` append to it. This file is a time series with a fixed name; one record is appended per completed electronic step.
* `True`: Output the vector potential.
* `False`: Do not output the vector potential.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==tddft and td_stype in [1, 2]");
        read_sync_bool(input.out_vecpot);
        this->add_item(item);
    }
    {
        // recover the functionality of test_symmetry by introducing a new keyword "out_symm_mat"
        // the "out_symm_mat" keyword will be a
        Input_Item item("cal_symm_repr");
        item.annotation = "output matrix representation of symmetry operation into running log file"
                          " > 0 output the matrix representation of symmetry operation "
                          ", the second parameter controls the precision, default is 3.";
        item.category = "System variables";
        item.type = R"(Integer \[Integer\](optional))";
        item.description = "Whether to print the matrix representation of symmetry operation to running log file. If the first value is given as 1, then all matrix representations will be printed. The second optional parameter controls the precision (number of digits) to print, default is 3, which is enough for a quick check.";
        item.default_value = "1 3";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count >= 1)
            {
                para.input.cal_symm_repr[0] = std::stoi(item.str_values[0]);
            }
            if (count >= 2)
            {
                para.input.cal_symm_repr[1] = std::stoi(item.str_values[1]);
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.cal_symm_repr[0] < 0 || para.input.cal_symm_repr[0] > 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "cal_symm_repr should be 0 or 1");
            }
        };
        sync_intvec(input.cal_symm_repr, 2, 0);
        this->add_item(item);
    }
    {
        // refactored from the removal of wannier input file, ISSUE 6469
        Input_Item item("spillage_outdir");
        item.annotation = "output directory for spillage of wavefunctions.";
        item.category = "Input files";
        item.type = "String";
        item.description = "The directory to save the spillage files.";
        item.default_value = "\"./\"";
        item.unit = "";
        item.set_availability("basis_type==pw");
        read_sync_string(input.spillage_outdir);
        this->add_item(item);
    }
}
} // namespace ModuleIO
