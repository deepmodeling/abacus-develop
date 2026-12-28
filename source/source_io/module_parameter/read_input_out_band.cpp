#include "source_base/formatter.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"
namespace ModuleIO
{
void ReadInput::item_output_band()
{
    {
        Input_Item item("out_dos");
        item.annotation = "output energy and dos";
        item.category = "Output information";
        item.type = R"(Integer \[Integer\](optional))";
        item.description = R"(Whether to output the density of states (DOS) and projected density of states (PDOS). For more information, refer to the dos.md.
* 0: no output
* 1: output the density of states (DOS) and LCAO PDOS. For PW Direct PDOS also set pdos_method direct.
 * With out_app_flag = 0: fixed-name files (`doss{s}.txt`, `pdoss{s}.txt`) are truncated and overwritten at every write.
 * With out_app_flag = 1: the same fixed-name files are reused; the first written step truncates them and later steps append one record per step (prefixed with a `# Ionic_Step N` header, one-based).
 * With out_app_flag = 2: per-step files are named `doss{s}g{geom}.txt` and `pdoss{s}g{geom}.txt` where `{geom}` is the one-based geometry index (e.g. `doss1g3.txt` for the third ionic step).
 * nspin=1 or 4: one spin channel (`s1`). nspin=2: two channels (`s1`, `s2`). PW and LCAO use the same naming.
 * SDFT (`esolver_type = sdft`): the stochastic DOS is written once at the end of the calculation as `dos_sdft.txt`, or `dosg{geom}_sdft.txt` when `out_app_flag = 2`, in the same DOS directory. It is a single combined channel and is not written per ionic step.
* 2: write total DOS (`dos.npy`) and projected DOS (`pdos.npy`) as NumPy arrays for a single-point PW or LCAO KSDFT SCF or NSCF calculation. Both spin channels for nspin=2 share the same files.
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
            if (in.out_dos[0] == 2 && ((in.basis_type != "lcao" && in.basis_type != "pw") || in.esolver_type != "ksdft"
                                    || (in.calculation != "scf" && in.calculation != "nscf")))
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "out_dos = 2 requires a single-point PW or LCAO KSDFT SCF or NSCF calculation.");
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
        Input_Item item("pdos_method");
        item.annotation = "orbital projection method for PDOS";
        item.category = "Output information";
        item.type = "String";
        item.default_value = "default";
        item.domain.set_choices({"default", "direct", "mulliken"});
        item.description = R"(Select the orbital projection used alongside out_dos 1 (text) or 2 (NumPy).
* default: preserve existing behavior, Mulliken PDOS for LCAO and total DOS only for PW.
* direct: PW NAO overlaps squared and divided by the individual finite-PW orbital norms. Requires NUMERICAL_ORBITAL in STRU and orbital_dir. Overlapping orbitals may double count, so the PDOS sum need not equal total DOS.
* mulliken: existing LCAO Mulliken population analysis. The PW interface is reserved and currently reports an unsupported-method error.
PW Direct requires norm-conserving pseudopotentials, KSDFT SCF/NSCF, nspin 1/2, symmetry -1, mem_saver 0, bndpar 1 and full complex PW storage. SOC and augmentation are not implemented.
Both bases share dos_sigma (eV), dos_edelta_ev (eV), energy limits, out_dos precision and output layout: pdoss{spin}[g{geom}].txt or pdos.npy. Zeta components are summed. Empty states contribute without occupation weighting.)";
        read_sync_string(input.pdos_method);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const Input_para& in = para.inp;
            if (in.pdos_method == "default") { return; }
            if (in.basis_type == "lcao" && in.pdos_method == "mulliken") { return; }
            if (in.basis_type == "pw" && in.pdos_method == "mulliken")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "PW Mulliken PDOS is reserved but not implemented; use pdos_method direct.");
            }
            if (in.basis_type != "pw" || in.pdos_method != "direct"
                || in.esolver_type != "ksdft" || (in.out_dos[0] != 1 && in.out_dos[0] != 2)
                || (in.calculation != "scf" && in.calculation != "nscf")
                || (in.nspin != 1 && in.nspin != 2) || in.symmetry != "-1"
                || in.mem_saver != 0 || in.bndpar != 1 || in.gamma_only)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                    "pdos_method direct requires PW KSDFT SCF/NSCF, out_dos 1/2, nspin 1/2, symmetry -1, mem_saver 0, bndpar 1, gamma_only false.");
            }
            if (!(in.dos_sigma > 0.0) || !std::isfinite(in.dos_sigma)
                || !(in.dos_edelta_ev > 0.0) || !std::isfinite(in.dos_edelta_ev))
            {
                ModuleBase::WARNING_QUIT("ReadInput", "PW PDOS requires finite positive dos_sigma and dos_edelta_ev.");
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
}
} // namespace ModuleIO
