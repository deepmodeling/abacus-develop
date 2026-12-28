#include "source_base/formatter.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"
namespace ModuleIO
{
void ReadInput::item_output_wfc()
{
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
        item.description = R"(Controls whether the density matrix with Bravais lattice vector R index is written to files in the folder OUT.${suffix}. The first value selects the output format:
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
raw stochastic orbitals are `wfk{k}[s{spin}][b{band group}][g{ionic step}]_sto_pw.dat`. Every
stochastic orbital of a band group is written, so reduce `nbands_sto` to dump fewer; the MDFT KS
file keeps every KS band. The suffix is `.txt` for `out_wfc_pw=1`; the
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
        item.annotation = "output LCAO wavefunction coefficients (0 off, 1 text, 2 binary)";
        item.category = "Output information";
        item.type = "Integer";
        item.description =
            R"(Write LCAO wavefunction coefficients to `OUT.${suffix}/`. Choose 0 for no output, 1 for text (`.txt`) or 2 for binary (`.dat`). The k-point index `{k}` starts at 1 within each spin channel. With `gamma_only=0`, even a single Gamma point uses `k1`.

* `nspin=1` uses `wfk{k}_nao.{txt,dat}` for multi-k and `wf_nao.{txt,dat}` for Gamma-only.
* `nspin=2` uses `wfk{k}s{1|2}_nao.{txt,dat}` for multi-k and `wfs{1|2}_nao.{txt,dat}` for Gamma-only. For example, the first k point uses `wfk1s1_nao.dat` and `wfk1s2_nao.dat` in binary format.
* `nspin=4` uses `wfk{k}s4_nao.{txt,dat}` for multi-k and `wfs4_nao.{txt,dat}` for Gamma-only.

`out_freq_ion` controls the output frequency. With `out_app_flag=0` each write overwrites the fixed file. Mode 1 appends frames. Mode 2 writes separate files under `PSI/` and inserts `g{istep+1}` before `_nao`. The number after `g` is the 1-based ionic-step index, so `istep=2` gives `PSI/wfk1s2g3_nao.dat`.

See Basis Set for the orbital order.

[NOTE] In the 3.10-LTS version, the file names are WFC_NAO_GAMMA1_ION1.txt and WFC_NAO_K1_ION1.txt, etc.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_int(input.out_wfc_lcao);
        this->add_item(item);
    }
}
} // namespace ModuleIO
