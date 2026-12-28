#include "source_base/formatter.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"
namespace ModuleIO
{
void ReadInput::item_output_mat_hs()
{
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
}
} // namespace ModuleIO
