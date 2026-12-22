#include "source_base/formatter.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"
namespace ModuleIO
{
void ReadInput::item_output_mat_core()
{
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
}
} // namespace ModuleIO
