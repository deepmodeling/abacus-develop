#include "source_base/global_function.h"
#include "source_base/global_variable.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"
namespace ModuleIO
{

void ReadInput::item_ofdft_ml()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("of_ml_gene_data");
        item.annotation = "Generate training data or not";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Boolean";
        item.description = "Controls the generation of machine learning training data. When enabled, training data in .npy format will be saved in the directory OUT.${suffix}/.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==ksdft and basis_type==pw");
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.of_ml_gene_data
                && (para.input.esolver_type != "ksdft" || para.input.basis_type != "pw" || GlobalV::NPROC != 1))
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput",
                    "of_ml_gene_data is only available for KSDFT with PW basis on a single MPI rank (NPROC = 1)");
            }
        };
        read_sync_bool(input.of_ml_gene_data);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_device");
        item.annotation = "Run NN on GPU or CPU";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "String";
        item.description = R"(Run Neural Network on GPU or CPU.
* cpu: CPU
* gpu: GPU)";
        item.default_value = "cpu";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        read_sync_string(input.of_ml_device);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_feg");
        item.annotation = "The Free Electron Gas limit: 0: no, 3: yes";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Integer";
        item.description = R"(The method to incorporate the Free Electron Gas (FEG) limit.
* 0: Do not incorporate the FEG limit.
* 1: Incorporate the FEG limit by translation.
* 3: Incorporate the FEG limit by nonlinear transformation using softplus function.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        read_sync_int(input.of_ml_feg);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_nkernel");
        item.annotation = "Number of kernels";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Integer";
        item.description = "Number of kernel functions.";
        item.default_value = "1";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.of_ml_nkernel > 0)
            {
                reset_vector(para.input.of_ml_gammanl, para.input.of_ml_nkernel, 0);
                reset_vector(para.input.of_ml_pnl, para.input.of_ml_nkernel, 0);
                reset_vector(para.input.of_ml_qnl, para.input.of_ml_nkernel, 0);
                reset_vector(para.input.of_ml_xi, para.input.of_ml_nkernel, 0);
                reset_vector(para.input.of_ml_tanhxi, para.input.of_ml_nkernel, 0);
                reset_vector(para.input.of_ml_tanhxi_nl, para.input.of_ml_nkernel, 0);
                reset_vector(para.input.of_ml_tanh_pnl, para.input.of_ml_nkernel, 0);
                reset_vector(para.input.of_ml_tanh_qnl, para.input.of_ml_nkernel, 0);
                reset_vector(para.input.of_ml_tanhp_nl, para.input.of_ml_nkernel, 0);
                reset_vector(para.input.of_ml_tanhq_nl, para.input.of_ml_nkernel, 0);
                reset_vector(para.input.of_ml_chi_xi, para.input.of_ml_nkernel, 1.0);
                reset_vector(para.input.of_ml_chi_pnl, para.input.of_ml_nkernel, 1.0);
                reset_vector(para.input.of_ml_chi_qnl, para.input.of_ml_nkernel, 1.0);
                reset_vector(para.input.of_ml_kernel, para.input.of_ml_nkernel, 1);
                reset_vector(para.input.of_ml_kernel_scaling, para.input.of_ml_nkernel, 1.0);
                reset_vector(para.input.of_ml_yukawa_alpha, para.input.of_ml_nkernel, 1.0);
                std::string none = "none";
                reset_vector(para.input.of_ml_kernel_file, para.input.of_ml_nkernel, none);
            }
        };
        read_sync_int(input.of_ml_nkernel);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_kernel");
        item.annotation = "Type of kernel, 1 for wt, 2 for yukawa, and 3 for TKK";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Integer";
        item.description = R"(Containing nkernel (see of_ml_nkernel) elements. The i-th element specifies the type of the i-th kernel function.
* 1: Wang-Teter kernel function.
* 2: Modified Yukawa function, and alpha is specified by of_ml_yukawa_alpha.
* 3: Truncated kinetic kernel (TKK), the file containing TKK is specified by of_ml_kernel_file.)";
        item.default_value = "1";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_kernel);
        };
        sync_intvec(input.of_ml_kernel, para.input.of_ml_kernel.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_kernel_scaling");
        item.annotation = "Scaling parameter of kernel, w(r-r') = scaling^3 * w(scaling (r-r'))";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Real";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element specifies the RECIPROCAL of scaling parameter of the i-th kernel function.";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_kernel_scaling);
        };
        sync_doublevec(input.of_ml_kernel_scaling, para.input.of_ml_kernel_scaling.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_yukawa_alpha");
        item.annotation = "Parameter alpha of yukawa kernel";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Real";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element specifies the parameter alpha of i-th kernel function. ONLY used for Yukawa kernel function.";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_yukawa_alpha);
        };
        sync_doublevec(input.of_ml_yukawa_alpha, para.input.of_ml_yukawa_alpha.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_kernel_file");
        item.annotation = "The file of TKK";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of String";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element specifies the file containing the i-th kernel function. ONLY used for TKK.";
        item.default_value = "none";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            for (int i = 0; i < count; i++)
            { 
                para.input.of_ml_kernel_file.push_back(item.str_values[i]);
            }
        };
        sync_stringvec(input.of_ml_kernel_file, para.input.of_ml_kernel_file.size(), "");
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_gamma");
        item.annotation = "Descriptor: gamma = (rho / rho0)^(1/3)";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Boolean";
        item.description = "Local descriptor: gamma = (rho / rho0)^(1/3).";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        read_sync_bool(input.of_ml_gamma);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_p");
        item.annotation = "Descriptor: p = |nabla rho|^2 / [2 (3 pi^2)^(1/3) rho^(4/3)]^2";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Boolean";
        item.description = "Semi-local descriptor: p = |nabla rho|^2 / [2 (3 pi^2)^(1/3) rho^(4/3)]^2.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        read_sync_bool(input.of_ml_p);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_q");
        item.annotation = "Descriptor: q = nabla^2 rho / [4 (3 pi^2)^(2/3) rho^(5/3)]";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Boolean";
        item.description = "Semi-local descriptor: q = nabla^2 rho / [4 (3 pi^2)^(2/3) rho^(5/3)].";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        read_sync_bool(input.of_ml_q);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_tanhp");
        item.annotation = "Descriptor: tanhp = tanh(chi_p * p)";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Boolean";
        item.description = "Semi-local descriptor: tanhp = tanh(chi_p * p).";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        read_sync_bool(input.of_ml_tanhp);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_tanhq");
        item.annotation = "Descriptor: tanhq = tanh(chi_q * q)";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Boolean";
        item.description = "Semi-local descriptor: tanhq = tanh(chi_q * q).";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        read_sync_bool(input.of_ml_tanhq);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_chi_p");
        item.annotation = "Hyperparameter: tanhp = tanh(chi_p * p)";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Real";
        item.description = "Hyperparameter chi_p: tanhp = tanh(chi_p * p).";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        read_sync_double(input.of_ml_chi_p);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_chi_q");
        item.annotation = "Hyperparameter: tanhq = tanh(chi_q * q)";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Real";
        item.description = "Hyperparameter chi_q: tanhq = tanh(chi_q * q).";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        read_sync_double(input.of_ml_chi_q);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_gammanl");
        item.annotation = "Descriptor: gammanl = int{gamma(r') * w(r-r') dr'}";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Integer";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element controls the non-local descriptor gammanl defined by the i-th kernel function.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_gammanl);
        };
        sync_intvec(input.of_ml_gammanl, para.input.of_ml_gammanl.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_pnl");
        item.annotation = "Descriptor: pnl = int{p(r') * w(r-r') dr'}";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Integer";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element controls the non-local descriptor pnl defined by the i-th kernel function.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_pnl);
        };
        sync_intvec(input.of_ml_pnl, para.input.of_ml_pnl.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_qnl");
        item.annotation = "Descriptor: qnl = int{q(r') * w(r-r') dr'}";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Integer";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element controls the non-local descriptor qnl defined by the i-th kernel function.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_qnl);
        };
        sync_intvec(input.of_ml_qnl, para.input.of_ml_qnl.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_xi");
        item.annotation = "Descriptor: xi = int{rho(r')^(1/3) * w(r-r') dr'} / rho^(1/3)";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Integer";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element controls the non-local descriptor xi defined by the i-th kernel function.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_xi);
        };
        sync_intvec(input.of_ml_xi, para.input.of_ml_xi.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_tanhxi");
        item.annotation = "Descriptor: tanhxi = tanh(chi_xi * xi)";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Integer";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element controls the non-local descriptor tanhxi defined by the i-th kernel function.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_tanhxi);
        };
        sync_intvec(input.of_ml_tanhxi, para.input.of_ml_tanhxi.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_tanhxi_nl");
        item.annotation = "Descriptor: tanhxi_nl = int{tanhxi(r') * w(r-r') dr'}";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Integer";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element controls the non-local descriptor tanhxi_nl defined by the i-th kernel function.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_tanhxi_nl);
        };
        sync_intvec(input.of_ml_tanhxi_nl, para.input.of_ml_tanhxi_nl.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_tanh_pnl");
        item.annotation = "Descriptor: tanh_pnl = tanh(chi_pnl * pnl)";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Integer";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element controls the non-local descriptor tanh_pnl defined by the i-th kernel function.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_tanh_pnl);
        };
        sync_intvec(input.of_ml_tanh_pnl, para.input.of_ml_tanh_pnl.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_tanh_qnl");
        item.annotation = "Descriptor: tanh_qnl = tanh(chi_qnl * qnl)";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Integer";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element controls the non-local descriptor tanh_qnl defined by the i-th kernel function.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_tanh_qnl);
        };
        sync_intvec(input.of_ml_tanh_qnl, para.input.of_ml_tanh_qnl.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_tanhp_nl");
        item.annotation = "Descriptor: tanhp_nl = int{tanhp(r') * w(r-r') dr'}";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Integer";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element controls the non-local descriptor tanhp_nl defined by the i-th kernel function.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_tanhp_nl);
        };
        sync_intvec(input.of_ml_tanhp_nl, para.input.of_ml_tanhp_nl.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_tanhq_nl");
        item.annotation = "Descriptor: tanhq_nl = int{tanhq(r') * w(r-r') dr'}";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Integer";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element controls the non-local descriptor tanhq_nl defined by the i-th kernel function.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_tanhq_nl);
        };
        sync_intvec(input.of_ml_tanhq_nl, para.input.of_ml_tanhq_nl.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_chi_xi");
        item.annotation = "Hyperparameter: tanhpxi = tanh(chi_xi * xi)";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Real";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element specifies the hyperparameter chi_xi of non-local descriptor tanhxi defined by the i-th kernel function.";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_chi_xi);
        };
        sync_doublevec(input.of_ml_chi_xi, para.input.of_ml_chi_xi.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_chi_pnl");
        item.annotation = "Hyperparameter: tanh_pnl = tanh(chi_pnl * pnl)";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Real";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element specifies the hyperparameter chi_pnl of non-local descriptor tanh_pnl defined by the i-th kernel function.";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_chi_pnl);
        };
        sync_doublevec(input.of_ml_chi_pnl, para.input.of_ml_chi_pnl.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_chi_qnl");
        item.annotation = "Hyperparameter: tanh_qnl = tanh(chi_qnl * qnl)";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Vector of Real";
        item.description = "Containing nkernel (see of_ml_nkernel) elements. The i-th element specifies the hyperparameter chi_qnl of non-local descriptor tanh_qnl defined by the i-th kernel function.";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.of_ml_chi_qnl);
        };
        sync_doublevec(input.of_ml_chi_qnl, para.input.of_ml_chi_qnl.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("of_ml_local_test");
        item.annotation = "Test: read in the density, and output the F and Pauli potential";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Boolean";
        item.description = "FOR TEST. Read in the density, and output the F and Pauli potential.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==ofdft");
        read_sync_bool(input.of_ml_local_test);
        this->add_item(item);
    }
    {
        Input_Item item("ml_exx");
        item.annotation = "Use ML EXX or not";
        item.category = "ML-KEDF: machine learning based kinetic energy density functional for OFDFT";
        item.type = "Boolean";
        item.description = "Whether to use machine learning based exact exchange (ML-EXX).";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.ml_exx);
        this->add_item(item);
    }
}
} // namespace ModuleIO
