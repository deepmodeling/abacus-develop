#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_xc/general_exx_info.h"

#include <algorithm>
#include <cctype>

namespace ModuleIO
{

void ReadInput::item_exx_advanced()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("exx_pca_threshold");
        item.annotation = "threshold to screen on-site ABFs in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "To accelerate the evaluation of four-center integrals (), the product of atomic orbitals are expanded in the basis of auxiliary basis functions (ABF): . The size of the ABF (i.e. number of ) is reduced using principal component analysis. When a large PCA threshold is used, the number of ABF will be reduced, hence the calculation becomes faster. However, this comes at the cost of computational accuracy. A relatively safe choice of the value is 1e-4.";
        item.default_value = "1E-4";
        item.unit = "";
        read_sync_double(input.exx_pca_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_c_threshold");
        item.annotation = "threshold to screen C matrix in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "See also the entry exx_pca_threshold. Smaller components (less than exx_c_threshold) of the matrix are neglected to accelerate calculation. The larger the threshold is, the faster the calculation and the lower the accuracy. A relatively safe choice of the value is 1e-4.";
        item.default_value = "1E-4";
        item.unit = "";
        read_sync_double(input.exx_c_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_cs_inv_thr");
        item.annotation = "threshold to inverse Vq in abfs for generating Cs";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "By default, the Coulomb matrix inversion required for obtaining LRI coefficients is performed using Cholesky factorization. However, this approach may suffer from numerical instabilities when a large set of auxiliary basis functions (ABFs) is employed. When exx_cs_inv_thr > 0, the inversion is instead carried out via matrix diagonalization. Eigenvalues at or below exx_cs_inv_thr times the largest eigenvalue are discarded to improve numerical stability. A relatively safe and commonly recommended value is 1e-5. Force derivatives assume that modes remain on the same side of the cutoff. Eigenvalue crossings can make the truncated model nonsmooth during relaxation or molecular dynamics.";
        item.default_value = "-1";
        item.unit = "";
        read_sync_double(input.exx_cs_inv_thr);
        this->add_item(item);
    }
    {
        Input_Item item("exx_v_threshold");
        item.annotation = "threshold to screen C matrix in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "See also the entry exx_pca_threshold. With the approximation , the four-center integral in Fock exchange is expressed as , where is a double-center integral. Smaller values of the V matrix can be truncated to accelerate calculation. The larger the threshold is, the faster the calculation and the lower the accuracy. A relatively safe choice of the value is 0, i.e. no truncation.";
        item.default_value = "1E-1";
        item.unit = "";
        read_sync_double(input.exx_v_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_dm_threshold");
        item.annotation = "threshold to screen density matrix in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "The Fock exchange can be expressed as where D is the density matrix. Smaller values of the density matrix can be truncated to accelerate calculation. The larger the threshold is, the faster the calculation and the lower the accuracy. A relatively safe choice of the value is 1e-4. LR-TDDFT exchange operators and excited-state force contractions retain all density blocks to preserve linearity; this threshold still applies to the ground-state SCF.";
        item.default_value = "1E-4";
        item.unit = "";
        read_sync_double(input.exx_dm_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_c_grad_threshold");
        item.annotation = "threshold to screen nabla C matrix in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "See also the entry exx_pca_threshold. is used in force. Smaller components (less than exx_c_grad_threshold) of the matrix are neglected to accelerate calculation. The larger the threshold is, the faster the calculation and the lower the accuracy. A relatively safe choice of the value is 1e-4.";
        item.default_value = "1E-4";
        item.unit = "";
        read_sync_double(input.exx_c_grad_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_v_grad_threshold");
        item.annotation = "threshold to screen nabla V matrix in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "See also the entry exx_pca_threshold. With the approximation , the four-center integral in Fock exchange is expressed as , where is a double-center integral. is used in force. Smaller values of the V matrix can be truncated to accelerate calculation. The larger the threshold is, the faster the calculation and the lower the accuracy. A relatively safe choice of the value is 0, i.e. no truncation.";
        item.default_value = "1E-1";
        item.unit = "";
        read_sync_double(input.exx_v_grad_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_c_grad_r_threshold");
        item.annotation = "threshold to screen nabla C * R matrix in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "See also the entry exx_pca_threshold. is used in stress. Smaller components (less than exx_c_grad_r_threshold) of the matrix are neglected to accelerate calculation. The larger the threshold is, the faster the calculation and the lower the accuracy. A relatively safe choice of the value is 1e-4.";
        item.default_value = "1E-4";
        item.unit = "";
        read_sync_double(input.exx_c_grad_r_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_v_grad_r_threshold");
        item.annotation = "threshold to screen nabla V * R matrix in exx";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "See also the entry exx_pca_threshold. With the approximation , the four-center integral in Fock exchange is expressed as , where is a double-center integral. is used in force and stress. Smaller values of the V matrix can be truncated to accelerate calculation. The larger the threshold is, the faster the calculation and the lower the accuracy. A relatively safe choice of the value is 0, i.e. no truncation.";
        item.default_value = "1E-1";
        item.unit = "";
        read_sync_double(input.exx_v_grad_r_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("exx_ccp_rmesh_times");
        item.annotation = "how many times larger the radial mesh required for "
                          "calculating Columb potential is to that "
                          "of atomic orbitals";
        item.category = "Exact Exchange (LCAO)";
        item.type = "String";
        item.description = "This parameter determines how many times larger the radial mesh required for calculating Columb potential is to that of atomic orbitals. The value should be larger than 0. Reducing this value can effectively increase the speed of self-consistent calculations using hybrid functionals.";
        item.default_value = "";
        item.unit = "";
        read_sync_string(input.exx_ccp_rmesh_times);
        item.reset_value = [](const Input_Item &item, Parameter &para)
        {
            if (para.input.exx_ccp_rmesh_times == "default")
            {
                const ExxFunctionalDefaults defaults =
                    exx_functional_defaults(para.input.dft_functional, para.input.basis_type);
                para.input.exx_ccp_rmesh_times = defaults.radial_extent;
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (std::stod(para.input.exx_ccp_rmesh_times) <=0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "exx_ccp_rmesh_times must > 0");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("exx_ewald_lambda");
        item.annotation = "Gaussian decay coefficient for Ewald full Coulomb in RI-EXX";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "This parameter controls the Gaussian auxiliary functions used in the Ewald split of the full Coulomb matrix in RI-EXX. The real-space Gaussian cutoff is proportional to sqrt(35/exx_ewald_lambda).";
        item.default_value = "1.0";
        item.unit = "";
        item.set_availability("");
        read_sync_double(input.exx_ewald_lambda);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.exx_ewald_lambda <= 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "exx_ewald_lambda must > 0");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("exx_ewald_dim");
        item.annotation = "number of periodic directions in the Ewald sums of the full Coulomb matrix, 2 or 3";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Integer";
        item.description = "This parameter selects the Coulomb kernel of the Ewald sums used for the full Coulomb matrix in RI-EXX and RPA. 3 is the periodic kernel 4 pi / G^2 of a bulk cell. 2 is the kernel of a slab that is periodic in the x-y plane and isolated along z; the cell must have a single k point along z, no k-point offset along z, and lattice vectors a1 and a2 in the x-y plane. Forces and stresses are not available with 2. It applies when the exchange term uses the Ewald method or when rpa=true. The default is 3.";
        item.default_value = "3";
        item.unit = "";
        item.set_availability("");
        read_sync_int(input.exx_ewald_dim);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.exx_ewald_dim != 2 && para.input.exx_ewald_dim != 3)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "exx_ewald_dim must be 2 or 3");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("exx_coul_moment");
        item.annotation = "whether to use moment method for Coulomb calculation";
        read_sync_bool(input.exx_coul_moment);
        this->add_item(item);
    }
    {
        Input_Item item("exx_rotate_abfs");
        item.annotation = "whether to rotate auxiliary basis for Coulomb calculation";
        read_sync_bool(input.exx_rotate_abfs);
        this->add_item(item);
    }
    {
        Input_Item item("exx_multip_moments_threshold");
        item.annotation = "threshold to screen multipole moments in Coulomb calculation";
        read_sync_double(input.exx_multip_moments_threshold);
        this->add_item(item);
    }
    {
        Input_Item item("shrink_abfs_pca_thr");
        item.annotation = "threshold to shrink auxiliary basis for GW/RPA";
        read_sync_double(input.shrink_abfs_pca_thr);
        this->add_item(item);
    }
    {
        Input_Item item("shrink_lu_inv_thr");
        item.annotation = "threshold to get inverse of overlap matrix by LU decomposition in auxiliary basis representation";
        read_sync_double(input.shrink_LU_inv_thr);
        this->add_item(item);
    }
    // EXX PW by rhx0820, 2025-03-10
    {
        Input_Item item("exxace");
        item.annotation = "whether to perform ace calculation in exxpw";
        item.category = "Exact Exchange (PW)";
        item.type = "Boolean";
        item.description = R"(Whether to use adaptively compressed exchange (ACE, https://doi.org/10.1021/acs.jctc.6b00092) to accelerate the plane-wave Fock exchange operator.
* True: Use the ACE method to calculate the Fock exchange operator.
* False: Use the traditional method to calculate the Fock exchange operator.

ACE requires a negative semidefinite exchange operator. Negative occupations can violate this condition, so `smearing_method=mp` and `smearing_method=mp2` are incompatible with ACE.)";
        item.default_value = "True";
        item.unit = "";
        item.set_availability("basis_type==pw");
        read_sync_bool(input.exxace);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const Input_para& input = para.inp;
            if (input.basis_type != "pw" || !input.exxace)
            {
                return;
            }
            std::string functional = input.dft_functional;
            std::transform(functional.begin(), functional.end(), functional.begin(), [](unsigned char c) { return std::tolower(c); });
            if (xc_uses_exact_exchange(functional) && (input.smearing_method == "mp" || input.smearing_method == "mp2"))
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput",
                    "PW ACE requires nonnegative occupations, smearing_method mp and mp2 are incompatible.");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("exx_gamma_extra");
        item.annotation = "whether to perform gamma extrapolation in exxpw";
        item.category = "Exact Exchange (PW)";
        item.type = "Boolean";
        item.description = "Whether to use the gamma point extrapolation method to calculate the Fock exchange operator. See https://doi.org/10.1103/PhysRevB.79.205114 for details. Defaults to false for PW exx_singularity_correction=limits (finite screened kernel), and true otherwise. Explicit true is incompatible with the PW limits scheme.";
        item.default_value = "False for PW limits; True otherwise";
        item.unit = "";
        read_sync_bool(input.exx_gamma_extra);
        this->add_item(item);
    }
    {
        Input_Item item("ecutexx");
        item.domain.set_rule("value>=0");
        item.annotation = "energy cutoff for exx calculation, Ry";
        item.category = "Exact Exchange (PW)";
        item.type = "Real";
        item.description = R"(Energy cutoff for the Fourier components of orbital products used in PW exact exchange. It controls the components retained in the exchange operator, energy, and stress.

The exchange FFT grid is chosen large enough to compute the retained components correctly, accounting for orbital multiplication and projection onto the wavefunction basis. A smaller FFT grid is used when it meets these requirements and the execution mode supports it.

Lowering `ecutexx` below `ecutrho` discards more Fourier components and can reduce the cost of exchange calculations. Check convergence with respect to this cutoff. A value of `0` uses `ecutrho`; values above `ecutrho` are reduced to `ecutrho`.)";
        item.default_value = "same as ecutrho";
        item.unit = "Ry";
        read_sync_double(input.ecutexx);
        this->add_item(item);
    }

    {
        Input_Item item("exx_batch_size");
        item.domain.set_rule("value>=0");
        item.annotation = "band chunk width of the EXX batched path, 0 = automatic";
        item.category = "Exact Exchange (PW)";
        item.type = "Integer";
        item.description = "Number of bands processed per round of the EXX batched FFT path. 0 (the default) automatically selects a cache- and memory-aware band chunk width (targeting 32 MiB per batch on GPU and 64 MiB on CPU, keeping all bands together on small grids and chunking large cells to avoid L2 thrashing); a positive value forces an explicit chunk width. The result is independent of the chunking.";
        item.default_value = "0";
        read_sync_int(input.exx_batch_size);
        this->add_item(item);
    }

    {
        Input_Item item("exx_thr_type");
        item.annotation = "threshold type for exx outer loop, energy or density";
        item.category = "Exact Exchange (PW)";
        item.type = "String";
        item.description = R"(The type of threshold used to judge whether the outer loop has converged in the separate loop EXX calculation.
* energy: use the change of exact exchange energy to judge convergence.
* density: if the change of charge density difference between two successive outer loop iterations is seen as converged according to scf_thr, then the outer loop is seen as converged.)";
        item.default_value = "density";
        item.unit = "";
        read_sync_string(input.exx_thr_type);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            std::string thr_type = para.input.exx_thr_type;
            std::transform(thr_type.begin(), thr_type.end(), thr_type.begin(), ::tolower);
            if (thr_type != "energy" && thr_type != "density")
            {
                ModuleBase::WARNING_QUIT("ReadInput", "exx_thr_type should be energy or density");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("exx_ene_thr");
        item.domain.set_rule("value>0");
        item.annotation = "threshold for exx outer loop when exx_thr_type = energy";
        item.category = "Exact Exchange (PW)";
        item.type = "Real";
        item.description = "The threshold for the change of exact exchange energy to judge convergence of the outer loop in the separate loop EXX calculation.";
        item.default_value = "1e-5";
        item.unit = "Ry";
        item.set_availability("exx_thr_type==energy");
        read_sync_double(input.exx_ene_thr);
        this->add_item(item);
    }
}
} // namespace ModuleIO
