#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"

namespace ModuleIO
{
void ReadInput::item_elec_stru_basis()
{
    {
        Input_Item item("basis_type");
        item.domain.set_choices({"pw", "lcao", "lcao_in_pw"});
        item.add_choice_requirement({"pw", "lcao_in_pw"}, "bx==1 and by==1 and bz==1");
        item.annotation = "PW; LCAO in pw; LCAO";
        item.category = "Electronic structure";
        item.type = "String";
        item.description = R"(Choose the basis set.
* pw: Using plane-wave basis set only.
* lcao: Using localized atomic orbital sets.
* lcao_in_pw: Expand the localized atomic set in plane-wave basis, non-self-consistent field calculation not tested.)";
        item.default_value = "pw";
        item.unit = "";
        read_sync_string(input.basis_type);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.towannier90)
            {
                if (para.input.basis_type == "lcao_in_pw")
                {
                    para.input.basis_type = "lcao";
                }
            }
        };
        this->add_item(item);
    }
    // Electronic Structure
    {
        Input_Item item("ks_solver");
        item.domain.set_choices(
            {"cg", "dav", "bpcg", "dav_subspace", "ppcg", "lobpcg", "genelpa", "elpa", "lapack", "scalapack_gvx",
                "cusolver", "cusolvermp", "pexsi"});
        item.domain.add_requirement("basis_type==pw", "ks_solver in [cg, dav, bpcg, dav_subspace, ppcg, lobpcg]");
        item.domain.add_requirement("basis_type==lcao", "ks_solver in [genelpa, elpa, lapack, scalapack_gvx, cusolver, cusolvermp, pexsi]");
        item.domain.add_requirement("ks_solver==ppcg", "esolver_type!=sdft");
#ifndef __CUDA
        item.domain.add_requirement("ks_solver==ppcg", "device==cpu");
#endif
        item.domain.add_requirement("ks_solver==genelpa", "device==cpu");
        item.annotation = "cg; dav; dav_subspace; bpcg; ppcg; lobpcg; lapack; genelpa; elpa; scalapack_gvx; cusolver; "
                          "cusolvermp; pexsi";
        item.category = "Electronic structure";
        item.type = "String";
        item.description =
            R"(Choose the diagonalization methods for the Hamiltonian matrix expanded in a certain basis set.

For plane-wave basis,

* cg: The conjugate-gradient (CG) method.
* dav: The Davidson algorithm.
* dav_subspace: The Davidson algorithm without orthogonalization operation, this method is the most recommended for efficiency. `pw_diag_ndim` can be set to 2 for this method.
* ppcg: The projection preconditioned conjugate-gradient method for CPU and CUDA plane-wave calculations, including SCF and NSCF. Not available for stochastic DFT (esolver_type=sdft) or other GPU backends.
* bpcg: The BPCG method, which is a block-parallel Conjugate Gradient (CG) method, typically exhibits higher acceleration in a GPU environment. The BPCG method is currently under testing and is not recommended for use.
* lobpcg: The locally optimal block preconditioned conjugate gradient method for CPU and GPU.

For numerical atomic orbitals basis,

* lapack: Use LAPACK to diagonalize the Hamiltonian, only used for serial version
* genelpa: Use the CPU-only GEN-ELPA interface to diagonalize the Hamiltonian. For multi-threaded CPU ELPA2, avoid ELPA 2026.02.001 because of its OpenMP performance regression; use ELPA 2026.02.002 or later.
* scalapack_gvx: Use Scalapack to diagonalize the Hamiltonian.
* cusolver: Use CUSOLVER to diagonalize the Hamiltonian, at least one GPU is needed.
* cusolvermp: Use CUSOLVER to diagonalize the Hamiltonian, supporting multi-GPU devices. Note that you should set the number of MPI processes equal to the number of GPUs.
* elpa: Use native ELPA for CPU or distributed GPU diagonalization. For `device gpu`, build ABACUS with `-DENABLE_ELPA=ON` and either `-DUSE_CUDA=ON` or `-DUSE_ROCM=ON`, and link an ELPA installation built for the matching GPU backend. ROCm requires `ELPA_API_VERSION >= 20241103`. Backend/API compatibility is checked during input validation.

If you set ks_solver=`genelpa` for basis_type=`pw`, the program will stop with an error message:

``text genelpa can not be used with plane wave basis. ``

Then the user has to correct the input file and restart the calculation.)";
        item.default_value = R"(
    - PW basis: dav_subspace.
    - LCAO basis:
        - genelpa (if compiling option `ENABLE_ELPA` has been set)
        - lapack (if compiling option `ENABLE_MPI` has not been set)
        - scalapack_gvx (if compiling option `ENABLE_ELPA` has not been set and compiling option `ENABLE_MPI` has been set)
        - cusolver (if compiling option `USE_CUDA` has been set))";
        item.unit = "";
        read_sync_string(input.ks_solver);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.ks_solver == "default")
            {
                if (para.input.basis_type == "pw")
                {
                    para.input.ks_solver = "dav_subspace";
                    ModuleBase::GlobalFunc::AUTO_SET("ks_solver", "dav_subspace");
                }
                else if (para.input.basis_type == "lcao")
                {
                    if (para.input.device == "gpu")
                    {
                        para.input.ks_solver = "cusolver";
                        ModuleBase::GlobalFunc::AUTO_SET("ks_solver", "cusolver");
                    }
                    else
                    {
#ifdef __ELPA
                        para.input.ks_solver = "genelpa";
                        ModuleBase::GlobalFunc::AUTO_SET("ks_solver", "genelpa");
#else
#ifdef __MPI
                        para.input.ks_solver = "scalapack_gvx";
                        ModuleBase::GlobalFunc::AUTO_SET("ks_solver", "scalapack_gvx");
#else
                        para.input.ks_solver = "lapack";
                        ModuleBase::GlobalFunc::AUTO_SET("ks_solver", "lapack");
#endif
#endif
                    }
                }
            }
            if (para.input.towannier90)
            {
                if (para.input.basis_type == "lcao_in_pw")
                {
#ifdef __ELPA
                    para.input.ks_solver = "genelpa";
#else
#ifdef __MPI
                    para.input.ks_solver = "scalapack_gvx";
#else
                    para.input.ks_solver = "lapack";
#endif
#endif
                }
            };
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const std::string& ks_solver = para.input.ks_solver;
            if (para.input.basis_type == "lcao")
            {
                if (ks_solver == "genelpa")
                {
#ifndef __ELPA
                    ModuleBase::WARNING_QUIT("Input",
                                             "Can not use genelpa if abacus is not compiled with "
                                             "ELPA. Please change "
                                             "ks_solver to scalapack_gvx.");
#endif
                }
                else if (ks_solver == "elpa")
                {
#ifndef __ELPA
                    ModuleBase::WARNING_QUIT("Input",
                                             "Can not use elpa if abacus is not compiled with "
                                             "ELPA. Please change "
                                             "ks_solver to scalapack_gvx.");
#endif
                }

                else if (ks_solver == "scalapack_gvx")
                {
#ifdef __MPI
                    GlobalV::ofs_warning << "scalapack_gvx is under testing" << std::endl;
#else
                    ModuleBase::WARNING_QUIT("ReadInput", "scalapack_gvx can not be used for series version.");
#endif
                }
                else if (ks_solver == "cusolver" || ks_solver == "cusolvermp")
                {
                    std::string warningstr;
#ifndef __MPI
                    ModuleBase::WARNING_QUIT("ReadInput", "Cusolver can not be used for series version.");
#endif
#ifndef __CUDA
                    warningstr = "ks_solver is set to " + ks_solver + " but ABACUS is built with CPU only!\n"
                    + " Please rebuild ABACUS with GPU support or change the ks_solver.";
                    ModuleBase::WARNING_QUIT("ReadInput", warningstr);
#endif
                    if( ks_solver == "cusolvermp")
                    {
#ifndef __CUSOLVERMP
                    warningstr = "ks_solver is set to cusolvermp, but ABACUS is not built with cusolvermp support\n"
                    " Please rebuild ABACUS with cusolvermp support or change the ks_solver.";
                    ModuleBase::WARNING_QUIT("ReadInput", warningstr);
#endif
                    }
                }
                else if (ks_solver == "pexsi")
                {
#ifdef __PEXSI
                    GlobalV::ofs_warning << " It's ok to use pexsi." << std::endl;
#else
                    ModuleBase::WARNING_QUIT("ReadInput",
                                             "Can not use PEXSI if abacus is not compiled with "
                                             "PEXSI. Please change "
                                             "ks_solver to scalapack_gvx.");
#endif
                }
            }
            else if (para.input.basis_type == "lcao_in_pw")
            {
                if (ks_solver != "lapack")
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "LCAO in plane wave can only done with lapack.");
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("lcao_sk_cut");
        item.domain.set_rule("value>=0 and value<1");
        item.set_availability("basis_type==lcao and ks_solver!=pexsi");
        item.annotation = "relative threshold for canonical orthogonalization of the AO overlap";
        item.category = "Electronic structure";
        item.type = "Real";
        item.description = R"(At zero, use the original generalized eigensolver. For a positive threshold, at each k point discard overlap eigenvalues at or below the threshold times the largest eigenvalue at that k point. Solve in the retained subspace and express the wavefunctions in the original AO basis. The retained rank at each k point must be at least nbands. This setting applies to Hamiltonian diagonalization. Force, stress, and response equations do not include derivatives of the retained subspace.)";
        item.default_value = "0.0";
        read_sync_double(input.lcao_sk_cut);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            const double cutoff = para.input.lcao_sk_cut;
            if (!(cutoff >= 0.0 && cutoff < 1.0))
            {
                ModuleBase::WARNING_QUIT("ReadInput", "lcao_sk_cut must be in [0, 1).");
            }
            if (cutoff > 0.0 && (para.input.basis_type != "lcao" || para.input.ks_solver == "pexsi"))
            {
                ModuleBase::WARNING_QUIT("ReadInput", "lcao_sk_cut requires an LCAO diagonalization solver.");
            }
        };
        this->add_item(item);
    }
}
} // namespace ModuleIO
