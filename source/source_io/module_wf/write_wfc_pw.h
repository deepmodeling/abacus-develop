#ifndef WRITE_WFC_PW_H
#define WRITE_WFC_PW_H
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/klist.h"
#include "source_psi/psi.h"

namespace ModuleIO
{

// istep is the filename sentinel: -1 keeps the ionic step out of the file
// name. append_step is the real output step that decides whether the fixed
// file is appended (a new frame per step) or truncated; pass -1 for a
// single-point write that always truncates.
void write_wfc_pw(
        const int istep,
        const int iter,
        const int append_step,
        const int kpar,
        const int my_pool,
        const int my_rank,
        const int nbands,
        const int nspin,
        const int npol,
        const int rank_in_pool,
        const int nproc_in_pool,
        const int out_wfc_pw,
        const int out_app_flag,
        const double& ecutwfc,
        const std::string& global_out_dir,
        const psi::Psi<std::complex<double>>& psi,
        const K_Vectors& kv,
        const ModulePW::PW_Basis_K* wfcpw,
        std::ofstream &ofs_running);

void write_wfc_pw(
        const int istep,
        const int iter,
        const int append_step,
        const int kpar,
        const int my_pool,
        const int my_rank,
        const int nbands,
        const int nspin,
        const int npol,
        const int rank_in_pool,
        const int nproc_in_pool,
        const int out_wfc_pw,
        const int out_app_flag,
        const double& ecutwfc,
        const std::string& global_out_dir,
        const psi::Psi<std::complex<double>>& psi,
        const K_Vectors& kv,
        const ModulePW::PW_Basis_K* wfcpw,
        std::ofstream &ofs_running,
        const std::string& property_tag);

}

#endif
