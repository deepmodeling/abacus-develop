#ifndef TO_W90_LCAO_PW_H
#define TO_W90_LCAO_PW_H

#include "source_base/complexmatrix.h"
#include "source_base/global_function.h"
#include "source_base/matrix.h"
#include "source_base/matrix3.h"
#include "source_base/timer.h"
#include "source_base/vector3.h"
#include "source_base/ylm.h"
#include "source_cell/klist.h"
#include "source_psi/psi.h"
#include "to_w90.h"
#include "to_w90_pw.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <vector>

#ifdef __LCAO
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_cell/stru_fac.h"

class toW90_LCAO_IN_PW : public toW90_PW
{
  public:
    toW90_LCAO_IN_PW(const bool& out_wannier_mmn,
                           const bool& out_wannier_amn,
                           const bool& out_wannier_unk,
                           const bool& out_wannier_eig,
                           const bool& out_wannier_wvfn_formatted,
                           const std::string& nnkpfile,
                           const std::string& wannier_spin,
                           const int& nspin,
                           const int& nbands,
                           const int& nqx,
                           const double& dq,
                           const int& npol);
    ~toW90_LCAO_IN_PW() = default;

    void calculate(UnitCell& ucell,
                   const ModuleBase::matrix& ekb,
                   const ModulePW::PW_Basis_K* wfcpw,
                   const ModulePW::PW_Basis_Big* bigpw,
                   const Structure_Factor& sf,
                   const K_Vectors& kv,
                   const psi::Psi<std::complex<double>>* psi,
                   const Parallel_Orbitals* pv);

    void calculate(UnitCell& ucell,
                   const ModuleBase::matrix& ekb,
                   const ModulePW::PW_Basis_K* wfcpw,
                   const ModulePW::PW_Basis_Big* bigpw,
                   const Structure_Factor& sf,
                   const K_Vectors& kv,
                   const psi::Psi<double>* psi,
                   const Parallel_Orbitals* pv)
    {
        throw std::logic_error("The wave function of toW90_LCAO_IN_PW is generally a std::complex<double> type.");
    }

  protected:
    const Parallel_Orbitals* ParaV = nullptr;

    /// Expand spatial NAOs once per k point, then apply the LCAO spin coefficients.
    std::unique_ptr<psi::Psi<std::complex<double>>> get_unk_from_lcao(
        const UnitCell& ucell,
        const Structure_Factor& sf,
        const psi::Psi<std::complex<double>>& psi_in,
        const ModulePW::PW_Basis_K* wfcpw,
        const K_Vectors& kv);

    void get_lcao_wfc_global_ik(const int ik,
                                const psi::Psi<std::complex<double>>& psi_in,
                                ModuleBase::ComplexMatrix& lcao_wfc_global);
};
#endif

#endif
