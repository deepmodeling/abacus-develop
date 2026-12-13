#ifndef LCAO_DEEPKS_IFACE_H
#define LCAO_DEEPKS_IFACE_H

#ifdef __MLALGO
#include "deepks_pair.h"
#include "lcao_deepks.h"
#include "source_base/complexmatrix.h"
#include "source_base/matrix.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_lcao/hamilt_lcao.h"

template <typename TK, typename TR>
class LCAO_Deepks_Interface
{
  public:
    LCAO_Deepks_Interface(LCAO_Deepks<TK>* ld_in);
    /// @brief output deepks-related labels, descriptors and energy corrections
    /// @param[in] etot
    /// @param[in] nks
    /// @param[in] nat
    /// @param[in] nlocal
    /// @param[in] ekb
    /// @param[in] kvec_d
    /// @param[in] isk Spin channel of each k point
    /// @param[in] ucell
    /// @param[in] orb
    /// @param[in] GridD
    /// @param[in] ParaV
    /// @param[in] psid
    /// @param[in] dm
    /// @param[in] p_ham
    /// @param[in] iter
    /// @param[in] istep Zero-based ionic step
    /// @param[in] conv_esolver
    /// @param[in] rank
    void out_deepks_labels(const double& etot,
                           const int& nks,
                           const int& nat,
                           const int& nlocal,
                           const ModuleBase::matrix& ekb,
                           const std::vector<ModuleBase::Vector3<double>>& kvec_d,
                           const std::vector<int>& isk,
                           const UnitCell& ucell,
                           const LCAO_Orbitals& orb,
                           const Grid_Driver& GridD,
                           const Parallel_Orbitals* ParaV,
                           const psi::Psi<TK>& psid,
                           const module_dm::DensityMatrix<TK, double>* dm,
                           hamilt::HamiltLCAO<TK, TR>* p_ham,
                           const int& iter,
                           const int istep,
                           const bool& conv_esolver,
                           const int rank,
                           std::ostream& ofs_running);

    // Build pair labels from the same-density XC results stored in ld.
    void out_deepks_pair_labels(
        const UnitCell &ucell,
        const LCAO_Orbitals &orb,
        const Parallel_Orbitals &pv,
        const Grid_Driver &grid,
        const K_Vectors &kv,
        const Input_para &inp,
        const DeePKS_domain::PairLabelStep &step,
        const int rank,
        std::ostream &ofs_running);

  private:
    LCAO_Deepks<TK>* ld;
};

#endif
#endif
