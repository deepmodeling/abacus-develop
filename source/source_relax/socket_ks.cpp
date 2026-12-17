#include "socket_driver.h"

#include "source_base/constants.h"
#include "source_base/parallel_grid.h"
#include "source_base/tool_quit.h"
#include "source_cell/stru_fac.h"
#include "source_cell/unitcell.h"
#include "source_esolver/esolver_ks_pw.h"
#include "source_estate/electronic_control.h"
#include "source_hamilt/module_xc/xc_functional.h"

#ifdef __LCAO
#include "source_esolver/esolver_ks_lcao.h"
#ifdef __EXX
#include "source_lcao/module_ri/exx_lri_interface.h"
#endif
#endif

#include <cmath>

namespace
{
void validate_electronic_step_exx(int functional_type, bool cal_exx)
{
    // Separate-loop SCAN0 starts as SCAN, before switching to hybrid meta-GGA.
    // Hybrid meta-GGA is outside the validated constant-potential socket scope.
    if (functional_type == 5 || (functional_type == 3 && cal_exx))
    {
        ModuleBase::WARNING_QUIT("SocketPW", "constant-potential PW hybrid meta-GGA is unsupported");
    }
}

// Reuse the native solver lifecycle; only a bound electronic request changes
// convergence handling or collects feedback after the native nuclear forces.
template <typename Solver>
class SocketKS : public Solver, public elecstate::ElectronicSlot
{
  public:
    void cal_force(BaseCell &basecell, ModuleBase::matrix &force) override
    {
        Solver::cal_force(basecell, force);
        if (this->electronic_step != nullptr)
        {
            basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
            const UnitCell &cell = static_cast<const UnitCell &>(basecell);
            elecstate::complete_electronic_step(
                cell, this->pelec, this->pw_rhod, this->solvent, *this->inp_, this->conv_esolver,
                *this->electronic_step);
        }
    }

  protected:
    void iter_finish(
        UnitCell &cell,
        const int istep,
        int &iter,
        bool &converged) override
    {
        Solver::iter_finish(cell, istep, iter, converged);
        if (this->electronic_step == nullptr || !converged)
        {
            return;
        }
        // Single-loop EXX can start with the previous frame's occupations.
        // Diagonalize once with exchange updated from this frame before accepting it.
        const General_Exx_Info &exx = this->general_exx_info_;
        const bool needs_exchange_diagonalization = iter == 1 && exx.cal_exx && !exx.separate_loop;
        converged = !this->oscillate_esolver && !needs_exchange_diagonalization;
    }
};

class SocketPW : public SocketKS<ModuleESolver::ESolver_KS_PW<std::complex<double>, base_device::DEVICE_CPU>>
{
  protected:
    void before_scf(UnitCell &cell, const int istep) override
    {
        if (this->electronic_step != nullptr)
        {
            this->conv_esolver = false;
            const int functional_type = XC_Functional::get_func_type();
            validate_electronic_step_exx(functional_type, this->general_exx_info_.cal_exx);
            elecstate::prepare_electronic_step(cell, this->pelec, *this->electronic_step, *this->inp_);
        }
        ModuleESolver::ESolver_KS_PW<std::complex<double>, base_device::DEVICE_CPU>::before_scf(cell, istep);
    }
};

#ifdef __LCAO
template <typename TK>
class SocketLCAO : public SocketKS<ModuleESolver::ESolver_KS_LCAO<TK, double>>
{
  protected:
    void before_scf(UnitCell &cell, const int istep) override
    {
        if (this->electronic_step != nullptr)
        {
            this->conv_esolver = false;
            elecstate::prepare_electronic_step(cell, this->pelec, *this->electronic_step, *this->inp_);
        }
        ModuleESolver::ESolver_KS_LCAO<TK, double>::before_scf(cell, istep);
    }

#ifdef __EXX
    void iter_finish(
        UnitCell &cell,
        const int istep,
        int &iter,
        bool &converged) override
    {
        SocketKS<ModuleESolver::ESolver_KS_LCAO<TK, double>>::iter_finish(cell, istep, iter, converged);
        const Exx_Info_Global &exx = this->exx_info_.info_global;
        if (this->electronic_step && converged && exx.cal_exx && exx.separate_loop)
        {
            if (this->exx_info_.info_ri.real_number)
            {
                check_outer_loop(*this->exx_nao.exd, iter);
            }
            else
            {
                check_outer_loop(*this->exx_nao.exc, iter);
            }
        }
    }

  private:
    // Native LCAO also stops at the iteration limit. Only publish a frame
    // when the density or energy criterion was met, including on the last step.
    template <typename Tdata>
    void check_outer_loop(const Exx_LRI_Interface<TK, Tdata> &exx, int iter) const
    {
        const double ediff = std::abs(this->pelec->f_en.etot - exx.etot_last_outer_loop) * ModuleBase::Ry_to_eV;
        if (exx.two_level_step == 0 || (iter != 1 && !(ediff < this->scf_ene_thr)))
        {
            ModuleBase::WARNING_QUIT(
                "SocketLCAO", "constant-potential EXX outer loop did not converge; increase exx_hybrid_step");
        }
    }
#endif
};
#endif
} // namespace

ModuleESolver::ESolver *SocketCP::create_pw_socket_solver() { return new SocketPW(); }

#ifdef __LCAO
ModuleESolver::ESolver *SocketCP::create_lcao_socket_solver(bool gamma_only)
{
    if (gamma_only)
    {
        return new SocketLCAO<double>();
    }
    return new SocketLCAO<std::complex<double>>();
}
#endif
