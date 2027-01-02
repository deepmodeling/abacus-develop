#ifndef DFPT_PW_IMPL_H
#define DFPT_PW_IMPL_H

#include "dfpt_hamilt_shift.h"
#include "dfpt_kq_basis.h"
#include "dfpt_pert.h"
#include "dfpt_phon.h"
#include "dfpt_pw.h"
#include "dfpt_pw_data.h"
#include "dfpt_q0.h"
#include "dfpt_response_mesh.h"
#include "dfpt_rho.h"
#include "dfpt_stern.h"
#include "dfpt_symm.h"
#include "source_base/matrix.h"
#include "source_base/module_mixing/broyden_mixing.h"
#include "source_base/module_mixing/mixing_data.h"
#include "source_base/vector3.h"
#include "source_cell/qlist.h"
#include "source_cell/unitcell.h"
#include "source_psi/psi.h"

#include <memory>
#include <string>
#include <vector>

namespace ModulePW
{
class PW_Basis;
class PW_Basis_K;
} // namespace ModulePW

class Structure_Factor;

namespace ModuleDFPT
{

class XC_First_Order;

/// Private implementation body of DFPT_PW (opaque in the public header).
///
/// Only the constructors / destructor and the outward-facing per-solve
/// hooks are public; all data members and per-solve helpers are private.
class DFPT_PW::Impl
{
  public:
    Impl();
    ~Impl();

    /// one self-consistent Sternheimer cycle for the displacement
    /// (iat, idir) at q; returns the achieved density residual (zero
    /// when unwired)
    ResponseResult solve_displacement(int q_idx, int iat, int idir);

    /// Same, with an optional seed for the screening potential (the
    /// symmetry-reduced response path restarts each displacement from
    /// the projected orbit-averaged potential of the previous outer
    /// pass; the default empty seed keeps the zero start, so the nosym
    /// path is bit-identical).
    ResponseResult solve_displacement(
        int q_idx,
        int iat,
        int idir,
        const std::vector<std::complex<double>> &v_sc_seed);

    /// position legs Y^a_{k,v} = P_c x_a|psi_{k,v}> of the q = 0 mesh
    ResponseResult solve_pos_resp(int q_idx);

    /// E-field SCF response dpsi^E,a of the q = 0 mesh
    ResponseResult solve_efield_resp(int q_idx);

    /// Hartree acts on valence charge alone. A negative atom index denotes fixed ions.
    ResponseResult assemble_v_sc(
        int q_idx,
        int moved_atom,
        const ModuleBase::Vector3<double> &q_cart,
        const std::vector<std::complex<double>> &drho_in_g,
        std::vector<std::complex<double>> &v_sc_r) const;

  private:
    friend class DFPT_PW;
    friend class DFPTResponseTest;

    bool has_nlcc() const;
    ResponseResult require_xc() const;
    ResponseResult xc_potential(
        const ModuleBase::Vector3<double> &q_cart,
        const std::vector<std::complex<double>> &drho_g,
        const std::vector<std::complex<double>> *drhoc_g,
        std::vector<std::complex<double>> &dvxc_r) const;

    // ----- initialisation helpers (dfpt_pw_init.cpp) -----
    void setup_q_list(UnitCell &ucell);
    void init_submodules(
        const DFPT_PW_InitContext &ctx,
        int nk,
        int nbands,
        int npw_max,
        int nrxx,
        int nspin,
        int nat);

    /// Map the ground-state occupied bands into the Gamma projector basis.
    void proj_gamma_occ(int q_idx);
    int occupied_band_count(int ik) const;

    // ----- run() dispatch helpers (dfpt_pw_run.cpp) -----
    ResponseResult run_prepared_q(int q_idx, const QResponsePlan *kq_orbits);
    ResponseResult run_q0_pre(int q_idx);
    ResponseResult run_displacement_irrep_pass(int q_idx, int irrep, const QResponsePlan *kq_orbits);
    QResponsePlan make_response_plan(int q_idx) const;
    ResponseResult run_non_gamma(int q_idx);
    void init_mp_basis(const QResponsePlan &kq_orbits, ModulePW::PW_Basis_K &mp_basis) const;
    void bind_resp_basis(ModulePW::PW_Basis_K *wfc_basis, double core_ggecut);
    ResponseResult build_response_states(
        int q_idx,
        const QResponsePlan *kq_orbits,
        int nbands,
        int nocc,
        const std::vector<int> &npw_by_k);

    /// lazily built on the first symmetry-reduced displacement pass:
    /// the mode-image table of the crystal operations and the FFT-grid
    /// to G-list map the joint projection consumes
    bool init_orbit_projection();

    // A null kq_orbits keeps the Gamma path. Finite q uses the same
    // k-pair representatives and projector throughout the joint SCF.
    ResponseResult solve_response_orbit(int q_idx, bool electric_field, const QResponsePlan *kq_orbits);
    void orbit_core(int q_idx, int mode, bool electric_field);
    ResponseResult solve_orbit_mode(
        int q_idx,
        int mode,
        bool electric_field,
        const std::vector<std::complex<double>> &potential);

    std::vector<ModeOpImage> orbit_ops_;
    std::vector<int> orbit_ixyz2ipw_;
    bool orbit_ready_ = false;
    ResponseResult run_q0_post(int q_idx);

    /// Project the q=0 response tensors (epsilon_inf, Born charges) onto
    /// the crystal point-group form after compute_born and before the ASR
    /// family and the LO-TO term consume them (QE zstar_eu/symtensor +
    /// dielec/symmatrix parity). No-op under nosym: the raw tensors stay
    /// visible as the audit channel for cross-code comparisons.
    void symmetrize_q0_tensors();
    ResponseResult run_assemble(int q_idx, const QResponsePlan *kq_orbits);

    // ----- response convergence and displacement helpers -----
    static bool outer_converged(double residual, double threshold);
    ResponseResult require_q_converged(int q_idx) const;
    ResponseResult require_projector(int q_idx, int ik) const;
    std::string response_context(
        const char *stage,
        int ik,
        int ib,
        const DFPT_Pert::Mode &mode) const;
    ResponseResult solve_linear_response(
        const char *stage,
        int ik,
        int ib,
        const DFPT_Pert::Mode &mode,
        int lin_max,
        double lin_thr,
        const std::vector<std::complex<double>> &rhs,
        std::vector<std::complex<double>> &solution);
    // Select the shifted Hamiltonian before borrowing its basis. The
    // reference expires on the next change of k, q or response grids.
    bool select_kq(int q_idx, int ik)
    {
        if (last_q_ == q_idx && last_ik_ == ik)
        {
            return false;
        }
        const ModuleBase::Vector3<double> q_cart = data_.get_qvec(q_idx) * ucell_->G;
        hamilt_->set_context(q_cart, ik);
        last_q_ = q_idx;
        last_ik_ = ik;
        return true;
    }

    ResponseResult solve_disp_k(
        const DFPT_Pert::BareDV &bare,
        int ik,
        const std::vector<std::vector<std::complex<double>>> &induced_g,
        int lin_max,
        double lin_thr);
    void stash_converged_disp_response(
        int q_idx,
        int iat,
        int idir,
        const std::vector<std::complex<double>> &v_sc_r,
        int nk,
        int nbands);

    // ----- q=0 solve helpers (dfpt_pw_q0.cpp) -----
    void vel_diag_part(
        int ik,
        int a,
        int nbands,
        std::vector<std::vector<std::complex<double>>> &vel) const;
    void vel_nl_per_atom(
        int ik,
        int a,
        int it,
        int ia,
        int nbands,
        const std::vector<ModuleBase::Vector3<double>> &gk,
        std::vector<std::vector<std::complex<double>>> &vel);
    ResponseResult pos_per_band_solve(
        int ik,
        int a,
        int nbands,
        int lin_max,
        double lin_thr,
        std::vector<std::vector<std::vector<std::complex<double>>>> &yvec);
    ResponseResult efield_per_band_solve(
        int ik,
        int a,
        int nbands,
        int lin_max,
        double lin_thr,
        const std::vector<std::vector<std::vector<std::complex<double>>>> &yr,
        const std::vector<std::vector<std::complex<double>>> &dv_sc);
    void stash_dpsi_efield(
        int q_idx,
        int a,
        int nk,
        int nbands);

    bool wired() const;

    DFPT_PW_Data data_;
    DFPT_Pert pert_;
    DFPT_Stern stern_;
    DFPT_Rho rho_;
    DFPT_Phon phon_;
    DFPT_Q0 q0_;
    ModuleCell::QList qlist_;
    std::unique_ptr<DFPT_HamiltShift> hamilt_;

    psi::Psi<std::complex<double>> gs_psi_;
    /// Set once per init from GS sampling; only Gamma bilinear completion reads it.
    bool gs_time_reversal_reduced_ = false;
    UnitCell *ucell_ = nullptr;
    ModulePW::PW_Basis *pw_rho_ = nullptr;
    ModulePW::PW_Basis_K *pw_wfc_ = nullptr;
    std::vector<ModuleBase::Vector3<double>> full_kmesh_fractional_;
    Structure_Factor *sf_ = nullptr;
    std::vector<double> veff_r_;
    /// ground-state XC potential (valence + core input), copied from the
    /// init context: the nlcc diagonal 2n+1 term consumes it; the copy
    /// owns the storage because the context points at caller stack state
    std::vector<double> vxc_r_;
    ModuleBase::matrix wg_;
    ModuleBase::matrix eig_;
    const XC_First_Order *xc_ = nullptr;
    double ecutwfc_ = 0.0;

    /// Occupied k+q states in the projector basis. Gamma reuses the ground state.
    std::vector<std::vector<std::vector<std::complex<double>>>> occ_kq_;
    /// Corresponding energies in Ry. The Sternheimer shift uses the k leg.
    std::vector<std::vector<double>> eig_kq_;
    ///< remembers the (q_idx, ik) the shifted operator was last cached at
    int last_q_ = -1;
    int last_ik_ = -1;

    int nqx_ = 1, nqy_ = 1, nqz_ = 1;
    std::string qfile_;
    /// MPI rank from the init context (0 for serial); used by the dyn
    /// file writer for the rank-0 output gate
    int myrank_ = 0;
    double mix_beta_ = 0.4;
    std::string asr_type_ = "no";           ///< acoustic sum rule mode on the Gamma matrix
    std::string mix_type_ = "v_sc_broyden"; ///< response SCF mixing scheme
    double kerker_a2_ = 1.0;                ///< Kerker screening a^2, 1/lat0^2 (rho_kerker only)
    int broyden_ndim_ = 8;                  ///< Broyden history depth (rho/v_sc Broyden)
    ///< Broyden on the screening potential for v_sc mode (separate instance
    /// from the density Broyden because the array length differs: nrxx vs npw)
    std::unique_ptr<Base_Mixing::Broyden_Mixing> vsc_broyden_;
    std::unique_ptr<Base_Mixing::Mixing_Data> vsc_broyden_mdata_;
};

} // namespace ModuleDFPT

#endif // DFPT_PW_IMPL_H
