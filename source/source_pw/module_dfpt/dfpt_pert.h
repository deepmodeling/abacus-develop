#ifndef DFPT_PERT_H
#define DFPT_PERT_H

#include "dfpt_kq_basis.h"
#include "dfpt_pw_data.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/unitcell.h"
#include "source_psi/psi.h"

class Structure_Factor;

namespace ModuleDFPT
{

class DFPT_Pert
{
  public:
    DFPT_Pert();
    ~DFPT_Pert();

    void init(
        UnitCell &ucell,
        ModulePW::PW_Basis *pw_rho,
        ModulePW::PW_Basis_K *pw_wfc,
        Structure_Factor &sf);

    /// C5: read access to the ground-state wfc basis for the dynamical-matrix
    /// contractions in DFPT_Phon::accumulate_electron.
    ModulePW::PW_Basis_K *get_pw_wfc() const { return pw_wfc_; }
    ModulePW::PW_Basis *get_pw_rho() const { return pw_rho_; }

    /// Identify the physical column in the solver and in failure reports.
    /// A negative atom denotes a fixed-ion response.
    struct Mode
    {
        int q_idx;
        int atom;
        int dir;
    };

    /// One displacement on the current FFT grid. The local field is the
    /// periodic amplitude in Ry/bohr, with q_cart in units of 2 pi / lat0.
    struct BareDV
    {
        Mode mode;
        ModuleBase::Vector3<double> q_cart;
        std::vector<std::complex<double>> dv_loc_r;
    };

    BareDV build_dv(
        int q_idx,
        int atom_idx,
        int dir,
        const DFPT_PW_Data &response) const;

    /// Return the bare action in band and outgoing G order. The caller
    /// decides whether a missing band is occupied. The outgoing basis
    /// must be prepared for this k and bare.q_cart on the same FFT grids.
    std::vector<std::vector<std::complex<double>>> bare_dv_psi(
        const BareDV &bare,
        const DFPT_KQ_Basis &kq,
        int k_idx,
        const psi::Psi<std::complex<double>> &psi_g) const;

    /// C5: real-space kernel of the same-atom second-order LOCAL potential
    /// d2V_loc(r) = d^2 V_loc / d tau_{da} d tau_{db} (both displacement
    /// dressings e^{i q.R} multiply on the SAME atom, so the cell sum
    /// collapses to G = 2q mod integers: the kernel is nonzero only when 2q
    /// is reciprocal, in which case every integer G survives with its own
    /// phase and the kernel equals the plain q=0 one,
    /// -w_da w_db Vloc(|w|) exp(i w.tau)). The caller gates on 2q reciprocal
    /// and skips otherwise. Returned on the shared real-space grid; its
    /// expectation value with |u(r)|^2 enters the electronic dynamical
    /// matrix (anharmonic term).
    void d2vloc_r(
        int atom_idx,
        int da,
        int db,
        std::vector<std::complex<double>> &dv2_r) const;

    /// C5: same-atom second-order NONLOCAL potential acting on psi,
    /// chi_n(G'') = (d^2 Vnl / d tau_{da} d tau_{db}) |psi_n> on the
    /// q_eff-shifted basis (q_eff = q when q is itself a reciprocal vector,
    /// otherwise 2q: the second-order potential carries wavevector 2q;
    /// normal-conserving separable case). The terms come from the phase
    /// derivatives of the out (q_eff-shifted) and in (k+G') projectors of
    /// the SAME displaced atom; they reduce to zero for a uniform
    /// translation at q=0 (acoustic consistency).
    void apply_d2vnl(
        int atom_idx,
        int da,
        int db,
        const ModuleBase::Vector3<double> &q_eff,
        const psi::Psi<std::complex<double>> &psi,
        int k_idx,
        std::vector<std::vector<std::complex<double>>> &d2v_psi) const;

    /// Build the beta-projector array (in the ABACUS vkb convention) for a
    /// single atom on an arbitrary k-shifted reciprocal vector list:
    ///   vkb[mu][ielem] = (-i)^l * Ylm(Ghat) * (4pi/sqrt(Omega) *
    ///                        integral beta(r) j_l(g r) r dr) * exp(-i 2pi G.tau)
    /// with G in 2*pi/lat0 units, g = |G| * tpiba (bohr^-1), and tau
    /// in the structure-factor coordinate convention. Supports l=0..3.
    /// Usable for both the incoming k basis (G = k+G') and the outgoing DFPT
    /// k+q basis (G = k+q+G''), so the atomic phase is correct on either side.
    /// DFPT_Q0 reuses the same projectors for the velocity operator.
    void build_vkb(
        int it,
        int ia,
        const std::vector<ModuleBase::Vector3<double>> &gk,
        std::vector<std::vector<std::complex<double>>> &vkb) const;

    /// Differentiate the beta projector with respect to k_dir in 2*pi/lat0 units.
    /// Include the atomic phase (-i 2pi tau_dir), the radial chain rule
    /// and the real-harmonic direction derivative. The regular limit retains
    /// the nonzero p gradient at G=0 for the velocity in DFPT_Q0::pos_matrix.
    void build_vkb_dk(
        int it,
        int ia,
        int dir,
        const std::vector<ModuleBase::Vector3<double>> &gk,
        std::vector<std::vector<std::complex<double>>> &vkb,
        std::vector<std::vector<std::complex<double>>> &dvkb) const;

    /// radial part (4pi/sqrt(Omega)) Integral beta(r) j_l(g r) r dr at g (bohr^-1)
    double radial_vq(int it, int ib, double g) const;

    /// C7: apply a complex real-space potential on the shared FFT grid to
    /// every band of psi (k basis), delivering |v psi> on the k+q basis.
    /// The potential is the q-shifted complex periodic amplitude (the same
    /// convention as dv_loc_r); the DFPT self-consistent loop uses it for the
    /// screened response potential (Hartree + XC) of the mixed density.
    /// Borrow the outgoing basis for this k for the duration of the FFTs.
    void apply_vr(
        int k_idx,
        const std::vector<std::complex<double>> &v_rc,
        const psi::Psi<std::complex<double>> &psi,
        const DFPT_KQ_Basis &kq,
        std::vector<std::vector<std::complex<double>>> &dv_psi) const;

    /// Grid helper: reconstruct the cartesian reciprocal vector (in 2*pi/lat0
    /// units) of rho-grid index ig from the shared FFT-grid (ix,iy,iz) mapping.
    /// A stateless building block exposed publicly so the serial analytic
    /// tests can validate the rho-grid G layout directly.
    void rho_gvec(int ig, ModuleBase::Vector3<double> &gcar) const;

    /// First derivative of the local potential on the density grid (Ry/bohr).
    /// q_frac is in fractional reciprocal coordinates. Only the constant
    /// harmonic G+q is omitted from the displacement derivative.
    void dvloc_frac(
        int atom_idx,
        int dir,
        const ModuleBase::Vector3<double> &q_frac,
        std::vector<std::complex<double>> &dv_loc_g) const;

    /// C1: first-order NONLOCAL potential acting on psi (normal-conserving
    /// separable case), for one displaced atom in direction dir.
    /// Uses the identity (GS exp(-2pi gk.tau) projector convention)
    ///   dVnl/dtau_a |psi> = -i (k+q+G'')_a * (Vnl |psi>)
    ///                       + Vnl[ i (k+G')_a |psi> ]
    /// so only two applications of the ground-state nonlocal operator on the
    /// DFPT k+q outgoing basis are needed (dsVnl contribution per pair is
    /// i (q+G''-G')_a times the zero-order matrix element).
    /// USPP/ultrasoft and spin-orbit projectors are rejected for now.
    /// Stateless building block validated by the serial analytic tests
    /// against an operator finite difference.
    void dVnl_dtau(
        int atom_idx,
        int dir,
        const ModuleBase::Vector3<double> &q,
        const psi::Psi<std::complex<double>> &psi,
        int k_idx,
        std::vector<std::vector<std::complex<double>>> &dv_psi);

  private:
    UnitCell *ucell_ = nullptr;
    ModulePW::PW_Basis *pw_rho_ = nullptr;
    ModulePW::PW_Basis_K *pw_wfc_ = nullptr;
    Structure_Factor *sf_ = nullptr;

    bool has_psi_k(int ik, const psi::Psi<std::complex<double>> &psi_g) const;

    /// Use exactly the outgoing G order of the local term in the same bare action.
    void dVnl_on_kq(
        int atom_idx,
        int dir,
        const DFPT_KQ_Basis &kq,
        const psi::Psi<std::complex<double>> &psi,
        int k_idx,
        std::vector<std::vector<std::complex<double>>> &dv_psi) const;

    /// The local pseudopotential Vloc(g^2) at an arbitrary magnitude:
    ///  Coulomb atoms use the analytic form, numeric pseudopotentials reuse the
    ///  radial-mesh Fourier transform of vl_pw.cpp::vloc_of_g at |g| themselves.
    double vloc_at_g(int it, double g2) const;
    /// linear atom index -> (type, picture) of ucell_.
    void atom_index(int atom_idx, int &it, int &ia) const;

    /// first-order Hubbard potential dV_U (U0 reservation, C1 frozen term).
    void build_dv_u(
        int q_idx,
        int atom_idx,
        int dir,
        const DFPT_PW_Data &response) const;
};

} // namespace ModuleDFPT

#endif // DFPT_PERT_H
