#ifndef DFPT_PW_DATA_H
#define DFPT_PW_DATA_H

#include "source_base/complexmatrix.h"
#include "source_base/matrix.h"
#include "source_base/vector3.h"
#include "source_cell/qlist.h"
#include "source_psi/psi.h"

#include <cmath>
#include <complex>
#include <map>
#include <utility>
#include <vector>

class Plus_U_Base;

namespace ModuleDFPT
{

/// Occupied-band classifier shared by the projector build, the Sternheimer
/// driver, the response-density accumulation and the 2n+1 assembly. A band
/// counts as occupied iff its weight exceeds half of the per-k full
/// reference (band 0 is always the deepest, fully occupied band). A fixed
/// absolute threshold makes the Sternheimer projector jump between k
/// samplings: a smeared Fermi-tail band with weight ~1e-6 lands on either
/// side of 1e-8 depending on where the sampling's Fermi level sits, which
/// opens or closes its empty-state channel in (H-eps)^-1 and changes the
/// converged response at the percent level. The majority criterion keeps
/// that channel open for tail bands (their occupied-type contribution is
/// f-weighted and negligible), reproducing the insulator limit that
/// finite-difference references follow.
inline bool dfpt_band_occupied(const ModuleBase::matrix &wg, int ik, int ib) { return wg(ik, ib) > 0.5 * wg(ik, 0); }

/// Validate the q-point ordering for the polar (dfpt_compute_q0)
/// pipeline: when compute_q0 is on, Gamma must be the FIRST q point
/// (the E-field response, dielectric tensor and Born charges are
/// computed at q index 0 and are only defined at Gamma) and no later
/// q may duplicate Gamma (the polar tensors and LO-TO attach to the
/// first Gamma entry only). Quits with an explicit diagnostic naming
/// the offending index otherwise; a no-op when compute_q0 is off, so
/// arbitrary orderings (e.g. an explicit [X, Gamma] file) stay legal
/// for plain phonon runs.
void validate_q_ordering(const ModuleCell::QList &qlist, bool compute_q0);

class DFPT_PW_Data
{
    // One response direction or displacement mode, indexed by [k][band][local G].
    using DpsiColumn = std::vector<std::vector<std::vector<std::complex<double>>>>;

  public:
    DFPT_PW_Data();
    ~DFPT_PW_Data();

    void init(
        ModuleCell::QList *qlist,
        int nk,
        int nbands,
        int npw_max,
        int nrxx,
        int nspin,
        int nat,
        const Plus_U_Base *dftu);

    void clean();

    int get_nq() const;
    ModuleBase::Vector3<double> get_qvec(int q_idx) const;
    int get_nirr(int q_idx) const;
    std::vector<int> get_irrep_modes(int q_idx, int irrep) const;

    void set_dpsi(
        int q_idx,
        int k_idx,
        int band_idx,
        const std::vector<std::complex<double>> &psi);
    std::vector<std::complex<double>> get_dpsi(int q_idx, int k_idx, int band_idx) const;

    void set_drho_r(int q_idx, int spin, const std::vector<double> &rho);
    std::vector<double> get_drho_r(int q_idx, int spin) const;
    void set_drho_g(int q_idx, int spin, const std::vector<std::complex<double>> &rho);

    /// q-shifted first-order core-density amplitude (G space, npw);
    /// zero-size means no nlcc atoms / not yet computed
    void set_drhoc_g(int q_idx, const std::vector<std::complex<double>> &rho_c);
    std::vector<std::complex<double>> get_drhoc_g(int q_idx) const;
    std::vector<std::complex<double>> get_drho_g(int q_idx, int spin) const;

    void set_dv_r(int q_idx, int spin, const std::vector<double> &v);
    std::vector<double> get_dv_r(int q_idx, int spin) const;

    /// First-order perturbation potential dV stored as complex plane-wave
    /// coefficients (indexed by the rho-grid ig) and as the corresponding
    /// complex real-space array on the shared FFT grid (C1).
    /// The reciprocal coefficients already carry the -i(Delta+q) prefactor
    /// and the atomic phase exp(i(Delta+q).tau); the real-space array is
    /// their inverse Fourier transform, so that dV.psi is a plain cyclic
    /// convolution on the shared grid (apply_dv needs no extra q-phase).
    void set_dv_recip_c(int q_idx, int spin, const std::vector<std::complex<double>> &v);
    std::vector<std::complex<double>> get_dv_recip_c(int q_idx, int spin) const;
    void set_dv_rc(int q_idx, int spin, const std::vector<std::complex<double>> &v);
    std::vector<std::complex<double>> get_dv_rc(int q_idx, int spin) const;

    /// The dynamical matrix at a generic q is complex Hermitian; stored as a
    /// ModuleBase::ComplexMatrix (C5), consumed by DFPT_Phon::diagonalize
    /// through the LapackConnector::zheev wrapper.
    void set_dynmat(int q_idx, const ModuleBase::ComplexMatrix &dm);
    ModuleBase::ComplexMatrix get_dynmat(int q_idx) const;

    /// stash the raw (pre-ASR, pre-LO-TO) dynamical matrix for the dyn
    /// file output; the working dynmat_ is mutated in place by apply_asr
    /// and add_loto at Gamma, so the file writer needs this untouched copy
    void set_dynmat_raw(int q_idx, const ModuleBase::ComplexMatrix &dm);
    ModuleBase::ComplexMatrix get_dynmat_raw(int q_idx) const;
    bool has_dynmat_raw(int q_idx) const;

    /// A failed Gamma solve also invalidates the dependent LO-TO branch.
    void clear_spectrum(int q_idx)
    {
        if (q_idx >= 0 && static_cast<std::size_t>(q_idx) < phon_freq_.size())
        {
            phon_freq_[q_idx].clear();
        }
        if (q_idx == 0)
        {
            phon_freq_loto_.clear();
        }
    }

    void set_phon_freq(int q_idx, const std::vector<double> &freq);
    std::vector<double> get_phon_freq(int q_idx) const;

    void set_dielectric(const ModuleBase::matrix &eps);
    ModuleBase::matrix get_dielectric() const;
    void clear_born() { born_.clear(); }
    void set_born(int atom_idx, const ModuleBase::matrix &z);
    ModuleBase::matrix get_born(int atom_idx) const;

    void set_compute_q0(bool flag) { compute_q0_ = flag; }
    bool get_compute_q0() const { return compute_q0_; }
    void set_loto(bool flag) { loto_ = flag; }
    bool get_loto() const { return loto_; }

    /// q->0 direction of the non-analytic (LO-TO) term, as a unit vector.
    /// The setter normalizes; a null vector falls back to the isotropic
    /// default (1,1,1)/sqrt(3) (documented cubic-crystal default; a general
    /// direction control arrives with the irrep machinery of stage A).
    void set_loto_dir(const ModuleBase::Vector3<double> &dir);
    ModuleBase::Vector3<double> get_loto_dir() const { return loto_dir_; }

    /// signed Gamma frequencies (cm^-1) after the non-analytic LO-TO term
    /// along loto_dir_; empty until add_loto + diagonalize_loto have run
    void set_phon_freq_loto(const std::vector<double> &freq) { phon_freq_loto_ = freq; }
    std::vector<double> get_phon_freq_loto() const { return phon_freq_loto_; }

    /// The perturbation currently being solved: displacement of which linear
    /// atom index (over all atoms) and along which cartesian direction.
    /// Set by DFPT_Pert::build_dv and consumed by DFPT_Pert::apply_dv so the
    /// Stern solver can keep applying the same perturbation per irrep without
    /// re-passing (atom,dir) on every matrix-vector product.
    void set_pert_atom(int atom_idx) { pert_atom_ = atom_idx; }
    int get_pert_atom() const { return pert_atom_; }
    void set_pert_dir(int dir) { pert_dir_ = dir; }
    int get_pert_dir() const { return pert_dir_; }

    void set_is_metal(bool flag) { is_metal_ = flag; }
    bool get_is_metal() const { return is_metal_; }
    void set_dmu(double dmu) { dmu_ = dmu; }
    double get_dmu() const { return dmu_; }

    void set_max_iter(int iter) { max_iter_ = iter; }
    int get_max_iter() const { return max_iter_; }
    void set_conv_thr(double thr) { conv_thr_ = thr; }
    double get_conv_thr() const { return conv_thr_; }

    /// Dedicated knobs of the inner Sternheimer linear solve. Both default
    /// to the inherit sentinel: unless set explicitly they track the outer
    /// mixing values (the historical single-knob behavior), so existing
    /// INPUT files are unaffected.
    void set_lin_max_iter(int iter) { lin_max_iter_ = iter; }
    int get_lin_max_iter() const { return lin_max_iter_ > 0 ? lin_max_iter_ : max_iter_; }
    void set_lin_conv_thr(double thr) { lin_conv_thr_ = thr; }
    double get_lin_conv_thr() const
    {
        if (std::isfinite(lin_conv_thr_) && lin_conv_thr_ <= 0.0)
        {
            return conv_thr_;
        }
        return lin_conv_thr_;
    }

    /// Per-(q, irrep) SCF convergence ledger (B4: sunk from the retired
    /// DFPT_IrrepData adapter). The irrep dimension is a stage-A slot:
    /// today the single fallback irrep 0 carries the full 3N displacement
    /// basis, and DFPT_PW::run records one ledger entry per outer SCF pass
    /// (worst displacement residual of the pass); missing keys read as
    /// not-converged / empty history / iteration 0.
    void set_converged(int q_idx, int irrep, bool flag);
    bool get_converged(int q_idx, int irrep) const;
    void add_residual(int q_idx, int irrep, double r);
    std::vector<double> get_residuals(int q_idx, int irrep) const;
    void set_current_iter(int q_idx, int irrep, int iter);
    int get_current_iter(int q_idx, int irrep) const;

    /// DFT+U interface reservation (U0):
    /// the DFPT modules never read global input state directly; the esolver
    /// layer decides whether DFT+U is active and passes a non-null
    /// Plus_U_Base* only then.
    /// with_u(): a DFT+U provider is wired (dft_plus_u enabled upstream).
    /// u_active(): the provider is additionally usable (occupation matrices
    ///             initialized, which the ground state does when DFT+U
    ///             actually runs; a provider without them stays inactive).
    bool with_u() const { return dftu_ != nullptr; }
    bool u_active() const;
    const Plus_U_Base *get_dftu() const { return dftu_; }

    /// First-order occupation matrices are working responses indexed by q.
    /// Unset or out-of-range reads return an empty vector.
    void set_docc(int q_idx, const std::vector<std::complex<double>> &occ);
    std::vector<std::complex<double>> get_docc(int q_idx) const;

    /// Only the current displacement pass owns these columns. The position
    /// response must survive until the subsequent Born contraction.
    void clear_disp()
    {
        vsc_r_.clear();
        drho_disp_.clear();
        dpsi_disp_.clear();
    }

    /// Start a fresh projector solve, including a retry at the same q.
    /// Keep completed spectra, polar tensors and the per-q ledger.
    void clear_q_resp()
    {
        clear_disp();
        pos_resp_.clear();
        dpsi_efield_.clear();
        dmu_ = 0.0;
        docc_.clear();
    }

    /// Failure also invalidates qualification of the full q list.
    void discard_responses()
    {
        clear_q_resp();
        converged_.clear();
        dynmat_.clear();
        dynmat_raw_.clear();
        phon_freq_.clear();
        phon_freq_loto_.clear();
    }

    /// converged screened response potential of displacement (atom, dir):
    /// the real-space q-shifted complex amplitude v_sc used by the last
    /// Sternheimer iteration of that displacement. The 2n+1 accumulation
    /// needs it to complete the term2 cross section
    /// 2<dpsi^a|dV_ext^b + dV_sc^b|psi> (screening channel).
    void set_vsc_r(int atom_idx, int dir, const std::vector<std::complex<double>> &v);
    std::vector<std::complex<double>> get_vsc_r(int atom_idx, int dir) const;

    /// converged first-order density response (G space) of displacement
    /// (atom, dir): the two-pass 2n+1 accumulation needs it to rebuild the
    /// nlcc kernel input f_xc.(drho_val + drhoc) per displacement, after
    /// the working drho slots hold the last solved displacement
    void set_drho_disp(int atom_idx, int dir, const std::vector<std::complex<double>> &rho);
    std::vector<std::complex<double>> get_drho_disp(int atom_idx, int dir) const;

    /// converged dpsi of displacement (atom, dir), indexed [k][band]; the
    /// two-pass 2n+1 accumulation reads it back after all displacements of
    /// the basis have been solved (the working dpsi slots get overwritten by
    /// later solves).
    void set_dpsi_disp(int atom_idx, int dir, const std::vector<std::vector<std::vector<std::complex<double>>>> &d);
    std::vector<std::vector<std::vector<std::complex<double>>>> get_dpsi_disp(int atom_idx, int dir) const;

    /// conduction-projected position operator P_c r_dir |u_(k,band)> of the
    /// q = 0 mesh, solved exactly as a linear response ((H - eps_band) Y =
    /// -(i/tpiba) dH/dk_dir |u>), indexed [dir][k][band]; the screened Born
    /// charge contraction <dpsi^kappa|P_c r|u> avoids the empty-eigenvector
    /// truncation of the explicit r-matrix sum
    void set_pos_resp(int dir, const std::vector<std::vector<std::vector<std::complex<double>>>> &y);
    std::vector<std::vector<std::vector<std::complex<double>>>> get_pos_resp(int dir) const;

    /// converged screened E-field response dpsi^E(dir) of the q = 0 mesh
    /// (QE solve_e + dfpt_kernel fixed point on the rhs
    /// -(Y^dir + dV_sc^E|psi>)), indexed [dir][k][band]
    void set_dpsi_efield(int dir, const std::vector<std::vector<std::vector<std::complex<double>>>> &d);
    std::vector<std::vector<std::vector<std::complex<double>>>> get_dpsi_efield(int dir) const;

    /// Read-only view of one projected position (Y), field or displacement response.
    /// Borrow only until the response is replaced, resized or discarded.
    class DpsiView
    {
      public:
        explicit DpsiView(const DpsiColumn *column) : column_(column) {}

        bool has_shape(int nk, int nbands) const
        {
            if (!column_ || nk <= 0 || nbands <= 0 || column_->size() != static_cast<size_t>(nk))
            {
                return false;
            }
            for (const std::vector<std::vector<std::complex<double>>> &bands : *column_)
            {
                if (bands.size() != static_cast<size_t>(nbands))
                {
                    return false;
                }
            }
            return true;
        }

        /// A missing band has no vector. A present band may have no local G vectors.
        const std::vector<std::complex<double>> *band(int ik, int ib) const
        {
            if (!column_ || ik < 0 || static_cast<size_t>(ik) >= column_->size())
            {
                return nullptr;
            }
            const std::vector<std::vector<std::complex<double>>> &bands = (*column_)[ik];
            if (ib < 0 || static_cast<size_t>(ib) >= bands.size())
            {
                return nullptr;
            }
            return &bands[ib];
        }

      private:
        const DpsiColumn *column_;
    };

    DpsiView position_leg(int dir) const
    {
        const bool present = dir >= 0 && static_cast<size_t>(dir) < pos_resp_.size();
        const DpsiColumn *column = present ? &pos_resp_[dir] : nullptr;
        return DpsiView(column);
    }

    DpsiView field_leg(int dir) const
    {
        const bool present = dir >= 0 && static_cast<size_t>(dir) < dpsi_efield_.size();
        const DpsiColumn *column = present ? &dpsi_efield_[dir] : nullptr;
        return DpsiView(column);
    }

    DpsiView disp_leg(int atom_idx, int dir) const
    {
        if (atom_idx < 0 || dir < 0 || dir >= 3)
        {
            return DpsiView(nullptr);
        }
        const size_t mode = 3 * static_cast<size_t>(atom_idx) + dir;
        const DpsiColumn *column = mode < dpsi_disp_.size() ? &dpsi_disp_[mode] : nullptr;
        return DpsiView(column);
    }

  private:
    ModuleCell::QList *qlist_ = nullptr;

    int nk_ = 0;
    int nbands_ = 0;
    int npw_max_ = 0;
    int nrxx_ = 0;
    int nspin_ = 1;
    int nat_ = 0;

    /// first-order wavefunction response, indexed [q][k][band]; each entry is
    /// the dpsi on the k+q basis for that band (a vector of complex coefficients).
    std::vector<std::vector<std::vector<std::vector<std::complex<double>>>>> dpsi_;

    std::vector<std::vector<std::vector<double>>> drho_r_;
    std::vector<std::vector<std::vector<std::complex<double>>>> drho_g_;
    ///< q-shifted first-order core density (G space), [q]
    std::vector<std::vector<std::complex<double>>> drhoc_g_;

    std::vector<std::vector<std::vector<double>>> dv_r_;

    std::vector<std::vector<std::vector<std::complex<double>>>> dv_recip_c_;
    std::vector<std::vector<std::vector<std::complex<double>>>> dv_rc_;

    std::vector<ModuleBase::ComplexMatrix> dynmat_;
    /// pre-ASR / pre-LO-TO copies for the dyn file output ([q])
    std::vector<ModuleBase::ComplexMatrix> dynmat_raw_;
    std::vector<std::vector<double>> phon_freq_;

    bool compute_q0_ = false;
    bool loto_ = false;
    ModuleBase::Vector3<double> loto_dir_{1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0)};
    std::vector<double> phon_freq_loto_;
    int pert_atom_ = -1;
    int pert_dir_ = -1;
    ModuleBase::matrix dielectric_;
    std::vector<ModuleBase::matrix> born_;

    /// The classification belongs to the ground state, the Fermi-level shift to the response.
    bool is_metal_ = false;
    double dmu_ = 0.0;

    /// DFT+U reservation state (U0)
    const Plus_U_Base *dftu_ = nullptr;
    std::vector<std::vector<std::complex<double>>> docc_;

    /// converged v_sc per displacement (atom, dir): [3*nat] entries
    std::vector<std::vector<std::complex<double>>> vsc_r_;

    /// converged first-order density per displacement (atom, dir): [3*nat]
    std::vector<std::vector<std::complex<double>>> drho_disp_;

    /// converged dpsi per displacement (atom, dir): [3*nat][k][band] entries
    std::vector<DpsiColumn> dpsi_disp_;

    /// conduction-projected position response P_c r_dir|u> per direction:
    /// [3][k][band] entries
    std::vector<DpsiColumn> pos_resp_;

    /// converged E-field response dpsi^E per direction: [3][k][band]
    std::vector<DpsiColumn> dpsi_efield_;

    int max_iter_ = 100;
    double conv_thr_ = 1e-8;

    /// inner Sternheimer knobs; <=0 / <=0.0 is the inherit sentinel
    /// resolved at read time by the getters (keeps tracking the outer
    /// values until set explicitly)
    int lin_max_iter_ = 0;
    double lin_conv_thr_ = -1.0;

    ///< per-(q, irrep) SCF ledger (B4: absorbed from DFPT_IrrepData)
    std::map<std::pair<int, int>, bool> converged_;
    std::map<std::pair<int, int>, std::vector<double>> residuals_;
    std::map<std::pair<int, int>, int> current_iter_;

    bool is_initialized_ = false;

    void allocate_memory();
    void deallocate_memory();
};

} // namespace ModuleDFPT

#endif // DFPT_PW_DATA_H
