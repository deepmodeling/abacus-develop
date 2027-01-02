// Displacement response and the screened potential shared with the electric-field solve.
#include "dfpt_pw_impl.h"

#include "dfpt_convergence.h"
#include "dfpt_pw_data.h"
#include "dfpt_xc_response.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"

#include <cmath>
#include <complex>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>

namespace ModuleDFPT
{

DFPT_PW::ResponseResult DFPT_PW::Impl::xc_potential(
    const ModuleBase::Vector3<double> &q_cart,
    const std::vector<std::complex<double>> &drho_g,
    const std::vector<std::complex<double>> *drhoc_g,
    std::vector<std::complex<double>> &dvxc_r) const
{
    const int npw = pw_rho_->npw;
    const int nrxx = pw_rho_->nrxx;
    if (static_cast<int>(drho_g.size()) != npw)
    {
        return ResponseResult::failure("Missing valence density response for XC");
    }
    if (drhoc_g != nullptr && static_cast<int>(drhoc_g->size()) != npw)
    {
        return ResponseResult::failure("Missing core density response for XC");
    }
    std::vector<std::complex<double>> drho_r(nrxx);
    const std::complex<double> *val_recip = drho_g.data();
    std::complex<double> *val_real = drho_r.data();
    pw_rho_->recip2real(val_recip, val_real);
    if (drhoc_g != nullptr)
    {
        std::vector<std::complex<double>> drhoc_r(nrxx);
        const std::complex<double> *core_recip = drhoc_g->data();
        std::complex<double> *core_real = drhoc_r.data();
        pw_rho_->recip2real(core_recip, core_real);
        for (int ir = 0; ir < nrxx; ++ir)
        {
            drho_r[ir] += drhoc_r[ir];
        }
    }
    dvxc_r.resize(nrxx);
    if (xc_ == nullptr || !compute_dvxc(*xc_, *pw_rho_, q_cart, drho_r, dvxc_r))
    {
        return ResponseResult::failure("Invalid DFPT XC kernel or response grid");
    }
    return ResponseResult::success();
}

DFPT_PW::ResponseResult DFPT_PW::Impl::assemble_v_sc(
    int q_idx,
    int moved_atom,
    const ModuleBase::Vector3<double> &q_cart,
    const std::vector<std::complex<double>> &drho_in_g,
    std::vector<std::complex<double>> &v_sc_r) const
{
    if (moved_atom >= ucell_->nat)
    {
        return ResponseResult::failure("Unknown atom in screening potential");
    }
    const bool with_core = moved_atom >= 0 && ucell_->atoms[ucell_->iat2it[moved_atom]].ncpp.nlcc;
    std::vector<std::complex<double>> drhoc_g;
    if (with_core)
    {
        drhoc_g = data_.get_drhoc_g(q_idx);
    }
    const std::vector<std::complex<double>> *core_g = with_core ? &drhoc_g : nullptr;
    std::vector<std::complex<double>> dvxc_r;
    const ResponseResult xc_status = xc_potential(q_cart, drho_in_g, core_g, dvxc_r);
    if (!xc_status.ok)
    {
        return xc_status;
    }
    std::vector<std::complex<double>> dv_ha_g;
    const ModuleBase::Vector3<double> q_frac = data_.get_qvec(q_idx);
    rho_.v_hartree_frac(q_frac, drho_in_g, dv_ha_g);
    const int nrxx = pw_rho_->nrxx;
    v_sc_r.resize(nrxx);
    const std::complex<double> *vh_recip = dv_ha_g.data();
    std::complex<double> *vh_real = v_sc_r.data();
    pw_rho_->recip2real(vh_recip, vh_real);
    for (int ir = 0; ir < nrxx; ++ir)
    {
        v_sc_r[ir] += dvxc_r[ir];
    }
    return ResponseResult::success();
}

DFPT_PW::ResponseResult DFPT_PW::Impl::solve_disp_k(
    const DFPT_Pert::BareDV &bare,
    int ik,
    const std::vector<std::vector<std::complex<double>>> &induced_g,
    int lin_max,
    double lin_thr)
{
    const int nbands = gs_psi_.get_nbands();
    const bool debug_solve = getenv("DFPT_DEBUG") != nullptr;
    const DFPT_KQ_Basis &kq = hamilt_->basis();
    std::vector<std::vector<std::complex<double>>> dv_psi = pert_.bare_dv_psi(bare, kq, ik, gs_psi_);
    const bool induced_ok = static_cast<int>(induced_g.size()) == nbands;
    for (int ib = 0; ib < nbands; ++ib)
    {
        if (!dfpt_band_occupied(wg_, ik, ib))
        {
            continue;
        }
        std::vector<std::complex<double>> &rhs_g = dv_psi[ib];
        const bool same_npw = induced_ok && rhs_g.size() == induced_g[ib].size();
        if (rhs_g.empty() || !same_npw)
        {
            const std::string context = response_context("displacement_inner", ik, ib, bare.mode);
            const std::string message =
                "DFPT response failure: " + context + " reason=InvalidInput missing response leg";
            return ResponseResult::failure(message);
        }
        for (size_t ig = 0; ig < rhs_g.size(); ++ig)
        {
            rhs_g[ig] = -(rhs_g[ig] + induced_g[ib][ig]);
        }
        std::vector<std::complex<double>> dpsi_g;
        const ResponseResult band =
            solve_linear_response("displacement_inner", ik, ib, bare.mode, lin_max, lin_thr, rhs_g, dpsi_g);
        if (!band.ok)
        {
            return band;
        }
        if (debug_solve)
        {
            double dpsi_norm2 = 0.0;
            double rhs_norm2 = 0.0;
            for (size_t ig = 0; ig < dpsi_g.size(); ++ig)
            {
                dpsi_norm2 += std::norm(dpsi_g[ig]);
                rhs_norm2 += std::norm(rhs_g[ig]);
            }
            const double dpsi_norm = std::sqrt(dpsi_norm2);
            const double rhs_norm = std::sqrt(rhs_norm2);
            std::cout << "DBG solve ik=" << ik << " ib=" << ib << " eps=" << eig_(ik, ib) << " res=" << band.residual
                      << " |dpsi|=" << dpsi_norm << " |rhs|=" << rhs_norm
                      << " finite=" << (std::isfinite(dpsi_norm) ? 1 : 0) << std::endl;
        }
        data_.set_dpsi(bare.mode.q_idx, ik, ib, dpsi_g);
    }
    return ResponseResult::success();
}

void DFPT_PW::Impl::stash_converged_disp_response(
    int q_idx,
    int iat,
    int idir,
    const std::vector<std::complex<double>> &v_sc_r,
    int nk,
    int nbands)
{
    data_.set_vsc_r(iat, idir, v_sc_r);
    // An NLCC species couples to every converged displacement column.
    if (has_nlcc())
    {
        const int spin = 0;
        const std::vector<std::complex<double>> drho_g = data_.get_drho_g(q_idx, spin);
        data_.set_drho_disp(iat, idir, drho_g);
    }
    std::vector<std::vector<std::vector<std::complex<double>>>> disp(
        nk, std::vector<std::vector<std::complex<double>>>(nbands));
    for (int ik = 0; ik < nk; ++ik)
    {
        for (int ib = 0; ib < nbands; ++ib)
        {
            disp[ik][ib] = data_.get_dpsi(q_idx, ik, ib);
        }
    }
    data_.set_dpsi_disp(iat, idir, disp);
}

namespace
{

void debug_iter_snapshot(
    int iter,
    const std::vector<std::complex<double>> &drho_in_g,
    const std::vector<std::complex<double>> &v_sc_r,
    int npw,
    int nrxx)
{
    double dh = 0.0;
    double dv = 0.0;
    for (int ig = 0; ig < npw; ++ig)
    {
        dh += std::norm(drho_in_g[ig]);
    }
    for (int ir = 0; ir < nrxx; ++ir)
    {
        dv += std::norm(v_sc_r[ir]);
    }
    std::cout << "DBG iter=" << iter << " |drho_in_g|=" << std::sqrt(dh) << " |v_sc_r|=" << std::sqrt(dv) << std::endl;
}

void debug_h_consistency(
    DFPT_HamiltShift &h, const std::vector<std::vector<std::complex<double>>> &occ_k, const std::vector<double> &eig)
{
    std::cout << "DBG occ_kq nstates=" << occ_k.size() << std::endl;
    for (size_t m = 0; m < occ_k.size(); ++m)
    {
        h.set_shift(0.0);
        std::vector<std::complex<double>> hp(occ_k[m].size());
        h.apply(occ_k[m].data(), hp.data());
        std::complex<double> dot(0.0, 0.0);
        for (size_t i = 0; i < hp.size(); ++i)
        {
            dot += std::conj(occ_k[m][i]) * hp[i];
        }
        std::cout << "DBG   <psi_" << m << "|H|psi_" << m << "> = " << dot.real() << " + i " << dot.imag()
                  << "  (nscf eig " << (m < eig.size() ? eig[m] : 0.0) << ")" << std::endl;
        std::cout << "DBG   <psi_" << m << "|T+Vnl|psi_" << m << "> = " << h.debug_t_vnl(occ_k[m]) << std::endl;
        std::cout << "DBG   <psi_" << m << "|V(wfc-path)|psi_" << m << "> = " << h.debug_v_wfc(occ_k[m]) << std::endl;
    }
}

} // namespace

DFPT_PW::ResponseResult DFPT_PW::Impl::solve_displacement(int q_idx, int iat, int idir)
{
    return solve_displacement(q_idx, iat, idir, std::vector<std::complex<double>>());
}

DFPT_PW::ResponseResult DFPT_PW::Impl::solve_displacement(
    int q_idx,
    int iat,
    int idir,
    const std::vector<std::complex<double>> &v_sc_seed)
{
    ModuleBase::TITLE("DFPT_PW", "solve_displacement");
    ModuleBase::timer::Scope timer("DFPT_PW", "solve_displacement");
    if (!wired() || hamilt_ == nullptr)
    {
        return ResponseResult::success();
    }
    const ModuleBase::Vector3<double> q_frac = data_.get_qvec(q_idx);
    const ModuleBase::Vector3<double> q_cart = q_frac * ucell_->G;
    const int nrxx = pw_rho_->nrxx;
    const int npw = pw_rho_->npw;
    const int nk = gs_psi_.get_nk();
    const int nbands = gs_psi_.get_nbands();
    const bool dbg = (getenv("DFPT_DEBUG") != nullptr);

    const DFPT_Pert::BareDV bare = pert_.build_dv(q_idx, iat, idir, data_);
    // The core response is fixed throughout this displacement solve.
    rho_.compute_drhoc(*ucell_, iat, idir, q_idx, data_);
    rho_.reset_mixing(q_idx);
    data_.set_drho_g(q_idx, 0, std::vector<std::complex<double>>(npw, std::complex<double>(0.0, 0.0)));

    const int outer_max = data_.get_max_iter();
    const double outer_thr = data_.get_conv_thr();
    const int lin_max = data_.get_lin_max_iter();
    const double lin_thr = data_.get_lin_conv_thr();

    bool converged = false;
    double residual = 0.0;
    int n_iter_done = 0;
    // Keep the field used by the solve separate from the next mixed input.
    std::vector<std::complex<double>> v_sc_r;
    // Potential mixing and density mixing use different residual metrics.
    const bool vsc_mode = (mix_type_ == "v_sc_plain" || mix_type_ == "v_sc_broyden");
    std::vector<std::complex<double>> v_sc_in_r(nrxx, std::complex<double>(0.0, 0.0));
    if (!v_sc_seed.empty())
    {
        // Restart from the projected screening potential, if supplied.
        if (static_cast<int>(v_sc_seed.size()) == nrxx)
        {
            v_sc_in_r = v_sc_seed;
        }
        else
        {
            ModuleBase::WARNING("DFPT_PW::solve_displacement", "v_sc seed size mismatch; ignoring");
        }
    }
    // Real-space potentials and reciprocal-space densities need separate Broyden histories.
    const bool vsc_broyden = (mix_type_ == "v_sc_broyden");
    if (vsc_broyden && !vsc_broyden_)
    {
        vsc_broyden_.reset(new Base_Mixing::Broyden_Mixing(broyden_ndim_));
    }
    if (vsc_broyden)
    {
        vsc_broyden_->reset();
        vsc_broyden_mdata_.reset(new Base_Mixing::Mixing_Data());
        vsc_broyden_->init_mixing_data(*vsc_broyden_mdata_, nrxx, sizeof(std::complex<double>));
    }
    for (int iter = 0; iter < outer_max && !converged; ++iter)
    {
        if (vsc_mode)
        {
            // use the mixed screening potential directly (the density is
            // only rebuilt from the converged potential for the 2n+1)
            v_sc_r = v_sc_in_r;
        }
        else
        {
            const std::vector<std::complex<double>> drho_in_g = data_.get_drho_g(q_idx, 0);
            const ResponseResult screening = assemble_v_sc(q_idx, iat, q_cart, drho_in_g, v_sc_r);
            if (!screening.ok)
            {
                return screening;
            }
        }
        if (dbg)
        {
            debug_iter_snapshot(iter, data_.get_drho_g(q_idx, 0), v_sc_r, npw, nrxx);
        }

        for (int ik = 0; ik < nk; ++ik)
        {
            const ResponseResult projector = require_projector(q_idx, ik);
            if (!projector.ok)
            {
                return projector;
            }
            if (static_cast<int>(occ_kq_.size()) <= ik || occ_kq_[ik].empty())
            {
                if (dbg)
                {
                    std::cout << "DBG skip ik=" << ik << " no occ_kq" << std::endl;
                }
                continue;
            }
            const bool switched = select_kq(q_idx, ik);
            if (dbg && switched)
            {
                debug_h_consistency(*hamilt_, occ_kq_[ik], eig_kq_[ik]);
            }
            const DFPT_KQ_Basis &kq = hamilt_->basis();
            std::vector<std::vector<std::complex<double>>> dv_sc;
            pert_.apply_vr(ik, v_sc_r, gs_psi_, kq, dv_sc);
            const ResponseResult disp_k = solve_disp_k(bare, ik, dv_sc, lin_max, lin_thr);
            if (!disp_k.ok)
            {
                return disp_k;
            }
        }

        rho_.compute_drho(gs_psi_, wg_, q_idx, data_);
        if (vsc_mode)
        {
            // Mix the potential obtained from the output density.
            std::vector<std::complex<double>> v_sc_out_r;
            const std::vector<std::complex<double>> drho_out_g = data_.get_drho_g(q_idx, 0);
            const ResponseResult screening = assemble_v_sc(q_idx, iat, q_cart, drho_out_g, v_sc_out_r);
            if (!screening.ok)
            {
                return screening;
            }
            if (vsc_broyden)
            {
                // Broyden on the real-space potential: push, cal_coef, mix
                std::function<void(std::complex<double> *)> screen = std::function<void(std::complex<double> *)>();
                const double beta = mix_beta_;
                std::function<void(std::complex<double> *, const std::complex<double> *, const std::complex<double> *)>
                    mix_cb = std::function<void(
                        std::complex<double> *, const std::complex<double> *, const std::complex<double> *)>(
                        [nrxx, beta](
                            std::complex<double> *out, const std::complex<double> *in, const std::complex<double> *F)
                        {
                            for (int i = 0; i < nrxx; ++i)
                            {
                                out[i] = in[i] + beta * F[i];
                            }
                        });
                vsc_broyden_->push_data(*vsc_broyden_mdata_, v_sc_in_r.data(), v_sc_out_r.data(), screen, mix_cb, true);
                vsc_broyden_->cal_coef(
                    *vsc_broyden_mdata_, std::function<double(std::complex<double> *, std::complex<double> *)>(
                                             [nrxx](std::complex<double> *a, std::complex<double> *b)
                                             {
                                                 double s = 0.0;
                                                 for (int i = 0; i < nrxx; ++i)
                                                 {
                                                     s += (a[i] * std::conj(b[i])).real();
                                                 }
#ifdef __MPI
                                                 // pool-global inner product: each rank sums
                                                 // its FFT slab share only, and the Gram system
                                                 // must be identical on every rank
                                                 Parallel_Reduce::reduce_pool(s);
#endif
                                                 return s;
                                             }));
                // residual from the unmixed in/out difference; the norms
                // are pool-global quantities (rank-local FFT slabs)
                double dn2 = 0.0;
                double o2 = 0.0;
                for (int ir = 0; ir < nrxx; ++ir)
                {
                    dn2 += std::norm(v_sc_out_r[ir] - v_sc_in_r[ir]);
                    o2 += std::norm(v_sc_out_r[ir]);
                }
#ifdef __MPI
                Parallel_Reduce::reduce_pool(dn2);
                Parallel_Reduce::reduce_pool(o2);
#endif
                residual = response_relative_residual(dn2, o2);
                vsc_broyden_->mix_data(*vsc_broyden_mdata_, v_sc_in_r.data());
            }
            else
            {
                // plain beta mix on the real-space potential; the norms are
                // pool-global quantities (rank-local FFT slabs)
                double dn2 = 0.0;
                double o2 = 0.0;
                for (int ir = 0; ir < nrxx; ++ir)
                {
                    const std::complex<double> delta = v_sc_out_r[ir] - v_sc_in_r[ir];
                    dn2 += std::norm(delta);
                    o2 += std::norm(v_sc_out_r[ir]);
                    v_sc_in_r[ir] += mix_beta_ * delta;
                }
#ifdef __MPI
                Parallel_Reduce::reduce_pool(dn2);
                Parallel_Reduce::reduce_pool(o2);
#endif
                residual = response_relative_residual(dn2, o2);
            }
            // data_ retains the density computed with v_sc_r for the 2n+1 assembly.
        }
        else
        {
            rho_.mix_drho(q_idx, data_);
            residual = rho_.get_residual(q_idx, data_);
        }
        // default iteration trace (GS-SCF style); the DFPT_DEBUG snapshots
        // above stay opt-in diagnostics. Formatting goes through a local
        // buffer so the stream flags/precision are never disturbed for
        // the surrounding output (setprecision pollution degraded the
        // DBG snapshots of the next iteration)
        {
            std::ostringstream trace;
            trace << "  DFPT mix iter=" << std::setw(3) << std::right << iter + 1 << "/" << outer_max
                  << " residual=" << std::setprecision(3) << std::scientific << residual << " (thr "
                  << std::setprecision(1) << std::scientific << outer_thr << ")" << std::endl;
            std::cout << trace.str();
        }
        if (dbg)
        {
            std::cout << "DBG iter=" << iter << " residual=" << residual << " conv_thr=" << outer_thr << std::endl;
        }
        if (!std::isfinite(residual))
        {
            std::ostringstream message;
            message << "DFPT response failure: stage=displacement q_index=" << q_idx
                    << " reason=NonFinite residual=unavailable";
            const std::string reason = message.str();
            return ResponseResult::failure(reason);
        }
        converged = outer_converged(residual, outer_thr);
        ++n_iter_done;
    }
    // convergence summary in the efield-solve style; names the state
    // explicitly instead of failing silently at max_iter; formatted in a
    // local buffer for the same stream-state reason
    {
        std::ostringstream summary;
        summary << "DFPT disp q=(" << q_frac.x << "," << q_frac.y << "," << q_frac.z << ") atom=" << iat + 1 << "("
                << ucell_->atoms[ucell_->iat2it[iat]].label << ") dir=" << static_cast<char>('x' + idir) << " "
                << (converged ? "converged" : "NOT converged (max_iter reached)") << ", residual=" << std::scientific
                << std::setprecision(6) << residual << " (iter=" << n_iter_done << ")" << std::endl;
        std::cout << summary.str();
    }
    if (!converged)
    {
        std::ostringstream oss;
        oss << "DFPT response failure: stage=displacement q_index=" << q_idx << " atom=" << iat + 1
            << " direction=" << static_cast<char>('x' + idir) << " iterations=" << n_iter_done << " limit=" << outer_max
            << " residual=" << std::scientific << std::setprecision(6) << residual << " threshold=" << outer_thr
            << " q_direct=(" << q_frac.x << "," << q_frac.y << "," << q_frac.z
            << "). The response did not converge; stopping before caching or assembly.";
        const std::string reason = oss.str();
        return ResponseResult::failure(reason);
    }
    stash_converged_disp_response(q_idx, iat, idir, v_sc_r, nk, nbands);

    return {true, residual, {}};
}

} // namespace ModuleDFPT
