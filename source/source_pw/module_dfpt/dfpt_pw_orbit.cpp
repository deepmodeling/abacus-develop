// Coupled Cartesian response solve. The density vector of ALL Cartesian
// perturbations is projected before constructing the next screening
// potential. Gamma keeps the GS gauge; finite q uses its per-q NSCF plan.
#include "dfpt_pw_impl.h"

#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <vector>

namespace ModuleDFPT
{
namespace
{
using Complex = std::complex<double>;

double orbit_defect(const std::vector<Complex> &input, const std::vector<Complex> &output)
{
    double change = 0.0;
    double norm = 0.0;
    for (size_t i = 0; i < input.size(); ++i)
    {
        change += std::norm(output[i] - input[i]);
        norm += std::norm(output[i]);
    }
#ifdef __MPI
    Parallel_Reduce::reduce_pool(change);
    Parallel_Reduce::reduce_pool(norm);
#endif
    if (!std::isfinite(change) || !std::isfinite(norm))
    {
        return std::numeric_limits<double>::max();
    }
    if (norm == 0.0)
    {
        return change == 0.0 ? 0.0 : std::numeric_limits<double>::max();
    }
    return std::sqrt(change / norm);
}

void mix_orbit(
    Base_Mixing::Broyden_Mixing &mixer,
    Base_Mixing::Mixing_Data &history,
    const std::vector<Complex> &output,
    const std::vector<double> &weights,
    double beta,
    bool broyden,
    std::vector<Complex> &input)
{
    const int size = static_cast<int>(input.size());
    const std::function<void(Complex *, const Complex *, const Complex *)> combine =
        [size, beta, &weights](Complex *mixed, const Complex *previous, const Complex *residual)
    {
        for (int i = 0; i < size; ++i)
        {
            mixed[i] = previous[i] + beta * weights[i] * residual[i];
        }
    };
    if (broyden)
    {
        const std::function<void(Complex *)> screen;
        const std::function<double(Complex *, Complex *)> inner = [size](Complex *a, Complex *b)
        {
            double dot = 0.0;
            for (int i = 0; i < size; ++i)
            {
                dot += (std::conj(a[i]) * b[i]).real();
            }
#ifdef __MPI
            Parallel_Reduce::reduce_pool(dot);
#endif
            return dot;
        };
        mixer.push_data(history, input.data(), output.data(), screen, combine, true);
        mixer.cal_coef(history, inner);
        mixer.mix_data(history, input.data());
    }
    else
    {
        for (int i = 0; i < size; ++i)
        {
            input[i] += beta * weights[i] * (output[i] - input[i]);
        }
    }
}
} // namespace

void DFPT_PW::Impl::prepare_orbit_mode(int q_idx, int mode, bool electric_field)
{
    if (electric_field)
    {
        const std::vector<Complex> zero(pw_rho_->npw);
        data_.set_drhoc_g(q_idx, zero);
    }
    else
    {
        const int atom = mode / 3;
        const int direction = mode % 3;
        pert_.build_dv(q_idx, atom, direction, data_);
        rho_.compute_drhoc(*ucell_, atom, direction, q_idx, data_);
    }
}

DFPT_PW::ResponseResult DFPT_PW::Impl::solve_orbit_mode(
    int q_idx,
    int mode,
    bool electric_field,
    const std::vector<Complex> &potential)
{
    const ModuleBase::Vector3<double> q_cart = data_.get_qvec(q_idx) * ucell_->G;
    const int nk = gs_psi_.get_nk();
    const int nbands = gs_psi_.get_nbands();
    const int lin_max = data_.get_lin_max_iter();
    const double lin_thr = data_.get_lin_conv_thr();
    std::vector<std::vector<std::vector<Complex>>> position;
    if (electric_field)
    {
        position = data_.get_pos_resp(mode);
        if (static_cast<int>(position.size()) != nk)
        {
            return ResponseResult::failure("missing position-response legs");
        }
    }
    for (int ik = 0; ik < nk; ++ik)
    {
        const ResponseResult projector = require_projector(q_idx, ik);
        if (!projector.ok)
        {
            return projector;
        }
        if (ik >= static_cast<int>(occ_kq_.size()) || occ_kq_[ik].empty())
        {
            continue;
        }
        if (last_q_ != q_idx || last_ik_ != ik)
        {
            hamilt_->set_context(q_cart, ik);
            last_q_ = q_idx;
            last_ik_ = ik;
        }
        std::vector<std::vector<Complex>> induced;
        pert_.apply_vr(q_idx, ik, potential, gs_psi_, q_cart, induced);
        if (electric_field)
        {
            const ResponseResult field = efield_per_band_solve(ik, mode, nbands, lin_max, lin_thr, position, induced);
            if (!field.ok)
            {
                return field;
            }
        }
        else
        {
            pert_.apply_dv(q_idx, ik, gs_psi_, data_);
            for (int ib = 0; ib < nbands; ++ib)
            {
                const ResponseResult band = sternheimer_per_band(ik, ib, induced, nbands, lin_max, lin_thr);
                if (!band.ok)
                {
                    return band;
                }
            }
        }
    }
    rho_.compute_drho(gs_psi_, wg_, q_idx, data_);
    if (electric_field)
    {
        stash_dpsi_efield(q_idx, mode, nk, nbands);
    }
    else
    {
        const int atom = mode / 3;
        const int direction = mode % 3;
        stash_converged_disp_response(q_idx, atom, direction, potential, nk, nbands);
    }
    return ResponseResult::success();
}

DFPT_PW::ResponseResult DFPT_PW::Impl::solve_response_orbit(int q_idx, bool electric_field, const QResponsePlan *plan)
{
    ModuleBase::TITLE("DFPT_PW", "solve_response_orbit");
    ModuleBase::timer::Scope timer("DFPT_PW", "solve_response_orbit");
    if (plan == nullptr && !init_orbit_projection())
    {
        return ResponseResult::failure("cannot project the symmetry-reduced response");
    }
    bool nlcc_any = false;
    for (int it = 0; it < ucell_->ntype; ++it)
    {
        nlcc_any = nlcc_any || ucell_->atoms[it].ncpp.nlcc;
    }
    std::vector<ModeOpImage> ops = orbit_ops_;
    if (electric_field)
    {
        for (ModeOpImage &op : ops)
        {
            op.image_atom.assign(1, 0);
        }
    }
    const int nmodes = electric_field ? 3 : 3 * ucell_->nat;
    const int npw = pw_rho_->npw;
    const int nrxx = pw_rho_->nrxx;
    const bool potential_mixing = mix_type_ == "v_sc_plain" || mix_type_ == "v_sc_broyden";
    const bool broyden = mix_type_ == "v_sc_broyden" || mix_type_ == "rho_broyden";
    const int stride = potential_mixing ? nrxx : npw;
    const int size = nmodes * stride;
    const ModuleBase::Vector3<double> q_cart = data_.get_qvec(q_idx) * ucell_->G;
    std::vector<Complex> input(size);
    std::vector<Complex> output(size);
    std::vector<double> weights(size, 1.0);
    if (mix_type_ == "rho_kerker")
    {
        for (int mode = 0; mode < nmodes; ++mode)
        {
            for (int ig = 0; ig < npw; ++ig)
            {
                const ModuleBase::Vector3<double> wave = pw_rho_->gcar[ig] + q_cart;
                const double g2 = plan == nullptr ? pw_rho_->gcar[ig].norm2() : wave.norm2();
                weights[mode * stride + ig] = g2 == 0.0 ? 0.0 : g2 / (g2 + kerker_a2_);
            }
        }
    }
    Base_Mixing::Broyden_Mixing mixer(broyden_ndim_);
    Base_Mixing::Mixing_Data history;
    if (broyden)
    {
        const int element_size = sizeof(Complex);
        mixer.init_mixing_data(history, size, element_size);
    }
    double residual = std::numeric_limits<double>::max();
    for (int iter = 0; iter < max_iter_; ++iter)
    {
        std::vector<std::vector<Complex>> densities(nmodes);
        for (int mode = 0; mode < nmodes; ++mode)
        {
            prepare_orbit_mode(q_idx, mode, electric_field);
            const int offset = mode * stride;
            const std::vector<Complex>::const_iterator seed_begin = input.cbegin() + offset;
            const std::vector<Complex>::const_iterator seed_end = seed_begin + stride;
            const std::vector<Complex> seed(seed_begin, seed_end);
            std::vector<Complex> potential;
            if (potential_mixing)
            {
                potential = seed;
            }
            else
            {
                assemble_v_sc(q_idx, q_cart, seed, potential);
            }
            const ResponseResult result = solve_orbit_mode(q_idx, mode, electric_field, potential);
            if (!result.ok)
            {
                data_.discard_responses();
                return result;
            }
            densities[mode] = data_.get_drho_g(q_idx, 0);
        }
        std::vector<std::vector<Complex>> projected;
        if (plan != nullptr)
        {
            project_q_response(densities, *plan, projected);
        }
        else
        {
            project_drho_modes(
                densities, ops, projected, orbit_ixyz2ipw_.data(), pw_rho_->nx, pw_rho_->ny, pw_rho_->nz,
                pw_rho_->fftnx, pw_rho_->fftny, pw_rho_->fftnz);
        }
        for (int mode = 0; mode < nmodes; ++mode)
        {
            std::vector<Complex> next = projected[mode];
            if (!electric_field && nlcc_any)
            {
                const int atom = mode / 3;
                const int direction = mode % 3;
                data_.set_drho_disp(atom, direction, next);
            }
            if (potential_mixing)
            {
                prepare_orbit_mode(q_idx, mode, electric_field);
                assemble_v_sc(q_idx, q_cart, projected[mode], next);
            }
            const int offset = mode * stride;
            const std::vector<Complex>::iterator destination = output.begin() + offset;
            std::copy(next.begin(), next.end(), destination);
        }
        residual = orbit_defect(input, output);
        std::ostringstream trace;
        trace << "DFPT " << (electric_field ? "efield" : "displacement") << " orbit iter=" << iter + 1
              << " residual=" << std::scientific << std::setprecision(6) << residual << std::endl;
        std::cout << trace.str();
        if (residual < conv_thr_)
        {
            return {true, residual, {}};
        }
        mix_orbit(mixer, history, output, weights, mix_beta_, broyden, input);
    }
    data_.discard_responses();
    const char *stage = electric_field ? "efield" : "displacement";
    std::ostringstream message;
    message << "DFPT response failure: stage=" << stage << " q_index=" << q_idx
            << " joint response did not converge within dfpt_max_iter=" << max_iter_ << " residual=" << residual
            << " threshold=" << conv_thr_;
    const std::string reason = message.str();
    return ResponseResult::failure(reason);
}
} // namespace ModuleDFPT
