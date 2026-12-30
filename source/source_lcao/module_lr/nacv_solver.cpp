/** @file nacv_solver.cpp
 * @brief Solve NAC orbital responses with the shared CG optimizer.
 */
#include "nacv_solver.h"
#include "nacv_response.h"
#include "nacv_tools.h"
#include "source_base/opt_cg.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "utils/lr_util.h"
#include "utils/lr_util_print.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace LR
{
namespace
{
double residual_norm(const std::vector<double> &residual)
{
    double norm_sq = 0.0;
    for (const double value : residual)
    {
        norm_sq += value * value;
    }
    Parallel_Reduce::reduce_all(norm_sq);
    return std::sqrt(norm_sq);
}

/// Reapply the unscaled orbital Hessian before accepting or restarting a solution.
double true_residual(
    const double *z_vec,
    const double *z_rhs,
    int nloc,
    const std::function<void(const double *, double *)> &apply_hess,
    std::vector<double> &residual)
{
    apply_hess(z_vec, residual.data());
    for (int i = 0; i < nloc; ++i)
    {
        residual[i] = z_rhs[i] - residual[i];
    }
    return residual_norm(residual);
}

/// Solve S H S y = S b with standard CG, accumulating the physical Z-vector S y.
/// An empty scale selects ordinary CG on the combined right-hand sides.
void solve_z_system(
    double *z_vec,
    const double *z_rhs,
    int nloc,
    const std::function<void(const double *, double *)> &apply_hess,
    const std::vector<double> &scale,
    int state,
    double tolerance,
    int max_iterations)
{
    const bool scaled = !scale.empty();
    const int storage = std::max(1, nloc);
    std::vector<double> direction(storage);
    std::vector<double> hess_dir(storage);
    std::vector<double> residual(storage);
    for (int i = 0; i < nloc; ++i)
    {
        z_vec[i] = 0.0;
        residual[i] = z_rhs[i];
        hess_dir[i] = scaled ? scale[i] * z_rhs[i] : z_rhs[i];
    }

    ModuleBase::Opt_CG cg;
    cg.allocate(nloc);
    cg.init_b(hess_dir.data());
    int iterations = 0;
    double norm = 0.0;
    while (true)
    {
        cg.next_direct(hess_dir.data(), 0, direction.data());
        // Opt_CG measures ||S r||. The INPUT threshold applies to ||r|| in Ry.
        const double cg_norm = cg.get_residual();
        norm = scaled ? residual_norm(residual) : cg_norm;
        if (!std::isfinite(norm) || !std::isfinite(cg_norm))
        {
            throw std::runtime_error("Nonfinite Z-vector CG residual");
        }
        if (norm < tolerance || iterations == max_iterations || cg_norm == 0.0)
        {
            norm = true_residual(z_vec, z_rhs, nloc, apply_hess, residual);
            if (norm < tolerance)
            {
                break;
            }
            if (!std::isfinite(norm) || iterations == max_iterations)
            {
                std::ostringstream message;
                message << "Z-vector CG did not converge after " << iterations << " iterations (true residual=" << norm
                        << ", tolerance=" << tolerance << ").";
                throw std::runtime_error(message.str());
            }
            // Use the remaining update budget for a correction. Take one step
            // before checking again so rounding at the threshold cannot stall CG.
            for (int i = 0; i < nloc; ++i)
            {
                hess_dir[i] = scaled ? scale[i] * residual[i] : residual[i];
            }
            cg.refresh(0, hess_dir.data());
            cg.next_direct(hess_dir.data(), 0, direction.data());
        }

        // Opt_CG retains its own scaled direction. The physical direction S p
        // gives the same curvature (S p)^T H (S p) without scaling H twice.
        if (scaled)
        {
            for (int i = 0; i < nloc; ++i)
            {
                direction[i] *= scale[i];
            }
        }
        apply_hess(direction.data(), hess_dir.data());
        int curvature_flag = 0;
        const double step = cg.step_length(hess_dir.data(), direction.data(), curvature_flag);
        if (step == 0.0 || !std::isfinite(step))
        {
            norm = true_residual(z_vec, z_rhs, nloc, apply_hess, residual);
            if (norm < tolerance)
            {
                break;
            }
            throw std::runtime_error("Zero or nonfinite Z-vector CG step");
        }
        for (int i = 0; i < nloc; ++i)
        {
            z_vec[i] += step * direction[i];
            if (scaled)
            {
                residual[i] -= step * hess_dir[i];
                hess_dir[i] *= scale[i];
            }
        }
        ++iterations;
    }
    if (scaled)
    {
        std::cout << "Z-vector PCG state=" << state << " iters=" << iterations;
    }
    else
    {
        std::cout << "Z-vector CG";
    }
    std::cout << " true residual=" << norm << " tolerance=" << tolerance << std::endl;
}
} // namespace

void prepare_nac_diagonal(
    const std::vector<Parallel_Blkcyclic> &layouts,
    const double *energies,
    const std::vector<int> &nocc,
    int nbands,
    int nk,
    int spin_count,
    std::vector<double> &diagonal_gaps)
{
    int offset = 0;
    for (int spin = 0; spin < spin_count; ++spin)
    {
        const Parallel_Blkcyclic &px = layouts[spin];
        const double *eig_spin = energies + spin * nk * nbands;
        const int px_size = static_cast<int>(px.size());
        for (int ik = 0; ik < nk; ++ik)
        {
            const int start = ik * nbands;
            const int k_offset = offset + ik * px_size;
            for (int io = 0; io < px.ncloc(); ++io)
            {
                const int occ = px.icglb(io);
                for (int iv = 0; iv < px.nrloc(); ++iv)
                {
                    const int virt = px.irglb(iv);
                    diagonal_gaps[k_offset + io * px.nrloc() + iv] =
                        eig_spin[start + nocc[spin] + virt] - eig_spin[start + occ];
                }
            }
        }
        offset += nk * px_size;
    }
}

void solve_nac_cg(
    double *const z_vec,
    const double *z_rhs,
    const int &ld,
    const int &nstates,
    std::function<void(const double *const, double *const)> apply_hess,
    const bool test_force,
    const double tolerance,
    const int max_iterations)
{
    ModuleBase::TITLE("Z_vector", "solve_nac_cg");
    const NacvTimerScope timer("Z_vector", "solve_nac_cg");
    const int size = nstates * ld;
    const std::vector<double> no_scaling;
    solve_z_system(z_vec, z_rhs, size, apply_hess, no_scaling, 0, tolerance, max_iterations);
    if (test_force)
    {
        std::cout << "Final Z-vector:" << std::endl;
        LR_Util::print_value(z_vec, nstates, ld);
    }
}

void solve_nac_cg(
    double *const z_vec,
    const double *z_rhs,
    const double *orb_gaps,
    const int &ld,
    const int &nstates,
    std::function<void(const double *const, double *const)> apply_hess,
    const bool test_force,
    const double tolerance,
    const int max_iterations)
{
    ModuleBase::TITLE("Z_vector", "solve_nac_cg");
    const NacvTimerScope timer("Z_vector", "solve_nac_cg");
    if (nstates <= 0)
    {
        return;
    }

    const double state_tol = tolerance / std::sqrt(static_cast<double>(nstates));
    // Ranks without local transitions still participate in the same reductions.
    const int storage = std::max(1, ld);
    std::vector<double> scale(storage, 1.0);
    const double gap_floor = 1e-4;
    for (int i = 0; i < ld; ++i)
    {
        if (orb_gaps != nullptr && std::isfinite(orb_gaps[i]))
        {
            const double gap = std::max(std::abs(orb_gaps[i]), gap_floor);
            scale[i] = 1.0 / std::sqrt(gap);
        }
    }
    for (int state = 0; state < nstates; ++state)
    {
        const std::size_t offset = static_cast<std::size_t>(state) * ld;
        double empty = 0.0;
        double *const state_z = ld > 0 ? z_vec + offset : &empty;
        const double *const state_rhs = ld > 0 ? z_rhs + offset : &empty;
        solve_z_system(state_z, state_rhs, ld, apply_hess, scale, state, state_tol, max_iterations);
    }
    if (test_force)
    {
        std::cout << "Final Z-vector:" << std::endl;
        LR_Util::print_value(z_vec, nstates, ld);
    }
}

void solve_nac_cg(
    std::complex<double> *const z_vec,
    const std::complex<double> *z_rhs,
    const int &ld,
    const int &nstates,
    std::function<void(const std::complex<double> *const, std::complex<double> *const)> apply_hess,
    const bool test_force,
    const double tolerance,
    const int max_iterations)
{
    ModuleBase::WARNING_QUIT("LR::solve_nac_cg", "Complex Z-vector solver is not implemented yet");
}
} // namespace LR
