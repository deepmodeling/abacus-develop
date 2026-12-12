/** @file nacv_response.cpp
 * @brief Build and reuse the real-Gamma NAC orbital response for one geometry.
 */
#include "nacv_response.h"
#include "ao_to_mo_transformer/ao_to_mo.h"
#include "dm_trans/dm_trans.h"
#include "source_hamilt/module_gint/gint_interface.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "source_lcao/module_lr/utils/lr_util_hcontainer.h"
#include "gradient_inputs.h"
#include "hamilt_zeq_l.h"
#include "hamilt_zeq_r.h"
#include "nacv_solver.h"
#include "nacv_tools.h"
#include "zeq_solver.h"
#include <algorithm>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace LR
{
struct NacvResponse::Impl
{
    const GradientInputs<double> &inputs;
    const int channel;
    const bool open_shell;
    const std::string solver;
    const NacvResponseControls controls;
    const std::string input_directory;
    std::unique_ptr<Z_vector_L<double>> closed_left;
    std::unique_ptr<Z_vector_UL<double>> open_left;
    std::unique_ptr<Z_vector_R<double>> closed_right;
    std::unique_ptr<Z_vector_UR<double>> open_right;
    std::vector<double> diagonal_gaps;
    std::vector<psi::Psi<double>> fused_psi_spin;
    std::unique_ptr<module_dm::DensityMatrix<double, double>> fused_dm_trans;
    std::unique_ptr<hamilt::HContainer<double>> fused_hr;
    std::vector<ct::Tensor> fused_v_ao;
    std::vector<double> fused_rho;
    std::vector<ModuleBase::matrix> fused_v_grid;
#ifdef __EXX
    std::vector<std::unique_ptr<OperatorLREXX<double>>> fused_exx_ops;
#endif
    Parallel_Blkcyclic matrix_layout;
    std::unique_ptr<NacvFactorization> factorization;

    Impl(
        const GradientInputs<double> &data,
        int selected_channel,
        bool unrestricted,
        const std::string &selected_solver,
        const NacvResponseControls &settings)
        : inputs(data), channel(selected_channel), open_shell(unrestricted), solver(selected_solver), controls(settings)
    {
    }

    void prepare_diagonal()
    {
        if (!diagonal_gaps.empty() || inputs.nloc == 0)
        {
            return;
        }
        diagonal_gaps.assign(static_cast<std::size_t>(inputs.nloc), 1.0);
        const GradientInputs<double> &g = inputs;
        const int nbands = g.nocc[0] + g.nvirt[0];
        const int spin_count = open_shell ? 2 : 1;
        int offset = 0;
        for (int spin = 0; spin < spin_count; ++spin)
        {
            const Parallel_Blkcyclic &px = g.px[spin];
            const double *eig_spin = g.eig_ks.c + spin * g.nk * nbands;
            const int px_size = static_cast<int>(px.size());
            for (int ik = 0; ik < g.nk; ++ik)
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
                            eig_spin[start + g.nocc[spin] + virt] - eig_spin[start + occ];
                    }
                }
            }
            offset += g.nk * px_size;
        }
    }

    void prepare_fused_open_left()
    {
        const NacvTimerScope timer("NacvResponse", "prepare_fused_open_left");
        if (fused_dm_trans)
        {
            return;
        }
        const GradientInputs<double> &g = inputs;
        for (int spin = 0; spin < 2; ++spin)
        {
            fused_psi_spin.push_back(LR_Util::get_psi_spin(g.psi_ks, spin, g.nk));
        }
        fused_dm_trans = LR_Util::make_unique<module_dm::DensityMatrix<double, double>>(
            &g.pmat, 1, g.kv.kvec_d, g.nk);
        LR_Util::initialize_DMR(*fused_dm_trans, g.pmat, g.ucell, g.gd, g.orb_cutoff);
        fused_hr = LR_Util::make_unique<hamilt::HContainer<double>>(g.ucell, &g.pmat);
        LR_Util::initialize_HR<double, double>(*fused_hr, g.ucell, g.gd, g.orb_cutoff);
        fused_v_ao.reserve(static_cast<std::size_t>(g.nk));
        for (int ik = 0; ik < g.nk; ++ik)
        {
            fused_v_ao.push_back(LR_Util::newTensor<double>({g.pmat.para_2d().ncloc(), g.pmat.para_2d().nrloc()}));
        }
        const int nrxx = g.pot_hxc_gs->nrxx;
        fused_rho.assign(static_cast<std::size_t>(std::max(1, nrxx)), 0.0);
        fused_v_grid.reserve(2);
        for (int spin = 0; spin < 2; ++spin)
        {
            fused_v_grid.emplace_back(1, nrxx);
        }
#ifdef __EXX
        if (gs_is_hybrid(g.dft_functional))
        {
            const std::vector<int> no_aims;
            const double exx_factor = 2.0 * g.hybrid_alpha;
            const bool cal_force = true;
            for (int spin = 0; spin < 2; ++spin)
            {
                fused_exx_ops.push_back(LR_Util::make_unique<OperatorLREXX<double>>(
                    g.nspin,
                    g.nbasis,
                    g.nocc[spin],
                    g.nvirt[spin],
                    g.ucell,
                    fused_psi_spin[spin],
                    *fused_dm_trans,
                    g.exx_lri,
                    g.kv,
                    g.px[spin],
                    g.pc,
                    g.pmat,
                    cal_force,
                    exx_factor,
                    OperatorLREXX<double>::MO_TO_AO_TYPE::CC_vo,
                    no_aims,
                    hamilt::calculation_type::lr_dmtrans_exx));
            }
        }
#endif
    }

    void apply_fused_open_left(const double *in, double *out)
    {
        const NacvTimerScope timer("NacvResponse", "apply_fused_open_left");
        const GradientInputs<double> &g = inputs;
        for (int index = 0; index < g.nloc; ++index)
        {
            out[index] = diagonal_gaps[index] * in[index];
        }
        const int ld_up = g.nk * static_cast<int>(g.px[0].size());
        const int ld_dn = g.nk * static_cast<int>(g.px[1].size());
        const int ld_spin[2] = {ld_up, ld_dn};
        const int off_spin[2] = {0, ld_up};
        for (int sl = 0; sl < 2; ++sl)
        {
            fused_v_grid[sl].zero_out();
        }
        double empty = 0.0;
        for (int sr = 0; sr < 2; ++sr)
        {
            const double *in_sr = ld_spin[sr] > 0 ? (in + off_spin[sr]) : &empty;
#ifdef __MPI
            std::vector<ct::Tensor> dm_2d = cal_dm_trans_pblas(
                in_sr,
                g.px[sr],
                fused_psi_spin[sr],
                g.pc,
                g.nbasis,
                g.nocc[sr],
                g.nvirt[sr],
                g.pmat.para_2d());
            for (ct::Tensor &block : dm_2d)
            {
                LR_Util::matsym(block.data<double>(), g.nbasis, g.pmat.para_2d());
            }
#else
            std::vector<ct::Tensor> dm_2d =
                cal_dm_trans_blas(in_sr, fused_psi_spin[sr], g.nocc[sr], g.nvirt[sr]);
            for (ct::Tensor &block : dm_2d)
            {
                LR_Util::matsym(block.data<double>(), g.nbasis);
            }
#endif
            for (int ik = 0; ik < g.nk; ++ik)
            {
                fused_dm_trans->set_dmk_ptr(ik, dm_2d[ik].data<double>());
            }
            fused_dm_trans->cal_dmr(-1);
#ifdef __EXX
            if (!fused_exx_ops.empty())
            {
                double *out_sr = ld_spin[sr] > 0 ? (out + off_spin[sr]) : &empty;
                fused_exx_ops[sr]->act(1, ld_spin[sr], 1, in_sr, out_sr);
            }
#endif
            std::fill(fused_rho.begin(), fused_rho.end(), 0.0);
            double *rho_ptr = fused_rho.data();
            const std::vector<hamilt::HContainer<double> *> &dmr_vec = fused_dm_trans->get_dmr_vec();
            ModuleGint::cal_gint_rho(dmr_vec, 1, &rho_ptr, false);
            for (int sl = 0; sl < 2; ++sl)
            {
                const std::vector<int> spin_pair{sl, sr};
                g.pot_hxc_gs->cal_v_eff(&rho_ptr, g.ucell, fused_v_grid[sl], spin_pair);
            }
        }
        const bool col_major = ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(g.ks_solver);
        const int nrow = col_major ? g.pmat.para_2d().nrloc() : g.pmat.para_2d().ncloc();
        const bool add_on = true;
        const double hxc_factor = 2.0;
        for (int sl = 0; sl < 2; ++sl)
        {
            fused_hr->set_zero();
            ModuleGint::cal_gint_vl(fused_v_grid[sl].c, fused_hr.get());
            for (int ik = 0; ik < g.nk; ++ik)
            {
                fused_v_ao[ik].zero();
                folding_HR(*fused_hr, fused_v_ao[ik].data<double>(), g.kv.kvec_d[ik], nrow, 1);
            }
            double *out_sl = ld_spin[sl] > 0 ? (out + off_spin[sl]) : &empty;
#ifdef __MPI
            ao_to_mo_pblas(
                fused_v_ao,
                g.pmat.para_2d(),
                fused_psi_spin[sl],
                g.pc,
                g.nbasis,
                g.nocc[sl],
                g.nvirt[sl],
                g.px[sl],
                out_sl,
                add_on,
                LR_Util::MO_TYPE::VO,
                hxc_factor);
#else
            ao_to_mo_blas(
                fused_v_ao,
                fused_psi_spin[sl],
                g.nocc[sl],
                g.nvirt[sl],
                out_sl,
                add_on,
                LR_Util::MO_TYPE::VO,
                hxc_factor);
#endif
        }
    }

    void prepare_left()
    {
        const NacvTimerScope timer("NacvResponse", "prepare_left");
        const GradientInputs<double> &g = inputs;
        if (open_shell)
        {
            if (open_left)
            {
                return;
            }
            const int dimension = g.nk * (g.nocc[0] * g.nvirt[0] + g.nocc[1] * g.nvirt[1]);
            open_left.reset(new Z_vector_UL<double>(
                g.xc_kernel,
                g.nspin,
                g.nbasis,
                g.nocc,
                g.nvirt,
                g.ucell,
                g.orb_cutoff,
                g.gd,
                g.psi_ks,
                g.eig_ks,
#ifdef __EXX
                g.exx_lri,
                g.hybrid_alpha,
#endif
                g.pot_hxc_gs,
                g.kv,
                g.px,
                g.pc,
                g.pmat,
                g.dft_functional,
                g.nk,
                g.nloc,
                dimension));
        }
        else
        {
            if (closed_left)
            {
                return;
            }
            const std::string &spin = g.spin_types[channel];
            closed_left.reset(new Z_vector_L<double>(
                g.xc_kernel,
                g.nspin,
                g.nbasis,
                g.nocc,
                g.nvirt,
                g.ucell,
                g.orb_cutoff,
                g.gd,
                g.psi_ks,
                g.eig_ks,
#ifdef __EXX
                g.exx_lri,
                g.hybrid_alpha,
#endif
                g.pot_hxc_gs,
                g.kv,
                g.px,
                g.pc,
                g.pmat,
                spin,
                input_directory,
                g.out_dir,
                g.dft_functional));
        }
    }

    void prepare_right()
    {
        const NacvTimerScope timer("NacvResponse", "prepare_right");
        const GradientInputs<double> &g = inputs;
        const std::string &spin = g.spin_types[channel];
        const std::weak_ptr<PotHxcLR> potential = g.pot[channel];
        if (open_shell)
        {
            if (open_right)
            {
                return;
            }
            const int dimension = g.nk * (g.nocc[0] * g.nvirt[0] + g.nocc[1] * g.nvirt[1]);
            open_right.reset(new Z_vector_UR<double>(
                g.xc_kernel,
                g.nspin,
                g.nbasis,
                g.nocc,
                g.nvirt,
                g.ucell,
                g.orb_cutoff,
                g.gd,
                g.psi_ks,
                g.eig_ks,
#ifdef __EXX
                g.exx_lri,
                g.hybrid_alpha,
#endif
                potential,
                g.pot_hxc_gs,
                g.kv,
                g.px,
                g.pc,
                g.pmat,
                g.ks_solver,
                g.dft_functional,
                g.nk,
                g.nloc,
                dimension));
        }
        else
        {
            if (closed_right)
            {
                return;
            }
            closed_right.reset(new Z_vector_R<double>(
                g.xc_kernel,
                g.nspin,
                g.nbasis,
                g.nocc,
                g.nvirt,
                g.ucell,
                g.orb_cutoff,
                g.gd,
                g.psi_ks,
                g.eig_ks,
#ifdef __EXX
                g.exx_lri,
                g.hybrid_alpha,
#endif
                potential,
                g.pot_hxc_gs,
                g.kv,
                g.px,
                g.pc,
                g.pmat,
                input_directory,
                g.out_dir,
                g.dft_functional,
                spin));
        }
    }

    template <typename Operator> void prepare_matrix(Operator &left, int spin_count)
    {
        const NacvTimerScope timer("NacvResponse", "prepare_matrix");
        const int dimension = zvec_global_dim(left, spin_count);
        if (solver == "lapack")
        {
            std::vector<double> matrix = left.matrix();
            factorization.reset(new NacvFactorization(std::move(matrix), dimension));
        }
#ifdef __MPI
        else
        {
            const Parallel_Blkcyclic &px = inputs.px[0];
            const int process_rows = px.nrproc();
            const int process_columns = px.ncproc();
            const int process_dimension = std::max(process_rows, process_columns);
            const int local_dimension = dimension / process_dimension;
            const int bounded_dimension = std::min(32, local_dimension);
            const int block = std::max(1, bounded_dimension);
            LR_Util::setup_2d_division(
                matrix_layout,
                block,
                dimension,
                dimension,
                px.ictxt());
            std::vector<double> matrix = zvec_hessian_2d<double>(
                left,
                spin_count,
                inputs.nloc,
                matrix_layout);
            const bool cholesky = solver == "scalapack_chol";
            factorization.reset(new NacvFactorization(std::move(matrix), matrix_layout, cholesky));
        }
#else
        else
        {
            throw std::logic_error("ScaLAPACK NAC response requires an MPI build");
        }
#endif
    }

    template <typename Operator>
    void solve_with(
        Operator &left,
        double *rhs,
        double *solution,
        int count,
        int spin_count)
    {
        const int ld = inputs.nloc;
        if (solver == "cg")
        {
            prepare_diagonal();
            std::function<void(const double *, double *)> apply = [&left, ld](const double *in, double *out)
            {
                left.hPsi(
                    in,
                    out,
                    ld,
                    1);
            };
            solve_nac_cg(
                solution,
                rhs,
                diagonal_gaps.data(),
                ld,
                count,
                std::move(apply),
                inputs.test_force,
                controls.tolerance,
                controls.max_iterations);
            return;
        }
        if (!factorization)
        {
            prepare_matrix(left, spin_count);
        }
        const int dimension = zvec_global_dim(left, spin_count);
        const std::size_t full_size = static_cast<std::size_t>(dimension) * count;
        std::vector<double> full(full_size, 0.0);
        for (int state = 0; state < count; ++state)
        {
            double *target = full.data() + static_cast<std::size_t>(state) * dimension;
            const double *source = rhs + state * ld;
#ifdef __MPI
            zvec_local_to_full(
                left,
                spin_count,
                source,
                target);
#else
            std::copy_n(source, dimension, target);
#endif
        }
        if (solver == "lapack")
        {
            factorization->solve(full, count);
        }
#ifdef __MPI
        else
        {
            Parallel_Blkcyclic rhs_layout;
            LR_Util::setup_2d_division(
                rhs_layout,
                matrix_layout.nb(),
                dimension,
                count,
                matrix_layout.ictxt());
            const std::size_t storage = std::max<std::size_t>(1, rhs_layout.size());
            std::vector<double> local(storage, 0.0);
            for (int col = 0; col < rhs_layout.ncloc(); ++col)
            {
                for (int row = 0; row < rhs_layout.nrloc(); ++row)
                {
                    local[col * rhs_layout.nrloc() + row] =
                        full[rhs_layout.icglb(col) * dimension + rhs_layout.irglb(row)];
                }
            }
            factorization->solve(local, rhs_layout);
            std::fill(full.begin(), full.end(), 0.0);
            LR_Util::gather_2d_to_full(
                rhs_layout,
                local.data(),
                full.data(),
                false,
                dimension,
                count);
        }
#endif
        for (int state = 0; state < count; ++state)
        {
            const double *source = full.data() + static_cast<std::size_t>(state) * dimension;
            double *target = solution + state * ld;
#ifdef __MPI
            zvec_full_to_local(
                left,
                spin_count,
                source,
                target);
#else
            std::copy_n(source, dimension, target);
#endif
        }
        if (inputs.test_force)
        {
            LR_Util::print_value(solution, count, ld);
        }
    }
};

NacvResponse::NacvResponse(
    const GradientInputs<double> &inputs,
    int channel,
    bool open_shell,
    const std::string &solver,
    const NacvResponseControls &controls)
{
    impl_.reset(new Impl(
        inputs,
        channel,
        open_shell,
        solver,
        controls));
}
NacvResponse::~NacvResponse() = default;

void NacvResponse::solve(double *rhs, double *solution, int count)
{
    const NacvTimerScope timer("NacvResponse", "solve");
    if (impl_->open_shell && impl_->solver == "cg")
    {
        impl_->prepare_diagonal();
        impl_->prepare_fused_open_left();
        const int ld = impl_->inputs.nloc;
        const double *diag_ptr = impl_->diagonal_gaps.empty() ? nullptr : impl_->diagonal_gaps.data();
        const std::function<void(const double *, double *)> apply = [this](const double *in, double *out)
        {
            impl_->apply_fused_open_left(in, out);
        };
        solve_nac_cg(
            solution,
            rhs,
            diag_ptr,
            ld,
            count,
            apply,
            impl_->inputs.test_force,
            impl_->controls.tolerance,
            impl_->controls.max_iterations);
        return;
    }
    if (!impl_->closed_left && !impl_->open_left)
    {
        impl_->prepare_left();
    }
    if (impl_->open_shell)
    {
        impl_->solve_with(
            *impl_->open_left,
            rhs,
            solution,
            count,
            2);
    }
    else
    {
        impl_->solve_with(
            *impl_->closed_left,
            rhs,
            solution,
            count,
            1);
    }
}
void NacvResponse::solve_polarized(const double *amplitudes, double *solution)
{
    const NacvTimerScope timer("NacvResponse", "solve_polarized");
    if (!impl_->closed_right && !impl_->open_right)
    {
        impl_->prepare_right();
    }
    const int count = 2;
    const int ld = impl_->inputs.nloc;
    ct::Tensor rhs = LR_Util::newTensor<double>({count, ld});
    rhs.zero();
    if (impl_->open_shell)
    {
        impl_->open_right->hPsi(
            amplitudes,
            rhs.data<double>(),
            ld,
            count);
    }
    else
    {
        impl_->closed_right->hPsi(
            amplitudes,
            rhs.data<double>(),
            ld,
            count);
    }
    if (impl_->inputs.test_force)
    {
        solve(rhs.data<double>(), solution, count);
        return;
    }
    // Only the force half-difference survives polarization. The Z contribution is linear.
    double *difference = rhs.data<double>();
    for (int i = 0; i < ld; ++i)
    {
        difference[i] = 0.5 * (difference[i] - difference[ld + i]);
    }
    solve(difference, solution, 1);
    for (int i = 0; i < ld; ++i)
    {
        solution[ld + i] = -solution[i];
    }
}
} // namespace LR
