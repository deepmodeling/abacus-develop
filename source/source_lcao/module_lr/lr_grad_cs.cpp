#include "gradient_inputs.h"
#include "source_lcao/module_lr/window_response.h"
#include "gradient_output.h"
#include "gradient_checks.h"
#include "cal_edm.h"
#include "dm_trans/dm_diff.h"
#include "grad_degen.h"
#include "source_base/timer.h"
#include "source_io/module_output/output_log.h"
namespace LR
{
template <typename T>
std::vector<ModuleBase::matrix> evaluate_closed_shell_force(
    const GradientInputs<T>& inputs, LR_Force<T>& lr_force,
    const module_dm::DensityMatrix<T, double>& dm_gs,
    const ct::Tensor& Xz, const ct::Tensor& Z,
    const std::vector<double>& omega, const int label_begin, const int ispin,
    const WindowResponse<T>& window, const bool emit_state_forces, const bool include_transition_terms)
{
    ModuleBase::timer::start("LR", "evaluate_closed_shell_force");
    // for each block, calculate dm_trans, dm_relaxed_diff, edm and force
    const int nst = static_cast<int>(omega.size());
    assert(static_cast<int>(Xz.shape().dim_size(0)) == nst);
    // `ist_begin`/`ist_end` label the blocks in the output only; the gradient itself never looks
    // up a state, it only uses `omega[i]`. That is what lets a caller pass excitation vectors
    // that are not the stored eigenvectors (see `cal_grad_matrix_degenerate`).
    const int ist_begin = label_begin;
    const int ist_end = label_begin + nst;
    const std::vector<int>& nvirt_g = inputs.nvirt;
    const std::vector<Parallel_Blkcyclic>& paraX_g = inputs.px;
    const int nloc_g = inputs.nloc;


    ModuleBase::TITLE("ESolver_LR", "cal_force");
    // Spin channel 0, NOT `ispin`. `ispin` indexes `spin_types` = {singlet, triplet}.
    // Closed shell always use spin-up channel of psi_ks, i.e. psi_ks(0).
    const psi::Psi<T>& c = LR_Util::get_psi_spin(inputs.psi_ks, 0, inputs.nk);   // wavefunction coefficients of ground state

    // calculate the force (the partial gradient of Lagrangian)
    if (emit_state_forces)
    {
        inputs.ofs << "Start to calculate excited-state force of " << inputs.spin_types[ispin] << std::endl;
    }
    // ground state dm for currrent spin (only for test the correctness of the force)
    // module_dm::DensityMatrix<T, T> dm_gs(inputs.pmat, 1, inputs.kv.kvec_d, inputs.nk);

    std::vector<ModuleBase::matrix> forces(ist_end - ist_begin);
    for (int istate = ist_begin;istate < ist_end;++istate)
    {
        const int offset = (istate - ist_begin) * nloc_g;   // block of X (widened into the Z window)
        const int zoffset = offset;                         // block of Z
        const T* const x_istate = Xz.data<T>() + offset;
        const T* const z_istate = Z.template data<T>() + zoffset;

        std::unique_ptr<module_dm::DensityMatrix<T, T>> dm_trans_ptr;
        std::unique_ptr<module_dm::DensityMatrix<T, double>> dm_trans_real_ptr;
        std::vector<ct::Tensor> dm_diff_k;
        if (include_transition_terms)
        {
#ifdef __MPI
            const std::vector<ct::Tensor> dm_trans_k = cal_dm_trans_pblas(x_istate, paraX_g[ispin], c, inputs.pc, inputs.nbasis, inputs.nocc[ispin], nvirt_g[ispin], inputs.pmat.para_2d());
#else
            const std::vector<ct::Tensor> dm_trans_k = cal_dm_trans_blas(x_istate, c, inputs.nocc[ispin], nvirt_g[ispin]);
#endif
            dm_trans_ptr.reset(new module_dm::DensityMatrix<T, T>(LR_Util::build_dm_from_dmk<T, T>(
                dm_trans_k, inputs.pmat, inputs.nk, inputs.kv.kvec_d, inputs.ucell, inputs.gd, inputs.orb_cutoff, false)));
            LR_Util::transpose_DMR(*dm_trans_ptr, inputs.pmat);
            dm_trans_real_ptr.reset(new module_dm::DensityMatrix<T, double>(LR_Util::build_dm_from_dmk<T, double>(
                dm_trans_k, inputs.pmat, inputs.nk, inputs.kv.kvec_d, inputs.ucell, inputs.gd, inputs.orb_cutoff, true)));
            LR_Util::transpose_DMR(*dm_trans_real_ptr, inputs.pmat);
#ifdef __MPI
            dm_diff_k = cal_dm_diff_pblas(x_istate, paraX_g[ispin], c, inputs.pc, inputs.nbasis, inputs.nocc[ispin], nvirt_g[ispin], inputs.pmat.para_2d());
#else
            dm_diff_k = cal_dm_diff_blas(x_istate, c, inputs.nbasis, inputs.nocc[ispin], nvirt_g[ispin]);
#endif
        }
        else
        {
            dm_trans_ptr = LR_Util::make_unique<module_dm::DensityMatrix<T, T>>(&inputs.pmat, 1, inputs.kv.kvec_d, inputs.nk);
        }

#ifdef __MPI
        std::vector<ct::Tensor> dm_relaxed_k = cal_dm_trans_pblas(z_istate, paraX_g[ispin], c, inputs.pc, inputs.nbasis, inputs.nocc[ispin], nvirt_g[ispin], inputs.pmat.para_2d());
        for (ct::Tensor& d: dm_relaxed_k)
        {
            LR_Util::matsym(d.data<T>(), inputs.nbasis, inputs.pmat.para_2d());
        }
#else
        std::vector<ct::Tensor> dm_relaxed_k = cal_dm_trans_blas(z_istate, c, inputs.nocc[ispin], nvirt_g[ispin]);
        for (ct::Tensor& d: dm_relaxed_k)
        {
            LR_Util::matsym(d.data<T>(), inputs.nbasis);
        }
#endif
        std::vector<ct::Tensor> relaxed_diff_dm_k = include_transition_terms ? (dm_diff_k + dm_relaxed_k) : std::move(dm_relaxed_k);
        if (!window.density.empty())
        {
            relaxed_diff_dm_k = relaxed_diff_dm_k + window.density[istate - ist_begin];
        }
        const module_dm::DensityMatrix<T, T> relaxed_diff_dm =
            LR_Util::build_dm_from_dmk<T, T>(relaxed_diff_dm_k,
                inputs.pmat, inputs.nk, inputs.kv.kvec_d, inputs.ucell, inputs.gd, inputs.orb_cutoff);
        std::unique_ptr<module_dm::DensityMatrix<T, double>> relaxed_diff_real_storage;
        const module_dm::DensityMatrix<T, double>& relaxed_diff_dm_real =
            real_part_dm(relaxed_diff_dm, relaxed_diff_real_storage, inputs, 1);

        std::weak_ptr<PotHxcLR> pot_weak = inputs.pot[ispin];
        const double omega_istate = omega[istate - ist_begin];
        std::vector<ct::Tensor> edm_k = cal_edm_from_XZ_istate(
            inputs, x_istate, z_istate, omega_istate, inputs.eig_ks.c,
            *dm_trans_ptr, c, pot_weak, inputs.spin_types[ispin], relaxed_diff_dm_k, include_transition_terms);
        if (!window.direct_edm.empty())
        {
            edm_k = edm_k + window.direct_edm[istate - ist_begin];
        }
        // The H2 diagnostics index complete AO matrices and both MO columns by global index.
        const Parallel_Blkcyclic& ao = inputs.pmat.para_2d();
        const bool serial_layout = ao.nrproc() == 1 && ao.ncproc() == 1
                                   && inputs.pc.nrproc() == 1 && inputs.pc.ncproc() == 1;
        if (inputs.test_force && include_transition_terms && serial_layout && inputs.nocc[0] == 1 && nvirt_g[0] == 1)
        {
            test_dm_diff_H2<T>(dm_diff_k[0].data<T>(), c, inputs.nbasis);
            test_edm_H2<T>(edm_k[0].data<T>(), inputs.eig_ks.c, c, inputs.nbasis);
        }
        module_dm::DensityMatrix<T, double> edm_real = LR_Util::build_dm_from_dmk<T, double>(edm_k,
            inputs.pmat, inputs.nk, inputs.kv.kvec_d, inputs.ucell, inputs.gd, inputs.orb_cutoff, /*symmetrize=*/true);
        if (inputs.test_force)
        {
            std::string filename = "data-EDMR-sparse";
            if (inputs.excited_relax)
            {
                filename += "_state" + std::to_string(istate);
            }
            const double threshold = 1e-10;
            LR_Util::save_DMR(edm_real, filename, inputs.pmat, inputs.out_dir, threshold, inputs.ofs);
        }

        ModuleBase::matrix force_hxc_dmtrans(inputs.ucell.nat, 3);
        if (include_transition_terms)
        {
            force_hxc_dmtrans = lr_force.cal_force_hxc_dmtrans(*dm_trans_real_ptr, *inputs.pot[ispin]);
            if (inputs.test_force)
                ModuleIO::print_force(inputs.ofs, inputs.ucell, "HXC DMTRANS FORCE (eV/Angstrom)", force_hxc_dmtrans, false);

            if (LR_Util::has_local_xc(inputs.xc_kernel))
            {
                const std::shared_ptr<PotHxcLR>& pot_lr = inputs.pot[ispin];
                const bool triplet = inputs.spin_types[ispin] == "triplet";
                const int kernel_nspin = pot_lr->xc_kernel_components().nspin();
                PotGradXCLR pot_grad(pot_lr->xc_kernel_components(), pot_lr->get_rho_basis(),
                    inputs.ucell, pot_lr->nrxx, kernel_nspin, triplet);
                ModuleBase::matrix force_gxc_dmtrans = lr_force.cal_force_gxc_dmtrans(*dm_trans_real_ptr, dm_gs, pot_grad);
                if (inputs.test_force)
                    ModuleIO::print_force(inputs.ofs, inputs.ucell, "GXC DMTRANS FORCE (eV/Angstrom)", force_gxc_dmtrans, false);
                force_hxc_dmtrans += force_gxc_dmtrans;
            }
        }
        ModuleBase::matrix force_hamiltgs_relaxed_diff = lr_force.cal_force_hamilt_gs_dm_relaxed_diff(relaxed_diff_dm_real, dm_gs, false, inputs.pot_hxc_gs.get());
        if (inputs.test_force)
            ModuleIO::print_force(inputs.ofs, inputs.ucell, "H_GS-(T+Z) FORCE (without EXX) (eV/Angstrom)", force_hamiltgs_relaxed_diff, false);

        ModuleBase::matrix force_overlap_edm = lr_force.cal_force_overlap_edm(edm_real);    // "-" sign has been included in the force factor
        if (inputs.test_force)
            ModuleIO::print_force(inputs.ofs, inputs.ucell, "OVERLAP-EDM FORCE (eV/Angstrom)", force_overlap_edm, false);

        std::unique_ptr<module_dm::DensityMatrix<T, T>> diff_dm_ptr;
        if (inputs.test_force && include_transition_terms)
        {
            diff_dm_ptr.reset(new module_dm::DensityMatrix<T, T>(LR_Util::build_dm_from_dmk<T, T>(
                dm_diff_k, inputs.pmat, inputs.nk, inputs.kv.kvec_d, inputs.ucell, inputs.gd, inputs.orb_cutoff, false)));
            std::unique_ptr<module_dm::DensityMatrix<T, double>> diff_dm_real_storage;
            const module_dm::DensityMatrix<T, double>& diff_dm_real =
                real_part_dm(*diff_dm_ptr, diff_dm_real_storage, inputs, 1);

            inputs.ofs << "========== [TEST H_GS-(T) force (Z=0), non-EXX part] ===========" << std::endl;
            ModuleBase::matrix force_hamiltgs_diff = lr_force.cal_force_hamilt_gs_dm_relaxed_diff(diff_dm_real, dm_gs, false, inputs.pot_hxc_gs.get());
            ModuleIO::print_force(inputs.ofs, inputs.ucell, "H_GS-T FORCE (without EXX) (eV/Angstrom)", force_hamiltgs_diff, false);
            inputs.ofs << "========== [\\TEST H_GS-(T) force (Z=0), non-EXX part] ===========" << std::endl;
        }

#ifdef __EXX
        using ExchangeDensity = std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<T>>>;
        const double& alpha = inputs.hybrid_alpha;

        if (include_transition_terms && LR::exx_kernel_list().count(inputs.xc_kernel))
        {
            const ExchangeDensity& Ds_trans = LR_Util::get_exx_Ds_spin1(*dm_trans_ptr, inputs.ucell, inputs.kv, inputs.pmat);
            ModuleBase::matrix force_exx_dmtrans = lr_force.cal_force_exx_dm_trans(Ds_trans, alpha * 4.0);  // cancel the two 0.5s in Ds
            if (inputs.test_force)
                ModuleIO::print_force(inputs.ofs, inputs.ucell, "EXX DMTRANS FORCE (eV/Angstrom)", force_exx_dmtrans, false);
            force_hxc_dmtrans += force_exx_dmtrans;
        }

        if (LR::gs_is_hybrid(inputs.dft_functional))
        {
            const ExchangeDensity& Ds_gs = LR_Util::get_exx_Ds_spin1(dm_gs, inputs.ucell, inputs.kv, inputs.pmat);    // returns 0.5*D[0]
            const ExchangeDensity& Ds_relaxed_diff = LR_Util::get_exx_Ds_spin1(relaxed_diff_dm, inputs.ucell, inputs.kv, inputs.pmat);   // returns 0.5*D[0]
            ModuleBase::matrix force_exx_gs_relaxed_diff = lr_force.cal_force_exx_gs_dm_relaxed_diff(Ds_gs, Ds_relaxed_diff, alpha * 4.0) * gs_dm_channel_factor(inputs.nspin);  // cancel the two 0.5s in Ds
            if (inputs.test_force)
                ModuleIO::print_force(inputs.ofs, inputs.ucell, "EXX GS-(T+Z) FORCE (eV/Angstrom)", force_exx_gs_relaxed_diff, false);
            force_hamiltgs_relaxed_diff += force_exx_gs_relaxed_diff;

            if (inputs.test_force && diff_dm_ptr)
            {
                const ExchangeDensity& Ds_diff = LR_Util::get_exx_Ds_spin1(*diff_dm_ptr, inputs.ucell, inputs.kv, inputs.pmat);   // returns 0.5*D[0]
                inputs.ofs << "========== [TEST H_GS-(T) force (Z=0), EXX part] ===========" << std::endl;
                ModuleBase::matrix force_exx_gs_diff = lr_force.cal_force_exx_gs_dm_relaxed_diff(Ds_gs, Ds_diff, alpha * 4.0) * gs_dm_channel_factor(inputs.nspin);  // cancel the two 0.5s in Ds
                ModuleIO::print_force(inputs.ofs, inputs.ucell, "H_GS-T EXX FORCE (Z=0) (eV/Angstrom)", force_exx_gs_diff, false);
                inputs.ofs << "========== [\\TEST H_GS-(T) force (Z=0), EXX part] ===========" << std::endl;
            }
        }
#endif
        forces[istate - ist_begin] = force_hxc_dmtrans + force_hamiltgs_relaxed_diff + force_overlap_edm;
    }
    // total force
    if (emit_state_forces)
    {
        print_lr_force(forces, std::cout, ist_begin);
        print_lr_force(forces, inputs.ofs, ist_begin);
    }
    ModuleBase::timer::end("LR", "evaluate_closed_shell_force");
    return forces;
}

template std::vector<ModuleBase::matrix> evaluate_closed_shell_force<double>(
    const GradientInputs<double> &,
    LR_Force<double> &,
    const module_dm::DensityMatrix<double, double> &,
    const ct::Tensor &,
    const ct::Tensor &,
    const std::vector<double> &,
    int,
    int,
    const WindowResponse<double> &,
    bool,
    bool);
template std::vector<ModuleBase::matrix> evaluate_closed_shell_force<std::complex<double>>(
    const GradientInputs<std::complex<double>> &,
    LR_Force<std::complex<double>> &,
    const module_dm::DensityMatrix<std::complex<double>, double> &,
    const ct::Tensor &,
    const ct::Tensor &,
    const std::vector<double> &,
    int,
    int,
    const WindowResponse<std::complex<double>> &,
    bool,
    bool);
}
