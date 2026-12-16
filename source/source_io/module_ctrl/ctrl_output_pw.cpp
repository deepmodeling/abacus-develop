#include "ctrl_output_pw.h"

#include "../module_bessel/numerical_basis.h"
#include "../module_bessel/numerical_descriptor.h"
#include "../module_dos/cal_ldos.h"
#include "../module_dos/write_dos_pw.h" // use write_dos_pw
#include "../module_unk/berryphase.h"
#include "../module_wannier/to_w90_pw.h" // wannier90 interface
#include "../module_wf/write_wfc_pw.h"   // use write_wfc_pw
#include "source_base/formatter.h"
#include "source_base/fs_compat.h" // use ModuleBase::ensure_directory
#include "source_io/module_chgpot/get_pchg_pw.h"
#include "source_io/module_wf/get_wf_pw.h"
#include "source_lcao/module_deltaspin/deltaspin_pw_mi.h"
#include "source_lcao/module_deltaspin/lambda_loop_helper.h"
#include "source_lcao/module_deltaspin/spin_constrain.h"
#include "source_pw/module_proj/onsite_proj.h" // use projector
#include "source_pw/module_pwdft/elecond.h"

#ifdef __MLALGO
#include "../module_ml/write_mlkedf_desc.h"
#endif

void ModuleIO::ctrl_iter_pw(const int istep,
                            const int iter,
                            const double& conv_esolver,
                            Setup_Psi_pw& stp,
                            const K_Vectors& kv,
                            const ModulePW::PW_Basis_K* pw_wfc,
                            const Input_para& inp,
                            bool final_output,
                            std::ofstream& ofs_running)
{
    ModuleBase::TITLE("ModuleIO", "ctrl_iter_pw");
    ModuleBase::timer::start("ModuleIO", "ctrl_iter_pw");
    //----------------------------------------------------------
    // 3) Print out electronic wavefunctions in pw basis
    // Select propagation steps in RT-TDDFT and ionic steps otherwise.
    //----------------------------------------------------------

    // if istep_in = -1, istep will not appear in file name
    // if iter_in = -1, iter will not appear in file name
    int istep_in = -1;
    int iter_in = -1;
    bool out_wfc_flag = false;
    const int output_frequency = inp.out_freq_ion;
    if (output_frequency > 0)
    {
        if (istep % output_frequency == 0)
        {
            // In mode 1 the fixed-name file accumulates one frame per ionic
            // step, so only the last electronic iteration of each selected
            // step is written (out_freq_elec is ignored). In modes 0 and 2
            // out_freq_elec still selects intermediate iterations.
            const bool last_elec_iter = (iter == inp.scf_nmax || conv_esolver || final_output);
            bool write_iter = last_elec_iter;
            if (inp.out_app_flag != 1)
            {
                write_iter = write_iter || (iter % inp.out_freq_elec == 0);
            }
            if (write_iter)
            {
                istep_in = istep;
                iter_in = iter;
                out_wfc_flag = true;
            }
        }
    }
    else if (iter == inp.scf_nmax || conv_esolver || final_output)
    {
        out_wfc_flag = true;
    }

    if (out_wfc_flag && (inp.out_wfc_pw == 1 || inp.out_wfc_pw == 2))
    {
        const std::string global_psi_dir = PARAM.globalv.global_psi_dir;
        // Mode-2 PSI/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_psi_dir);
        stp.sync_cpu();
        // istep_in is only the filename sentinel (-1 omits the step suffix);
        // pass the real ionic step separately so append mode keeps
        // accumulating frames even when the filename carries no step.
        const int append_step = istep;
        const std::string property_tag; // empty: plain KS wavefunction file name
        ModuleIO::write_wfc_pw(istep_in,
                               iter_in,
                               append_step,
                               GlobalV::KPAR,
                               GlobalV::MY_POOL,
                               GlobalV::MY_RANK,
                               inp.nbands,
                               inp.nspin,
                               PARAM.globalv.npol,
                               GlobalV::RANK_IN_POOL,
                               GlobalV::NPROC_IN_POOL,
                               inp.out_wfc_pw,
                               inp.out_app_flag,
                               inp.ecutwfc,
                               global_psi_dir,
                               stp.psi_cpu[0],
                               kv,
                               pw_wfc,
                               ofs_running,
                               property_tag,
                               /*band_group=*/0);
    }

    ModuleBase::timer::end("ModuleIO", "ctrl_iter_pw");
    return;
}

template <typename T, typename Device>
void ModuleIO::ctrl_scf_pw(const int istep,
                           UnitCell& ucell,
                           elecstate::ElecState* pelec,
                           const Charge& chr,
                           const pseudopot_cell_vnl& ppcell,
                           const K_Vectors& kv,
                           const ModulePW::PW_Basis_K* pw_wfc,
                           const ModulePW::PW_Basis* pw_rho,
                           const ModulePW::PW_Basis* pw_rhod,
                           const ModulePW::PW_Basis_Big* pw_big,
                           Setup_Psi_pw& stp,
                           const Parallel_Grid& para_grid,
                           const Input_para& inp,
                           std::ofstream& ofs_running)
{
    ModuleBase::TITLE("ModuleIO", "ctrl_scf_pw");
    ModuleBase::timer::start("ModuleIO", "ctrl_scf_pw");

    const int output_frequency = inp.out_freq_ion;
    const bool selected_step = output_frequency == 0 || (output_frequency > 0 && istep % output_frequency == 0);

    // Only the following postprocessors consume the double CPU mirror.
    if (inp.calculation == "nscf" && (inp.towannier90 || (berryphase::berry_phase_flag && ModuleSymmetry::Symmetry::symm_flag != 1)))
    {
        stp.sync_cpu();
    }

    //----------------------------------------------------------
    //! 4) Compute density of states (DOS)
    //----------------------------------------------------------
    if (inp.out_dos[0] != 0)
    {
        bool out_dos_tmp = false;

        // always tag the DOS file with the geometry index, so that PW and
        // LCAO share the same doss{spin}g{geom}.txt naming
        int istep_in = istep;

        if (output_frequency == 0)
        {
            out_dos_tmp = true;
        }
        else if (output_frequency > 0)
        {
            if (istep % output_frequency == 0)
            {
                out_dos_tmp = true;
                istep_in = istep;
            }
            else
            {
                out_dos_tmp = false;
            }
        }
        else
        {
            out_dos_tmp = false;
        }

        // SDFT computes its DOS from stochastic wavefunctions in
        // ESolver_SDFT_PW::after_all_runners (Sto_DOS), so the KS-based writer
        // above must not run for SDFT.
        if (inp.esolver_type == "sdft")
        {
            out_dos_tmp = false;
        }

        if (out_dos_tmp)
        {
            const std::string global_dos_dir = PARAM.globalv.global_dos_dir;
            // Mode-2 DOS/ subdirectory is created lazily at write time.
            ModuleBase::ensure_directory(global_dos_dir);
            ModuleIO::write_dos_pw(ucell,
                                   pelec->ekb,
                                   pelec->wg,
                                   kv,
                                   inp.nbands,
                                   istep_in,
                                   pelec->eferm,
                                   inp.dos_edelta_ev,
                                   inp.dos_scale,
                                   inp.dos_sigma,
                                   inp.nspin,
                                   inp.out_dos[0],
                                   PARAM.globalv.dos_setemax,
                                   inp.dos_emax_ev,
                                   PARAM.globalv.dos_setemin,
                                   inp.dos_emin_ev,
                                   PARAM.globalv.two_fermi,
                                   inp.out_app_flag,
                                   inp.out_dos[1],
                                   inp.bndpar,
                                   global_dos_dir,
                                   ofs_running);
        }
    }

    //------------------------------------------------------------------
    // 5) Write partial charges and real-space wavefunctions
    // for the current electronic state. Both follow out_freq_ion and
    // out_app_flag like the other per-step snapshot outputs.
    //------------------------------------------------------------------
    if (inp.out_pchg.size() > 0 && selected_step)
    {
        const std::string global_chg_dir = PARAM.globalv.global_chg_dir;
        // Mode-2 CHG/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_chg_dir);
        // Use the solver's native wavefunction precision for FFT and projector overlaps.
        ModuleIO::Get_pchg_pw<T, Device>
            output(*stp.template get_psi_t<T, Device>(), *pw_wfc, *pw_rho, *pw_rhod, ppcell, inp.nspin, inp.nbands);
        output.begin(&ucell, para_grid, kv, inp.out_pchg, global_chg_dir, inp.if_separate_k, inp.noncolin, istep, inp.out_app_flag, ofs_running, inp.kpar);
    }

    if ((inp.out_wfc_norm.size() > 0 || inp.out_wfc_re_im.size() > 0) && selected_step)
    {
        const std::string global_psi_dir = PARAM.globalv.global_psi_dir;
        // Mode-2 PSI/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_psi_dir);
        // Use the solver's native wavefunction precision for FFT.
        ModuleIO::Get_wf_pw<T, Device> output(*stp.template get_psi_t<T, Device>(), *pw_wfc, *pw_rho, *pw_rhod, inp.nspin, inp.nbands);
        output.begin(ucell, para_grid, kv, inp.out_wfc_norm, inp.out_wfc_re_im, global_psi_dir, istep, inp.out_app_flag, ofs_running);
    }

    //------------------------------------------------------------------
    //! 6) calculate Wannier functions in pw basis
    //------------------------------------------------------------------
    if (inp.calculation == "nscf" && inp.towannier90)
    {
        std::cout << FmtCore::format("\n * * * * * *\n << Start %s.\n", "Wannier functions calculation");
        toW90_PW wan(inp.out_wannier_mmn,
                     inp.out_wannier_amn,
                     inp.out_wannier_unk,
                     inp.out_wannier_eig,
                     inp.out_wannier_wvfn_formatted,
                     inp.nnkpfile,
                     inp.wannier_spin,
                     inp.nspin,
                     PARAM.inp.nbands,
                     PARAM.globalv.nqx,
                     PARAM.globalv.dq,
                     PARAM.globalv.npol);
        wan.set_tpiba_omega(ucell.tpiba, ucell.omega);
        wan.calculate(ucell, pelec->ekb, pw_wfc, pw_big, kv, stp.psi_cpu);
        std::cout << FmtCore::format(" >> Finish %s.\n * * * * * *\n", "Wannier functions calculation");
    }

    //------------------------------------------------------------------
    //! 7) calculate Berry phase polarization in pw basis
    //------------------------------------------------------------------
    if (inp.calculation == "nscf" && berryphase::berry_phase_flag && ModuleSymmetry::Symmetry::symm_flag != 1)
    {
        std::cout << FmtCore::format("\n * * * * * *\n << Start %s.\n", "Berry phase polarization");
        berryphase bp;
        bp.Macroscopic_polarization(ucell, pw_wfc->npwk_max, stp.psi_cpu, pw_rho, pw_wfc, kv);
        std::cout << FmtCore::format(" >> Finish %s.\n * * * * * *\n", "Berry phase polarization");
    }

    //------------------------------------------------------------------
    // 8) write spin constrian results in pw basis
    // spin constrain calculations, write atomic magnetization and magnetic force.
    //------------------------------------------------------------------
    if (inp.sc_mag_switch)
    {
        spinconstrain::SpinConstrain<std::complex<double>>& sc = spinconstrain::SpinConstrain<std::complex<double>>::getScInstance();
        spinconstrain::pw::cal_mi_pw(sc.state_, sc.psi, sc.pelec);
        spinconstrain::print_Mag_Force(sc, ofs_running);
    }

    //------------------------------------------------------------------
    // 9) write onsite occupations for charge and magnetizations
    //------------------------------------------------------------------
    const bool spinor_rt = inp.esolver_type == "tddft" && inp.nspin == 4;
    // RT writes endpoint magnetic series instead of this static occupation report.
    if (inp.onsite_radius > 0 && !spinor_rt)
    {
        stp.update_psi_d();
        projectors::OnsiteProjector<double, Device>* onsite_p = projectors::OnsiteProjector<double, Device>::get_instance();
        onsite_p->cal_occupations(stp.template get_psi_d<T, Device>(),
                                  pelec->wg,
                                  inp.nspin);
    }

    ModuleBase::timer::end("ModuleIO", "ctrl_scf_pw");
    return;
}

template <typename T, typename Device>
void ModuleIO::ctrl_runner_pw(UnitCell& ucell,
                              elecstate::ElecState* pelec,
                              ModulePW::PW_Basis_K* pw_wfc,
                              ModulePW::PW_Basis* pw_rho,
                              ModulePW::PW_Basis* pw_rhod,
                              Charge& chr,
                              K_Vectors& kv,
                              Setup_Psi_pw& stp,
                              Structure_Factor& sf,
                              pseudopot_cell_vnl& ppcell,
                              surchem& solvent,
                              Parallel_Grid& para_grid,
                              const int istep,
                              const Input_para& inp,
                              std::ofstream& ofs_running)
{
    ModuleBase::TITLE("ModuleIO", "ctrl_runner_pw");
    ModuleBase::timer::start("ModuleIO", "ctrl_runner_pw");

    // Create local ctx for device type deduction
    Device* ctx = nullptr;

    //----------------------------------------------------------
    //! 1) Compute LDOS
    //----------------------------------------------------------
    if (inp.out_ldos[0])
    {
        const std::string global_dos_dir = PARAM.globalv.global_dos_dir;
        // Mode-2 DOS/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_dos_dir);
        stp.update_psi_d();
        ModuleIO::cal_ldos_pw(reinterpret_cast<elecstate::ElecStatePW<std::complex<double>>*>(pelec),
                              *stp.template get_psi_d<T, Device>(),
                              ctx,
                              para_grid,
                              ucell,
                              inp.out_ldos,
                              inp.stm_bias,
                              inp.nspin,
                              istep,
                              global_dos_dir,
                              PARAM.globalv.two_fermi,
                              inp.nbands,
                              inp.dos_edelta_ev,
                              inp.dos_scale,
                              PARAM.globalv.dos_setemax,
                              inp.dos_emax_ev,
                              PARAM.globalv.dos_setemin,
                              inp.dos_emin_ev,
                              inp.dos_sigma,
                              inp.ldos_line,
                              ofs_running);
    }

    //----------------------------------------------------------
    //! 2) Calculate the spillage value,
    //! which are used to generate numerical atomic orbitals
    //----------------------------------------------------------
    if (inp.basis_type == "pw" && inp.out_spillage)
    {
        // ! Print out overlap matrices
        if (inp.out_spillage <= 2)
        {
            stp.sync_cpu();
            for (int i = 0; i < inp.bessel_nao_rcuts.size(); i++)
            {
                if (GlobalV::MY_RANK == 0)
                {
                    std::cout << "update value: bessel_nao_rcut <- " << std::fixed << inp.bessel_nao_rcuts[i] << " a.u." << std::endl;
                }
                Numerical_Basis numerical_basis;
                numerical_basis.output_overlap(stp.psi_cpu[0], sf, kv, pw_wfc, ucell, i);
            }
            ModuleBase::GlobalFunc::DONE(ofs_running, "BASIS OVERLAP (Q and S) GENERATION.");
        }
    }

    //----------------------------------------------------------
    //! 3) Use Kubo-Greenwood method to compute conductivities
    //----------------------------------------------------------
    if (inp.cal_cond)
    {
        using Real = typename GetTypeReal<T>::type;
        EleCond<Real, Device> elec_cond(&ucell, &kv, pelec, pw_wfc, stp.template get_psi_t<T, Device>(), &ppcell);
        elec_cond
            .KG(inp.cond_smear, inp.cond_fwhm, inp.cond_wcut, inp.cond_dw, inp.cond_dt, inp.cond_nonlocal, inp.cond_mgga_vel, pelec->wg);
    }

#ifdef __MLALGO
    //----------------------------------------------------------
    //! 4) generate training data for ML-KEDF
    //----------------------------------------------------------
    if (inp.of_ml_gene_data == 1)
    {
        pelec->pot->update_from_charge(&chr, &ucell);

        ModuleIO::Write_MLKEDF_Descriptors write_mlkedf_desc;
        write_mlkedf_desc.cal_tool->set_para(chr.nrxx,
                                             inp.nelec,
                                             inp.of_tf_weight,
                                             inp.of_vw_weight,
                                             inp.of_ml_chi_p,
                                             inp.of_ml_chi_q,
                                             inp.of_ml_chi_xi,
                                             inp.of_ml_chi_pnl,
                                             inp.of_ml_chi_qnl,
                                             inp.of_ml_nkernel,
                                             inp.of_ml_kernel,
                                             inp.of_ml_kernel_scaling,
                                             inp.of_ml_yukawa_alpha,
                                             inp.of_ml_kernel_file,
                                             ucell.omega,
                                             pw_rho,
                                             ofs_running);

        write_mlkedf_desc.generateTrainData_KS(PARAM.globalv.global_mlkedf_descriptor_dir,
                                               stp.template get_psi_t<T, Device>(),
                                               pelec,
                                               pw_wfc,
                                               pw_rho,
                                               ucell,
                                               pelec->pot->get_eff_v(0),
                                               chr.nrxx);
    }
#endif

    ModuleBase::timer::end("ModuleIO", "ctrl_runner_pw");
}

// complex<float> + CPU
template void ModuleIO::ctrl_scf_pw<std::complex<float>, base_device::DEVICE_CPU>(const int nstep,
                                                                                  UnitCell& ucell,
                                                                                  elecstate::ElecState* pelec,
                                                                                  const Charge& chr,
                                                                                  const pseudopot_cell_vnl& ppcell,
                                                                                  const K_Vectors& kv,
                                                                                  const ModulePW::PW_Basis_K* pw_wfc,
                                                                                  const ModulePW::PW_Basis* pw_rho,
                                                                                  const ModulePW::PW_Basis* pw_rhod,
                                                                                  const ModulePW::PW_Basis_Big* pw_big,
                                                                                  Setup_Psi_pw& stp,
                                                                                  const Parallel_Grid& para_grid,
                                                                                  const Input_para& inp,
                                                                                  std::ofstream& ofs_running);

// complex<double> + CPU
template void ModuleIO::ctrl_scf_pw<std::complex<double>, base_device::DEVICE_CPU>(const int nstep,
                                                                                   UnitCell& ucell,
                                                                                   elecstate::ElecState* pelec,
                                                                                   const Charge& chr,
                                                                                   const pseudopot_cell_vnl& ppcell,
                                                                                   const K_Vectors& kv,
                                                                                   const ModulePW::PW_Basis_K* pw_wfc,
                                                                                   const ModulePW::PW_Basis* pw_rho,
                                                                                   const ModulePW::PW_Basis* pw_rhod,
                                                                                   const ModulePW::PW_Basis_Big* pw_big,
                                                                                   Setup_Psi_pw& stp,
                                                                                   const Parallel_Grid& para_grid,
                                                                                   const Input_para& inp,
                                                                                   std::ofstream& ofs_running);

#if ((defined __CUDA) || (defined __ROCM))
// complex<float> + GPU
template void ModuleIO::ctrl_scf_pw<std::complex<float>, base_device::DEVICE_GPU>(const int nstep,
                                                                                  UnitCell& ucell,
                                                                                  elecstate::ElecState* pelec,
                                                                                  const Charge& chr,
                                                                                  const pseudopot_cell_vnl& ppcell,
                                                                                  const K_Vectors& kv,
                                                                                  const ModulePW::PW_Basis_K* pw_wfc,
                                                                                  const ModulePW::PW_Basis* pw_rho,
                                                                                  const ModulePW::PW_Basis* pw_rhod,
                                                                                  const ModulePW::PW_Basis_Big* pw_big,
                                                                                  Setup_Psi_pw& stp,
                                                                                  const Parallel_Grid& para_grid,
                                                                                  const Input_para& inp,
                                                                                  std::ofstream& ofs_running);

// complex<double> + GPU
template void ModuleIO::ctrl_scf_pw<std::complex<double>, base_device::DEVICE_GPU>(const int nstep,
                                                                                   UnitCell& ucell,
                                                                                   elecstate::ElecState* pelec,
                                                                                   const Charge& chr,
                                                                                   const pseudopot_cell_vnl& ppcell,
                                                                                   const K_Vectors& kv,
                                                                                   const ModulePW::PW_Basis_K* pw_wfc,
                                                                                   const ModulePW::PW_Basis* pw_rho,
                                                                                   const ModulePW::PW_Basis* pw_rhod,
                                                                                   const ModulePW::PW_Basis_Big* pw_big,
                                                                                   Setup_Psi_pw& stp,
                                                                                   const Parallel_Grid& para_grid,
                                                                                   const Input_para& inp,
                                                                                   std::ofstream& ofs_running);
#endif

// complex<float> + CPU
template void ModuleIO::ctrl_runner_pw<std::complex<float>, base_device::DEVICE_CPU>(UnitCell& ucell,
                                                                                     elecstate::ElecState* pelec,
                                                                                     ModulePW::PW_Basis_K* pw_wfc,
                                                                                     ModulePW::PW_Basis* pw_rho,
                                                                                     ModulePW::PW_Basis* pw_rhod,
                                                                                     Charge& chr,
                                                                                     K_Vectors& kv,
                                                                                     Setup_Psi_pw& stp,
                                                                                     Structure_Factor& sf,
                                                                                     pseudopot_cell_vnl& ppcell,
                                                                                     surchem& solvent,
                                                                                     Parallel_Grid& para_grid,
                                                                                     const int istep,
                                                                                     const Input_para& inp,
                                                                                     std::ofstream& ofs_running);

// complex<double> + CPU
template void ModuleIO::ctrl_runner_pw<std::complex<double>, base_device::DEVICE_CPU>(UnitCell& ucell,
                                                                                      elecstate::ElecState* pelec,
                                                                                      ModulePW::PW_Basis_K* pw_wfc,
                                                                                      ModulePW::PW_Basis* pw_rho,
                                                                                      ModulePW::PW_Basis* pw_rhod,
                                                                                      Charge& chr,
                                                                                      K_Vectors& kv,
                                                                                      Setup_Psi_pw& stp,
                                                                                      Structure_Factor& sf,
                                                                                      pseudopot_cell_vnl& ppcell,
                                                                                      surchem& solvent,
                                                                                      Parallel_Grid& para_grid,
                                                                                      const int istep,
                                                                                      const Input_para& inp,
                                                                                      std::ofstream& ofs_running);

#if ((defined __CUDA) || (defined __ROCM))
// complex<float> + GPU
template void ModuleIO::ctrl_runner_pw<std::complex<float>, base_device::DEVICE_GPU>(UnitCell& ucell,
                                                                                     elecstate::ElecState* pelec,
                                                                                     ModulePW::PW_Basis_K* pw_wfc,
                                                                                     ModulePW::PW_Basis* pw_rho,
                                                                                     ModulePW::PW_Basis* pw_rhod,
                                                                                     Charge& chr,
                                                                                     K_Vectors& kv,
                                                                                     Setup_Psi_pw& stp,
                                                                                     Structure_Factor& sf,
                                                                                     pseudopot_cell_vnl& ppcell,
                                                                                     surchem& solvent,
                                                                                     Parallel_Grid& para_grid,
                                                                                     const int istep,
                                                                                     const Input_para& inp,
                                                                                     std::ofstream& ofs_running);

// complex<double> + GPU
template void ModuleIO::ctrl_runner_pw<std::complex<double>, base_device::DEVICE_GPU>(UnitCell& ucell,
                                                                                      elecstate::ElecState* pelec,
                                                                                      ModulePW::PW_Basis_K* pw_wfc,
                                                                                      ModulePW::PW_Basis* pw_rho,
                                                                                      ModulePW::PW_Basis* pw_rhod,
                                                                                      Charge& chr,
                                                                                      K_Vectors& kv,
                                                                                      Setup_Psi_pw& stp,
                                                                                      Structure_Factor& sf,
                                                                                      pseudopot_cell_vnl& ppcell,
                                                                                      surchem& solvent,
                                                                                      Parallel_Grid& para_grid,
                                                                                      const int istep,
                                                                                      const Input_para& inp,
                                                                                      std::ofstream& ofs_running);
#endif
