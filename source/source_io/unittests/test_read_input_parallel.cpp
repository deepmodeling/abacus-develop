#include "source_base/tool_quit.h"
#include "source_io/module_parameter/parameter.h"
#include "source_io/module_parameter/read_input.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <cstdio>
#include <fstream>
#include <functional>
#include <limits>
#include <map>

// #ifdef __MPI
#include "mpi.h"
#include "source_base/parallel_global.h"
#include "source_basis/module_pw/test/test_tool.h"
// #endif
/************************************************
 *  unit test of read_input.cpp
 ***********************************************/

/**
 * - Tested Functions:
 *   - ParaRead:
 *     - read INPUT file and STRU file
 *   - Check:
 *    - check_mode = true
 */

class InputParaTest : public testing::Test
{
  protected:
};

// #ifdef __MPI
TEST_F(InputParaTest, ParaRead)
{
    const MPICommGroup world(MPI_COMM_WORLD);
    ModuleIO::ReadInput readinput(world.grank);
    Parameter param;
    param.set_pal_param(world.grank, world.gsize, 1);
    readinput.read_parameters(param, "./support/INPUT");
    EXPECT_EQ(param.inp.suffix, "autotest");
    EXPECT_EQ(param.inp.stru_file, "./support/STRU");
    EXPECT_EQ(param.inp.kpoint_file, "KPT");
    EXPECT_EQ(param.inp.pseudo_dir, "../../PP_ORB/");
    EXPECT_EQ(param.inp.orbital_dir, "../../PP_ORB/");
    EXPECT_EQ(param.inp.read_file_dir, "OUT.autotest/");
    EXPECT_EQ(param.inp.latname, "none");
    EXPECT_EQ(param.inp.calculation, "scf");
    EXPECT_EQ(param.inp.esolver_type, "ksdft");
    EXPECT_DOUBLE_EQ(param.inp.pseudo_rcut, 15.0);
    EXPECT_FALSE(param.inp.pseudo_mesh);
    EXPECT_EQ(param.inp.ntype, 1);
    EXPECT_EQ(param.inp.nbands, 8);
    EXPECT_EQ(param.inp.nbands_sto, 256);
    EXPECT_EQ(param.inp.out_pchg.size(), 0);
    EXPECT_EQ(param.inp.out_wfc_norm.size(), 0);
    EXPECT_EQ(param.inp.out_wfc_re_im.size(), 0);
    EXPECT_FALSE(param.inp.if_separate_k);
    EXPECT_EQ(param.inp.pw_seed, 1);
    EXPECT_EQ(param.inp.emin_sto, 0.0);
    EXPECT_EQ(param.inp.emax_sto, 0.0);
    EXPECT_EQ(param.inp.nche_sto, 100);
    EXPECT_EQ(param.inp.seed_sto, 0);
    EXPECT_EQ(param.inp.initsto_ecut, 0.0);
    EXPECT_EQ(param.inp.bndpar, 1);
    EXPECT_EQ(param.inp.kpar, 1);
    EXPECT_EQ(param.inp.initsto_freq, 0);
    EXPECT_EQ(param.inp.method_sto, 2);
    EXPECT_EQ(param.inp.npart_sto, 1);
    EXPECT_FALSE(param.inp.cal_cond);
    EXPECT_EQ(param.inp.dos_nche, 100);
    EXPECT_DOUBLE_EQ(param.inp.cond_che_thr, 1e-8);
    EXPECT_DOUBLE_EQ(param.inp.cond_dw, 0.1);
    EXPECT_DOUBLE_EQ(param.inp.cond_wcut, 10);
    EXPECT_EQ(param.inp.cond_dt, 0.07);
    EXPECT_EQ(param.inp.cond_dtbatch, 2);
    EXPECT_DOUBLE_EQ(param.inp.cond_fwhm, 0.3);
    EXPECT_TRUE(param.inp.cond_nonlocal);
    EXPECT_TRUE(param.inp.cond_mgga_vel);
    EXPECT_FALSE(param.inp.berry_phase);
    EXPECT_EQ(param.inp.ocp_kb.size(), 2);
    EXPECT_EQ(param.inp.ocp_kb[0], 1);
    EXPECT_EQ(param.inp.ocp_kb[1], 1);
    EXPECT_EQ(param.inp.gdir, 3);
    EXPECT_FALSE(param.inp.towannier90);
    EXPECT_EQ(param.inp.nnkpfile, "seedname.nnkp");
    EXPECT_EQ(param.inp.wannier_spin, "up");
    EXPECT_EQ(param.inp.wannier_method, 1);
    EXPECT_TRUE(param.inp.out_wannier_amn);
    EXPECT_TRUE(param.inp.out_wannier_mmn);
    EXPECT_TRUE(param.inp.out_wannier_unk);
    EXPECT_TRUE(param.inp.out_wannier_eig);
    EXPECT_TRUE(param.inp.out_wannier_wvfn_formatted);
    EXPECT_DOUBLE_EQ(param.inp.kspacing[0], 0.0);
    EXPECT_DOUBLE_EQ(param.inp.kspacing[1], 0.0);
    EXPECT_DOUBLE_EQ(param.inp.kspacing[2], 0.0);
    EXPECT_DOUBLE_EQ(param.inp.min_dist_coef, 0.2);
    EXPECT_EQ(param.inp.gint_precision, "double");
    EXPECT_EQ(param.inp.dft_functional, "hse");
    EXPECT_EQ(Parameter().inp.gga_grad, 0);
    EXPECT_EQ(param.inp.gga_grad, 2);
    EXPECT_DOUBLE_EQ(param.inp.xc_temperature, 0.0);
    EXPECT_EQ(param.inp.nspin, 1);
    EXPECT_DOUBLE_EQ(param.inp.nelec, 0.0);
    EXPECT_EQ(param.inp.lmaxmax, 2);
    EXPECT_EQ(param.inp.basis_type, "lcao");
    EXPECT_EQ(param.inp.ks_solver, "genelpa");
    EXPECT_DOUBLE_EQ(param.inp.search_radius, -1.0);
    EXPECT_EQ(param.inp.symmetry, "1");
    EXPECT_FALSE(param.inp.init_vel);
    EXPECT_DOUBLE_EQ(param.inp.symmetry_prec, 1.0e-6);
    EXPECT_TRUE(param.inp.symmetry_autoclose);
    EXPECT_EQ(param.inp.cal_force, 0);
    EXPECT_NEAR(param.inp.force_thr, 1.0e-3, 1.0e-7);
    EXPECT_DOUBLE_EQ(param.inp.force_zero_out, 0);
    EXPECT_DOUBLE_EQ(param.inp.stress_thr, 1.0e-2);
    EXPECT_DOUBLE_EQ(param.inp.press1, 0.0);
    EXPECT_DOUBLE_EQ(param.inp.press2, 0.0);
    EXPECT_DOUBLE_EQ(param.inp.press3, 0.0);
    EXPECT_FALSE(param.inp.cal_stress);
    EXPECT_EQ(param.inp.fixed_axes, "None");
    EXPECT_FALSE(param.inp.fixed_ibrav);
    EXPECT_FALSE(param.inp.fixed_atoms);
    EXPECT_EQ(param.inp.relax_method, "cg");
    EXPECT_DOUBLE_EQ(param.inp.relax_cg_thr, 0.5);
    EXPECT_EQ(param.inp.out_level, "ie");
    EXPECT_TRUE(param.globalv.out_md_control);
    EXPECT_DOUBLE_EQ(param.inp.relax_bfgs_w1, 0.01);
    EXPECT_DOUBLE_EQ(param.inp.relax_bfgs_w2, 0.5);
    EXPECT_DOUBLE_EQ(param.inp.relax_bfgs_rmax, 0.8);
    EXPECT_DOUBLE_EQ(param.inp.relax_bfgs_rmin, 1e-5);
    EXPECT_DOUBLE_EQ(param.inp.relax_bfgs_init, 0.5);
    EXPECT_DOUBLE_EQ(param.inp.relax_scale_force, 0.5);
    EXPECT_EQ(param.inp.nbspline, -1);
    EXPECT_FALSE(param.globalv.gamma_only_pw);
    EXPECT_TRUE(param.globalv.gamma_only_local);
    EXPECT_DOUBLE_EQ(param.inp.ecutwfc, 20.0);
    EXPECT_DOUBLE_EQ(param.inp.erf_ecut, 20.0);
    EXPECT_DOUBLE_EQ(param.inp.erf_height, 20.0);
    EXPECT_DOUBLE_EQ(param.inp.erf_sigma, 4.0);
    EXPECT_DOUBLE_EQ(param.inp.ecutrho, 80);
    EXPECT_EQ(param.inp.fft_mode, 0);
    EXPECT_EQ(param.globalv.ncx, 0);
    EXPECT_EQ(param.globalv.ncy, 0);
    EXPECT_EQ(param.globalv.ncz, 0);
    EXPECT_EQ(param.inp.nx, 0);
    EXPECT_EQ(param.inp.ny, 0);
    EXPECT_EQ(param.inp.nz, 0);
    EXPECT_EQ(param.inp.bx, 2);
    EXPECT_EQ(param.inp.by, 2);
    EXPECT_EQ(param.inp.bz, 2);
    EXPECT_EQ(param.inp.ndx, 0);
    EXPECT_EQ(param.inp.ndy, 0);
    EXPECT_EQ(param.inp.ndz, 0);
    EXPECT_EQ(param.inp.diago_proc, world.gsize);
    EXPECT_EQ(param.inp.pw_diag_nmax, 50);
    EXPECT_EQ(param.inp.diago_cg_prec, 1);
    EXPECT_EQ(param.inp.pw_diag_ndim, 4);
    EXPECT_DOUBLE_EQ(param.inp.pw_diag_thr, 1.0e-2);
    EXPECT_FALSE(param.inp.diago_smooth_ethr);
    EXPECT_EQ(param.inp.nb2d, 0);
    EXPECT_EQ(param.inp.nurse, 0);
    EXPECT_EQ(param.inp.t_in_h, 1);
    EXPECT_EQ(param.inp.vl_in_h, 1);
    EXPECT_EQ(param.inp.vnl_in_h, 1);
    EXPECT_EQ(param.inp.vh_in_h, 1);
    EXPECT_EQ(param.inp.vion_in_h, 1);
    EXPECT_EQ(PARAM.inp.test_force, 0);
    EXPECT_EQ(param.inp.test_stress, 0);
    EXPECT_NEAR(param.inp.scf_thr, 1.0e-8, 1.0e-15);
    EXPECT_EQ(param.inp.scf_os_stop, 1);
    EXPECT_NEAR(param.inp.scf_os_thr, -0.02, 1.0e-15);
    EXPECT_EQ(param.inp.scf_os_ndim, 10);
    EXPECT_EQ(param.inp.sc_os_ndim, 5);
    EXPECT_NEAR(param.inp.scf_ene_thr, 1.0e-6, 1.0e-15);
    EXPECT_EQ(param.inp.scf_nmax, 50);
    EXPECT_EQ(param.inp.relax_nmax, 1);
    EXPECT_EQ(param.inp.out_stru[0], 0);
    EXPECT_EQ(param.inp.out_stru[1], 1);
    EXPECT_EQ(param.inp.smearing_method, "gauss");
    EXPECT_DOUBLE_EQ(param.inp.smearing_sigma, 0.002);
    EXPECT_EQ(param.inp.mixing_mode, "broyden");
    EXPECT_DOUBLE_EQ(param.inp.mixing_beta, 0.7);
    EXPECT_EQ(param.inp.mixing_ndim, 8);
    EXPECT_DOUBLE_EQ(param.inp.mixing_gg0, 0.00);
    EXPECT_EQ(param.inp.init_wfc, "atomic");
    EXPECT_EQ(param.inp.mem_saver, 0);
    EXPECT_EQ(param.inp.init_chg, "atomic");
    EXPECT_EQ(param.inp.chg_extrap, "atomic");
    EXPECT_EQ(param.inp.out_freq_elec, 50);
    EXPECT_EQ(param.inp.out_freq_ion, 0);
    EXPECT_EQ(param.inp.out_freq_td_compat, 0);
    EXPECT_EQ(param.inp.out_chg[0], 0);
    EXPECT_EQ(param.inp.out_chg[1], 3);
    EXPECT_EQ(param.inp.out_elf[0], 0);
    EXPECT_EQ(param.inp.out_elf[1], 3);
    EXPECT_EQ(param.inp.out_dmk[0], 0);
    EXPECT_EQ(param.inp.out_dmr[0], 0);
    EXPECT_EQ(param.inp.deepks_out_labels, 0);
    EXPECT_EQ(param.inp.deepks_scf, 0);
    EXPECT_EQ(param.inp.deepks_equiv, 0);
    EXPECT_EQ(param.inp.deepks_bandgap, 0);
    EXPECT_EQ(param.inp.deepks_out_unittest, 0);
    EXPECT_EQ(param.inp.out_pot[0], 2);
    EXPECT_EQ(param.inp.out_sol[0], 0);
    EXPECT_EQ(param.inp.out_sol[1], 6);
    EXPECT_EQ(param.inp.out_wfc_pw, 0);
    EXPECT_EQ(param.inp.out_dos[0], 0);
    EXPECT_EQ(param.inp.out_dos[1], 6);
    EXPECT_EQ(param.inp.out_ldos[0], 1);
    EXPECT_EQ(param.inp.out_ldos[1], 3);
    EXPECT_EQ(param.inp.out_band[0], 0);
    EXPECT_EQ(param.inp.out_band[1], 8);
    EXPECT_EQ(param.inp.out_proj_band, 0);
    EXPECT_EQ(param.inp.out_mat_hs[0], 0);
    EXPECT_EQ(param.inp.out_mat_hs[1], 8);
    EXPECT_EQ(param.inp.out_mat_hs2[0], 0);
    EXPECT_EQ(param.inp.out_mat_hs2[1], 8);
    EXPECT_EQ(param.inp.out_hsk[0], 0);
    EXPECT_EQ(param.inp.out_hsk[1], 8);
    EXPECT_EQ(param.inp.out_hsr[0], 0);
    EXPECT_EQ(param.inp.out_hsr[1], 8);
    EXPECT_EQ(param.inp.out_mat_xc[0], 0);
    EXPECT_EQ(param.inp.out_mat_xc[1], 8);
    EXPECT_EQ(param.inp.out_mat_xc2[0], 0);
    EXPECT_EQ(param.inp.out_mat_xc2[1], 8);
    EXPECT_FALSE(param.inp.out_eband);
    EXPECT_EQ(param.inp.out_app_flag, 0);
    EXPECT_EQ(param.inp.out_mat_r[0], 0);
    EXPECT_EQ(param.inp.out_mat_r[1], 8);
    EXPECT_FALSE(param.inp.out_wfc_lcao);
    EXPECT_FALSE(param.inp.out_alllog);
    EXPECT_DOUBLE_EQ(param.inp.dos_emin_ev, -15);
    EXPECT_DOUBLE_EQ(param.inp.dos_emax_ev, 15);
    EXPECT_DOUBLE_EQ(param.inp.dos_edelta_ev, 0.03);
    EXPECT_DOUBLE_EQ(param.inp.dos_scale, 0.01);
    EXPECT_DOUBLE_EQ(param.inp.dos_sigma, 0.07);
    EXPECT_DOUBLE_EQ(param.inp.stm_bias[0], 2.0);
    EXPECT_DOUBLE_EQ(param.inp.stm_bias[1], 0.1);
    EXPECT_EQ(param.inp.stm_bias[2], 5);
    EXPECT_DOUBLE_EQ(param.inp.ldos_line[0], 0.1);
    EXPECT_DOUBLE_EQ(param.inp.ldos_line[1], 0.2);
    EXPECT_DOUBLE_EQ(param.inp.ldos_line[2], 0.3);
    EXPECT_DOUBLE_EQ(param.inp.ldos_line[3], 0.4);
    EXPECT_DOUBLE_EQ(param.inp.ldos_line[4], 0.5);
    EXPECT_DOUBLE_EQ(param.inp.ldos_line[5], 0.6);
    EXPECT_EQ(param.inp.ldos_line[6], 200);
    EXPECT_FALSE(param.inp.out_element_info);
    EXPECT_DOUBLE_EQ(param.inp.lcao_ecut, 20);
    EXPECT_DOUBLE_EQ(param.inp.lcao_dk, 0.01);
    EXPECT_DOUBLE_EQ(param.inp.lcao_dr, 0.01);
    EXPECT_DOUBLE_EQ(param.inp.lcao_rmax, 30);
    EXPECT_TRUE(param.inp.bessel_nao_smooth);
    EXPECT_DOUBLE_EQ(param.inp.bessel_nao_sigma, 0.1);
    EXPECT_EQ(std::stod(param.inp.bessel_nao_ecut), 20);
    EXPECT_DOUBLE_EQ(param.inp.bessel_nao_rcuts[0], 6.0);
    EXPECT_DOUBLE_EQ(param.inp.bessel_nao_tolerence, 1E-12);
    EXPECT_EQ(param.inp.bessel_descriptor_lmax, 2);
    EXPECT_TRUE(param.inp.bessel_descriptor_smooth);
    EXPECT_DOUBLE_EQ(param.inp.bessel_descriptor_sigma, 0.1);
    EXPECT_EQ(std::stod(param.inp.bessel_descriptor_ecut), 20);
    EXPECT_DOUBLE_EQ(param.inp.bessel_descriptor_rcut, 6.0);
    EXPECT_DOUBLE_EQ(param.inp.bessel_descriptor_tolerence, 1E-12);
    EXPECT_FALSE(param.inp.efield_flag);
    EXPECT_FALSE(param.inp.dip_cor_flag);
    EXPECT_EQ(param.inp.efield_dir, 2);
    EXPECT_DOUBLE_EQ(param.inp.efield_pos_max, 0.5);
    EXPECT_DOUBLE_EQ(param.inp.efield_pos_dec, 0.1);
    EXPECT_DOUBLE_EQ(param.inp.efield_amp, 0.0);
    EXPECT_FALSE(param.inp.gate_flag);
    EXPECT_DOUBLE_EQ(param.inp.zgate, 0.5);
    EXPECT_FALSE(param.inp.relax);
    EXPECT_FALSE(param.inp.block);
    EXPECT_DOUBLE_EQ(param.inp.block_down, 0.45);
    EXPECT_DOUBLE_EQ(param.inp.block_up, 0.55);
    EXPECT_DOUBLE_EQ(param.inp.block_height, 0.1);
    EXPECT_EQ(param.inp.vdw_method, "d2");
    EXPECT_EQ(std::stod(param.inp.vdw_s6), 0.75);
    EXPECT_EQ(param.inp.vdw_s8, "default");
    EXPECT_EQ(param.inp.vdw_a1, "default");
    EXPECT_EQ(param.inp.vdw_a2, "default");
    EXPECT_DOUBLE_EQ(param.inp.vdw_d, 20);
    EXPECT_FALSE(param.inp.vdw_abc);
    EXPECT_EQ(std::stod(param.inp.vdw_cutoff_radius), 56.6918);
    EXPECT_EQ(param.inp.vdw_radius_unit, "Bohr");
    EXPECT_DOUBLE_EQ(param.inp.vdw_cutoff_width2, 0.05);
    EXPECT_DOUBLE_EQ(param.inp.vdw_cutoff_width3, 0.0);
    EXPECT_DOUBLE_EQ(param.inp.vdw_cn_thr, 40.0);
    EXPECT_EQ(param.inp.vdw_cn_thr_unit, "Bohr");
    EXPECT_EQ(param.inp.vdw_C6_file, "default");
    EXPECT_EQ(param.inp.vdw_C6_unit, "Jnm6/mol");
    EXPECT_EQ(param.inp.vdw_R0_file, "default");
    EXPECT_EQ(param.inp.vdw_R0_unit, "A");
    EXPECT_EQ(param.inp.vdw_cutoff_type, "radius");
    EXPECT_EQ(param.inp.vdw_cutoff_period[0], 3);
    EXPECT_EQ(param.inp.vdw_cutoff_period[1], 3);
    EXPECT_EQ(param.inp.vdw_cutoff_period[2], 3);
    EXPECT_DOUBLE_EQ(std::stod(param.inp.exx_fock_alpha[0]), 1);
    EXPECT_DOUBLE_EQ(std::stod(param.inp.exx_erfc_alpha[0]), 0.25);
    EXPECT_EQ(param.inp.exx_real_number, "1");
    EXPECT_EQ(param.inp.exx_singularity_correction, "limits");
    EXPECT_DOUBLE_EQ(std::stod(param.inp.exx_erfc_omega[0]), 0.11);
    EXPECT_TRUE(param.inp.exx_separate_loop);
    EXPECT_EQ(param.inp.exx_hybrid_step, 100);
    EXPECT_DOUBLE_EQ(std::stod(param.inp.exx_fock_lambda[0]), 0.3);
    EXPECT_DOUBLE_EQ(param.inp.exx_mixing_beta, 1.0);
    EXPECT_DOUBLE_EQ(param.inp.exx_pca_threshold, 0);
    EXPECT_DOUBLE_EQ(param.inp.exx_c_threshold, 0);
    EXPECT_DOUBLE_EQ(param.inp.exx_v_threshold, 0);
    EXPECT_DOUBLE_EQ(param.inp.exx_dm_threshold, 0);
    EXPECT_DOUBLE_EQ(param.inp.exx_c_grad_threshold, 0);
    EXPECT_DOUBLE_EQ(param.inp.exx_v_grad_threshold, 0);
    EXPECT_DOUBLE_EQ(param.inp.exx_c_grad_r_threshold, 0);
    EXPECT_DOUBLE_EQ(param.inp.exx_v_grad_r_threshold, 0);
    EXPECT_EQ(param.inp.exx_ccp_rmesh_times, "1.5");
    EXPECT_DOUBLE_EQ(param.inp.rpa_ccp_rmesh_times, 10.0);
    EXPECT_EQ(param.inp.out_librpa_ver, 1);
    EXPECT_EQ(param.inp.exx_opt_orb_lmax, 0);
    EXPECT_DOUBLE_EQ(param.inp.exx_opt_orb_ecut, 0.0);
    EXPECT_DOUBLE_EQ(param.inp.exx_opt_orb_tolerence, 0.0);
    EXPECT_DOUBLE_EQ(param.inp.shrink_abfs_pca_thr, 0.02);
    EXPECT_DOUBLE_EQ(param.inp.shrink_LU_inv_thr, 1e-5);
    EXPECT_TRUE(param.inp.exx_coul_moment);
    EXPECT_TRUE(param.inp.exx_rotate_abfs);
    EXPECT_DOUBLE_EQ(param.inp.exx_multip_moments_threshold, 1e-12);
    EXPECT_FALSE(param.inp.noncolin);
    EXPECT_FALSE(param.inp.lspinorb);
    EXPECT_DOUBLE_EQ(param.inp.soc_lambda, 1.0);
    EXPECT_EQ(param.inp.td_vext, 0);
    EXPECT_EQ(param.inp.propagator, 0);
    EXPECT_EQ(param.inp.td_stype, 0);
    EXPECT_THAT(param.inp.td_ttype, testing::ElementsAre(0));
    EXPECT_EQ(param.inp.td_tstart, 1);
    EXPECT_EQ(param.inp.td_tend, 1000);
    EXPECT_EQ(param.inp.td_lcut1, 0.05);
    EXPECT_EQ(param.inp.td_lcut2, 0.95);
    EXPECT_THAT(param.inp.td_efield_amp, testing::ElementsAre(0.25));
    EXPECT_THAT(param.inp.td_gauss_freq, testing::ElementsAre(22.13));
    EXPECT_THAT(param.inp.td_gauss_phase, testing::ElementsAre(0.0));
    EXPECT_THAT(param.inp.td_gauss_t0, testing::ElementsAre(100.0));
    EXPECT_THAT(param.inp.td_gauss_sigma, testing::ElementsAre(30.0));
    EXPECT_THAT(param.inp.td_trape_freq, testing::ElementsAre(1.60));
    EXPECT_THAT(param.inp.td_trape_phase, testing::ElementsAre(0.0));
    EXPECT_THAT(param.inp.td_trape_t1, testing::ElementsAre(1875.0));
    EXPECT_THAT(param.inp.td_trape_t2, testing::ElementsAre(5625.0));
    EXPECT_THAT(param.inp.td_trape_t3, testing::ElementsAre(7500.0));
    EXPECT_THAT(param.inp.td_trigo_freq1, testing::ElementsAre(1.164656));
    EXPECT_THAT(param.inp.td_trigo_freq2, testing::ElementsAre(0.029116));
    EXPECT_THAT(param.inp.td_trigo_phase1, testing::ElementsAre(0.0));
    EXPECT_THAT(param.inp.td_trigo_phase2, testing::ElementsAre(0.0));
    EXPECT_THAT(param.inp.td_heavi_t0, testing::ElementsAre(100.0));
    EXPECT_THAT(param.inp.td_supsine_tstart, testing::ElementsAre(1));
    EXPECT_THAT(param.inp.td_supsine_tend, testing::ElementsAre(1000));

    EXPECT_EQ(param.inp.out_dipole, 0);
    EXPECT_EQ(param.inp.out_efield, 0);
    EXPECT_EQ(param.inp.td_print_eij, -1.0);
    EXPECT_EQ(param.inp.td_edm, 0);
    EXPECT_DOUBLE_EQ(param.inp.cell_factor, 1.2);
    EXPECT_EQ(param.inp.out_mul, 0);
    EXPECT_FALSE(param.inp.test_skip_ewald);
    EXPECT_EQ(param.inp.dft_plus_u, 0);
    EXPECT_FALSE(param.inp.yukawa_potential);
    EXPECT_DOUBLE_EQ(param.inp.yukawa_lambda, -1.0);
    EXPECT_EQ(param.inp.onsite_radius, 0.0);
    EXPECT_EQ(param.inp.init_occ_mat, 0);
    EXPECT_EQ(param.inp.omc, 0);
    EXPECT_FALSE(param.inp.dft_plus_dmft);
    EXPECT_FALSE(param.inp.rpa);
    EXPECT_FALSE(param.inp.rpa_out_vel);
    EXPECT_EQ(param.inp.rpa_outdir, "OUT." + param.inp.suffix + "/librpa/");
    EXPECT_EQ(param.inp.imp_sol, 0);
    EXPECT_DOUBLE_EQ(param.inp.eb_k, 80.0);
    EXPECT_DOUBLE_EQ(param.inp.tau, 1.0798 * 1e-5);
    EXPECT_DOUBLE_EQ(param.inp.sigma_k, 0.6);
    EXPECT_DOUBLE_EQ(param.inp.nc_k, 0.00037);
    EXPECT_EQ(param.inp.of_kinetic, "vw");
    EXPECT_EQ(param.inp.of_method, "tn");
    EXPECT_EQ(param.inp.of_conv, "energy");
    EXPECT_DOUBLE_EQ(param.inp.of_tole, 1e-6);
    EXPECT_DOUBLE_EQ(param.inp.of_tolp, 1e-5);
    EXPECT_DOUBLE_EQ(param.inp.of_tf_weight, 1.);
    EXPECT_DOUBLE_EQ(param.inp.of_vw_weight, 1.);
    EXPECT_DOUBLE_EQ(param.inp.of_wt_alpha, 0.833333);
    EXPECT_DOUBLE_EQ(param.inp.of_wt_beta, 0.833333);
    EXPECT_DOUBLE_EQ(param.inp.of_wt_rho0, 1.);
    EXPECT_TRUE(param.inp.of_hold_rho0);
    EXPECT_DOUBLE_EQ(param.inp.of_lkt_a, 1.3);
    EXPECT_FALSE(param.inp.of_full_pw);
    EXPECT_EQ(param.inp.of_full_pw_dim, 0);
    EXPECT_FALSE(param.inp.of_read_kernel);
    EXPECT_EQ(param.inp.of_kernel_file, "WTkernel.txt");
    EXPECT_DOUBLE_EQ(param.inp.of_xwm_kappa, 1.);
    EXPECT_DOUBLE_EQ(param.inp.of_xwm_rho_ref, 1.);
    EXPECT_EQ(param.inp.device, "cpu");
    EXPECT_NEAR(param.inp.force_thr_ev, 0.025711245953622324, 1e-8);
    EXPECT_DOUBLE_EQ(param.globalv.hubbard_u[0], 0);
    EXPECT_EQ(param.inp.l_channel[0], -1);
    EXPECT_EQ(param.inp.mdp.lj_rule, 2);
    EXPECT_FALSE(param.inp.mdp.lj_eshift);
    EXPECT_NEAR(param.inp.mdp.lj_epsilon[0], 0.01032, 1e-7);
    EXPECT_NEAR(param.inp.mdp.lj_rcut[0], 8.5, 1e-7);
    EXPECT_NEAR(param.inp.mdp.lj_sigma[0], 3.405, 1e-7);
    EXPECT_EQ(param.inp.mdp.md_damp, 1);
    EXPECT_EQ(param.inp.mdp.md_dt, 1);
    EXPECT_EQ(param.inp.mdp.out_thermo_freq, 1);
    EXPECT_EQ(param.inp.mdp.md_nraise, 1);
    EXPECT_EQ(param.inp.cal_syns[0], 0);
    EXPECT_EQ(param.inp.cal_syns[1], 8);
    EXPECT_EQ(param.inp.dmax, 0.01);
    EXPECT_EQ(param.inp.mdp.md_nstep, 10);
    EXPECT_EQ(param.inp.mdp.md_pchain, 1);
    EXPECT_EQ(param.inp.mdp.md_pcouple, "xyz");
    EXPECT_DOUBLE_EQ(param.inp.mdp.md_pfirst, -1);
    EXPECT_DOUBLE_EQ(param.inp.mdp.md_pfreq, 0);
    EXPECT_DOUBLE_EQ(param.inp.mdp.md_plast, -1);
    EXPECT_EQ(param.inp.mdp.md_pmode, "iso");
    EXPECT_EQ(param.inp.mdp.md_restart, 0);
    EXPECT_EQ(param.inp.mdp.md_restartfreq, 5);
    EXPECT_FALSE(param.inp.mdp.plumed);
    EXPECT_EQ(param.inp.mdp.plumed_file, "plumed.dat");
    EXPECT_EQ(param.inp.mdp.md_seed, -1);
    EXPECT_EQ(param.inp.mdp.md_prec_level, 0);
    EXPECT_DOUBLE_EQ(param.inp.ref_cell_factor, 1.0);
    EXPECT_EQ(param.inp.mdp.md_tchain, 1);
    EXPECT_DOUBLE_EQ(param.inp.mdp.md_tfirst, -1);
    EXPECT_DOUBLE_EQ(param.inp.mdp.md_tfreq, 0);
    EXPECT_EQ(param.inp.mdp.md_thermostat, "nhc");
    EXPECT_DOUBLE_EQ(param.inp.mdp.md_tlast, -1);
    EXPECT_DOUBLE_EQ(param.inp.mdp.md_tolerance, 100);
    EXPECT_EQ(param.inp.mdp.md_type, "nvt");
    EXPECT_EQ(param.inp.mdp.msst_direction, 2);
    EXPECT_DOUBLE_EQ(param.inp.mdp.msst_qmass, 1);
    EXPECT_DOUBLE_EQ(param.inp.mdp.msst_tscale, 0.01);
    EXPECT_DOUBLE_EQ(param.inp.mdp.msst_vel, 0);
    EXPECT_DOUBLE_EQ(param.inp.mdp.msst_vis, 0);
    EXPECT_EQ(param.inp.mdp.pot_file, "graph.pb");
    EXPECT_DOUBLE_EQ(param.inp.mdp.dp_rescaling, 1.0);
    EXPECT_EQ(param.inp.mdp.dp_fparam.size(), 2);
    EXPECT_EQ(param.inp.mdp.dp_aparam.size(), 2);
    EXPECT_DOUBLE_EQ(param.inp.mdp.dp_fparam[0], 1.0);
    EXPECT_DOUBLE_EQ(param.inp.mdp.dp_fparam[1], 1.1);
    EXPECT_DOUBLE_EQ(param.inp.mdp.dp_aparam[0], 1.0);
    EXPECT_DOUBLE_EQ(param.inp.mdp.dp_aparam[1], 1.2);
    EXPECT_EQ(param.inp.sc_mag_switch, 0);
    EXPECT_TRUE(param.inp.decay_grad_switch);
    EXPECT_DOUBLE_EQ(param.inp.sc_thr, 1e-4);
    EXPECT_EQ(param.inp.nsc, 50);
    EXPECT_EQ(param.inp.nsc_min, 4);
    EXPECT_DOUBLE_EQ(param.inp.alpha_trial, 0.02);
    EXPECT_DOUBLE_EQ(param.inp.sccut, 4.0);
    EXPECT_EQ(param.inp.sc_scf_thr, 1e-3);
    EXPECT_EQ(param.inp.sc_drop_thr, 1e-3);
    EXPECT_EQ(param.inp.lr_nstates, 1);
    // nocc is resolved from ground-state spin populations after SCF (see esolver_lr.cpp),
    // not at INPUT-parse time, so a run with no explicit `nocc` keeps its raw unresolved default here.
    EXPECT_EQ(param.inp.nocc, -1);
    EXPECT_EQ(param.inp.nvirt, 1);
    EXPECT_EQ(param.inp.xc_kernel, "LDA");
    EXPECT_EQ(param.inp.lr_init_xc_kernel[0], "default");
    EXPECT_EQ(param.inp.lr_solver, "dav");
    EXPECT_DOUBLE_EQ(param.inp.lr_thr, 1e-2);
    EXPECT_EQ(param.inp.lr_grad_solver, "cg");
    EXPECT_FALSE(param.inp.lr_unrestricted);
    EXPECT_FALSE(param.inp.out_wfc_lr);
    EXPECT_EQ(param.inp.abs_wavelen_range.size(), 2);
    EXPECT_DOUBLE_EQ(param.inp.abs_wavelen_range[0], 0.0);
    EXPECT_DOUBLE_EQ(param.inp.abs_broadening, 0.01);
    EXPECT_EQ(param.inp.abs_gauge, "velocity");
    EXPECT_EQ(param.inp.bse_tda, "tda");
    EXPECT_EQ(param.inp.bse_spin_types[0], "singlet");
    EXPECT_EQ(param.inp.bse_spin_types[1], "triplet");
    EXPECT_FALSE(param.inp.bse_mem_save);
    EXPECT_TRUE(param.inp.bse_ri_hartree);
    EXPECT_EQ(param.inp.bse_use_fine_kgrid, 0);
    EXPECT_FALSE(param.inp.out_bse_ab);
    EXPECT_EQ(param.inp.bse_continue, 0);
    EXPECT_EQ(param.inp.plot_istate, 0);
    EXPECT_EQ(param.inp.exciton_plot_type, "average");
    EXPECT_EQ(param.inp.exciton_plot_format, "cube");
    ASSERT_EQ(param.inp.exciton_fixed_coordinate.size(), 6);
    for (const double coordinate : param.inp.exciton_fixed_coordinate)
    {
        EXPECT_DOUBLE_EQ(coordinate, 0.0);
    }
    EXPECT_EQ(param.inp.exciton_slice_plane, "ab");
    EXPECT_DOUBLE_EQ(param.inp.exciton_slice_pos, 0.0);
    EXPECT_EQ(param.inp.exciton_slice_npoints, 200);
    EXPECT_EQ(param.inp.exciton_slice_range, (std::vector<int>{-1, 2, -1, 2}));
    EXPECT_EQ(param.inp.rdmft, 0);
    EXPECT_DOUBLE_EQ(param.inp.rdmft_power_alpha, 0.656);
}

TEST_F(InputParaTest, OccMatLegacyAlias)
{
    // init_occ_mat is the current name of the former omc parameter: omc
    // alone must still drive the occupation-matrix initialization, and
    // when both keywords are present the new name takes precedence.
    const char *input_cases[3] = {"INPUT_PARAMETERS\n"
           "stru_file    ./support/STRU\n"
           "omc          2\n",
           "INPUT_PARAMETERS\n"
           "stru_file    ./support/STRU\n"
           "init_occ_mat 1\n",
           "INPUT_PARAMETERS\n"
           "stru_file    ./support/STRU\n"
           "omc          2\n"
           "init_occ_mat 1\n"};
    const int expected[3] = {2, 1, 1};

    for (int icase = 0; icase < 3; ++icase)
    {
        if (GlobalV::MY_RANK == 0)
        {
            std::ofstream aliasfile("./INPUT_occ_mat_alias");
            aliasfile << input_cases[icase];
            aliasfile.close();
        }
        MPI_Barrier(MPI_COMM_WORLD);

        ModuleIO::ReadInput readinput(GlobalV::MY_RANK);
        Parameter param;
        readinput.read_parameters(param, "./INPUT_occ_mat_alias");
        EXPECT_EQ(param.inp.init_occ_mat, expected[icase]);
        if (icase == 0)
        {
            EXPECT_EQ(param.inp.omc, 2);
        }

        MPI_Barrier(MPI_COMM_WORLD);
        if (GlobalV::MY_RANK == 0)
        {
            std::remove("./INPUT_occ_mat_alias");
        }
        MPI_Barrier(MPI_COMM_WORLD);
    }
}

TEST_F(InputParaTest, GgaGradAcceptedRange)
{
    ModuleIO::ReadInput readinput(0);
    bool found = false;
    for (const std::pair<std::string, ModuleIO::Input_Item> &entry : readinput.get_input_lists())
    {
        if (entry.first != "gga_grad")
        {
            continue;
        }
        found = true;
        ModuleIO::Input_Item item(entry.second);
        for (int mode = 0; mode <= 2; ++mode)
        {
            Parameter param;
            item.str_values = {std::to_string(mode)};
            item.read_value(item, param);
            EXPECT_EQ(param.inp.gga_grad, mode);
            EXPECT_TRUE(item.domain.validate_resolved(item.label, {{item.label, item.domain.value(param)}}).empty());
        }
        for (const int mode : {-1, 3})
        {
            Parameter param;
            item.str_values = {std::to_string(mode)};
            item.read_value(item, param);
            EXPECT_FALSE(item.domain.validate_resolved(item.label, {{item.label, item.domain.value(param)}}).empty());
        }
    }
    EXPECT_TRUE(found);
}

TEST_F(InputParaTest, TypedTDFieldLists)
{
    ModuleIO::ReadInput readinput(GlobalV::MY_RANK);
    readinput.check_ntype_flag = false;
    Parameter param;
    readinput.read_parameters(param, "./support/INPUT.td_field_mixed");

    EXPECT_EQ(param.inp.relax_method, "cg_trad");
    EXPECT_FALSE(param.inp.uses_simultaneous_relaxation());

    EXPECT_THAT(param.inp.td_ttype, testing::ElementsAre(4, 0, 1, 2, 3, 0, 4, 1, 2, 3));
    EXPECT_THAT(param.inp.td_vext_dire, testing::ElementsAre(1, 2, 3, 1, 2, 3, 1, 2, 3, 1));
    EXPECT_THAT(
        param.inp.td_efield_amp,
        testing::ElementsAre(0.05, 0.04, 0.025, 0.015, 0.01, -0.03, -0.04, -0.02, -0.018, -0.012));
    EXPECT_THAT(param.inp.td_gauss_freq, testing::ElementsAre(0.7, -1.1));
    EXPECT_THAT(param.inp.td_trape_t1, testing::ElementsAre(1.0, 2.0));
    EXPECT_THAT(param.inp.td_trigo_freq1, testing::ElementsAre(0.9, -1.4));
    EXPECT_THAT(param.inp.td_heavi_t0, testing::ElementsAre(3.0, 5.0));
    EXPECT_THAT(param.inp.td_supsine_freq, testing::ElementsAre(0.7, -1.0));
    EXPECT_THAT(param.inp.td_supsine_tstart, testing::ElementsAre(0, 2));
    EXPECT_THAT(param.inp.td_supsine_tend, testing::ElementsAre(5, 6));
}

namespace
{

Input_para dipole_input()
{
    Input_para input;
    input.esolver_type = "tddft";
    input.exx_separate_loop = false;
    input.basis_type = "lcao";
    input.calculation = "md";
    input.mdp.md_nstep = 1;
    input.symmetry = "-1";
    input.td_stype = 3;
    input.td_dipole_moment = {-0.25};
    input.td_dipole_position = {10.0, 11.0, 12.0};
    input.td_dipole_width = {0.5};
    return input;
}

TEST(PeriodicDipoleInput, ValidAndLegacy)
{
    Input_para dipole = dipole_input();
    dipole.basis_type = "pw";
    EXPECT_NO_FATAL_FAILURE(ModuleIO::check_td_efield_parameters(dipole));
    dipole.basis_type = "lcao";
    EXPECT_NO_FATAL_FAILURE(ModuleIO::check_td_efield_parameters(dipole));
    const Input_para legacy;
    EXPECT_NO_FATAL_FAILURE(ModuleIO::check_td_efield_parameters(legacy));
}

TEST(PeriodicDipoleInput, RejectUnsupportedAndMalformedInputs)
{
    const std::vector<std::function<void(Input_para &)>> changes = {[](Input_para &input) { input.td_ttype = {0, 0}; },
        [](Input_para &input) { input.td_dipole_moment.clear(); }, [](Input_para &input) { input.td_stype = 0; },
        [](Input_para &input) { input.td_dipole_position.pop_back(); }, [](Input_para &input)
        { input.td_dipole_width.clear(); }, [](Input_para &input) { input.td_dipole_width[0] = 0.0; },
        [](Input_para &input) { input.td_dipole_width[0] = -1.0; },
        [](Input_para &input) { input.td_dipole_position[0] = std::numeric_limits<double>::infinity(); },
        [](Input_para &input) { input.td_stype = 1; }, [](Input_para &input) { input.td_stype = 2; }};
    for (std::size_t i = 0; i < changes.size(); ++i)
    {
        Input_para input = dipole_input();
        changes[i](input);
        EXPECT_EXIT(ModuleIO::check_td_efield_parameters(input), testing::ExitedWithCode(1), "") << "case " << i;
    }

    const ModuleIO::ReadInput reader(0);
    const std::vector<std::string> setup_labels = {"init_vecpot", "esolver_type"};
    const std::vector<std::function<void(Input_para &)>> setup_changes = {[](Input_para &input)
        { input.init_vecpot = true; }, [](Input_para &input) { input.basis_type = "unsupported"; }};
    for (std::size_t i = 0; i < setup_changes.size(); ++i)
    {
        const ModuleIO::InputDomain *domain = nullptr;
        for (const std::pair<std::string, ModuleIO::Input_Item> &entry : reader.get_input_lists())
        {
            if (entry.first == setup_labels[i])
            {
                domain = &entry.second.domain;
            }
        }
        ASSERT_NE(domain, nullptr);
        Input_para input = dipole_input();
        setup_changes[i](input);
        const ModuleIO::InputValues values = {{"td_stype", ModuleIO::InputValue(input.td_stype)},
            {"basis_type", ModuleIO::InputValue(input.basis_type)},
            {"esolver_type", ModuleIO::InputValue(input.esolver_type)},
            {"exx_separate_loop", ModuleIO::InputValue(input.exx_separate_loop)},
            {"init_vecpot", ModuleIO::InputValue(input.init_vecpot)},
            {"calculation", ModuleIO::InputValue(input.calculation)}};
        const std::string expected = setup_labels[i] == "esolver_type"
                                         ? "Requires calculation==md and basis_type in [pw, lcao]."
                                         : "Requires esolver_type==tddft and td_stype in [1, 2].";
        const std::string diagnostic = domain->validate_requirements(setup_labels[i], values);
        EXPECT_THAT(diagnostic, testing::HasSubstr(expected)) << "case " << i;
    }
}

} // namespace

TEST_F(InputParaTest, TDFieldStructureErrors)
{
    struct InvalidCase
    {
        const char *name;
        std::function<void(Input_para &)> mutate;
    };

    const std::vector<InvalidCase> cases = {{"missing", [](Input_para &input) { input.td_efield_amp.clear(); }},
        {"extra", [](Input_para &input) { input.td_gauss_freq.push_back(1.0); }},
        {"field count", [](Input_para &input) { input.td_ttype.push_back(0); }}};

    for (const InvalidCase &invalid_case : cases)
    {
        Input_para input;
        input.td_vext = true;
        invalid_case.mutate(input);
        EXPECT_EXIT(ModuleIO::check_td_efield_parameters(input), testing::ExitedWithCode(1), "") << invalid_case.name;
    }
}

TEST_F(InputParaTest, ParaReadPlumed)
{
    ModuleIO::ReadInput readinput(0);
    readinput.check_ntype_flag = false;
    Parameter param;
    readinput.read_parameters(param, "./support/INPUT.plumed");
    EXPECT_TRUE(param.inp.mdp.plumed);
    EXPECT_EQ(param.inp.mdp.plumed_file, "my_plumed.dat");
}

TEST_F(InputParaTest, DiagoProc)
{
    const MPICommGroup world(MPI_COMM_WORLD);
    const int rank = world.grank;
    const int nproc = world.gsize;

    ModuleIO::ReadInput readinput(rank);
    readinput.check_ntype_flag = false;
    Parameter full_param;
    full_param.set_pal_param(rank, nproc, 1);
    readinput.read_parameters(full_param, "./support/INPUT.diago_proc_full");
    EXPECT_EQ(full_param.inp.diago_proc, nproc);

    if (nproc == 4)
    {
        ModuleIO::ReadInput subset_readinput(rank);
        subset_readinput.check_ntype_flag = false;
        Parameter subset_param;
        subset_param.set_pal_param(rank, nproc, 1);
        subset_readinput.read_parameters(subset_param, "./support/INPUT.diago_proc_subset");
        EXPECT_EQ(subset_param.inp.diago_proc, 2);
    }
}

// comment out this part of tests, since Parameter is in another directory now, mohan 2025-05-18
// besides, the following tests will cause strange error in MPI_Finalize()
// I tried the following modification, it worked well in my own environment, but not in the Github test, Xinyuan
// 2025-05-25
/*
TEST_F(InputParaTest, Check)
{
    if (GlobalV::MY_RANK == 0)
    {
        std::ofstream emptyfile("./empty_INPUT");
        emptyfile << "INPUT_PARAMETERS                \n";
        emptyfile << "stru_file    ./support/STRU     \n";
        emptyfile.close();
    }
    MPI_Barrier(MPI_COMM_WORLD);

    bool original_check_mode = ModuleIO::ReadInput::check_mode;
    ModuleIO::ReadInput::check_mode = true;
    ModuleIO::ReadInput readinput(GlobalV::MY_RANK);

    Parameter param;
    testing::internal::CaptureStdout();
    try {
        readinput.read_parameters(param, "./empty_INPUT");

        // if exit normally with exit(0)
        std::string output = testing::internal::GetCapturedStdout();
        EXPECT_THAT(output, testing::HasSubstr("INPUT parameters have been successfully checked!"));

    } catch (const std::exception& e) {
        // if exit with error, then the test is failed
        std::cerr << "Rank " << GlobalV::MY_RANK << " error: " << e.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
    } catch (...) {
        // if exit with unknown error, then the test is failed
        std::cerr << "Rank " << GlobalV::MY_RANK << " unknown error." << std::endl;
        MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
    }
    // Note : the EXPECT_EXIT is not working with MPI, so we use try-catch to test the exit
    // EXPECT_EXIT(readinput.read_parameters(param, "./empty_INPUT"), ::testing::ExitedWithCode(0), "");
    // std::string output = testing::internal::GetCapturedStdout();
    // EXPECT_THAT(output, testing::HasSubstr("INPUT parameters have been successfully checked!"));
    MPI_Barrier(MPI_COMM_WORLD);
    if (GlobalV::MY_RANK == 0)
    {
        EXPECT_TRUE(std::remove("./empty_INPUT") == 0);
    }
    ModuleIO::ReadInput::check_mode = original_check_mode;
}
*/

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    testing::InitGoogleTest(&argc, argv);

    MPI_Comm_size(MPI_COMM_WORLD, &GlobalV::NPROC);
    MPI_Comm_rank(MPI_COMM_WORLD, &GlobalV::MY_RANK);

    int result = RUN_ALL_TESTS();
    MPI_Finalize();
    return result;
}

TEST_F(InputParaTest, ExternalLRKernelRejectsForces)
{
    ModuleIO::ReadInput readinput(0);
    std::map<std::string, ModuleIO::Input_Item> lists;
    for (const std::pair<std::string, ModuleIO::Input_Item> &entry : readinput.get_input_lists())
    {
        lists.emplace(entry.first, entry.second);
    }
    const ModuleIO::Input_Item item = lists.at("lr_init_xc_kernel");
    const auto set = [&lists](Parameter &param, const std::string &key, const std::vector<std::string> &values)
    {
        ModuleIO::Input_Item input = lists.at(key);
        input.str_values = values;
        input.read_value(input, param);
    };
    Parameter param;
    set(param, "esolver_type", {"ks-lr"});
    set(param, "lr_init_xc_kernel", {"file", "kernel.cube"});
    set(param, "calculation", {"scf"});
    set(param, "cal_force", {"0"});
    item.check_value(item, param);
    set(param, "cal_force", {"1"});
    EXPECT_EXIT(item.check_value(item, param), testing::ExitedWithCode(1), "");
    set(param, "cal_force", {"0"});
    set(param, "calculation", {"relax"});
    EXPECT_EXIT(item.check_value(item, param), testing::ExitedWithCode(1), "");
    Parameter charge;
    set(charge, "esolver_type", {"ks-lr"});
    set(charge, "calculation", {"relax"});
    set(charge, "lr_init_xc_kernel", {"from_charge_file", "rho.cube"});
    EXPECT_EXIT(item.check_value(item, charge), testing::ExitedWithCode(1), "");
}

TEST_F(InputParaTest, RemovedElpaZSolverIsRejected)
{
    ModuleIO::ReadInput readinput(0);
    std::map<std::string, ModuleIO::Input_Item> lists;
    for (const std::pair<std::string, ModuleIO::Input_Item> &entry : readinput.get_input_lists())
    {
        lists.emplace(entry.first, entry.second);
    }
    ModuleIO::Input_Item item = lists.at("lr_grad_solver");
    Parameter param;
    for (const char *const &solver : {"cg", "lapack"})
    {
        item.str_values = {solver};
        item.read_value(item, param);
        item.check_value(item, param);
    }
#ifdef __MPI
    for (const char *const &solver : {"scalapack", "scalapack_chol"})
    {
        item.str_values = {solver};
        item.read_value(item, param);
        item.check_value(item, param);
    }
#endif
    item.str_values = {"elpa"};
    item.read_value(item, param);
    EXPECT_EXIT(item.check_value(item, param), testing::ExitedWithCode(1), "");
}

TEST_F(InputParaTest, OutDosNpy)
{
    ModuleIO::ReadInput reader(0);
    const std::vector<std::pair<std::string, ModuleIO::Input_Item>> &entries = reader.get_input_lists();
    std::map<std::string, ModuleIO::Input_Item> items(entries.begin(), entries.end());
    Parameter param;
    std::function<void(const std::string &, const std::string &)> set =
        [&](const std::string &key, const std::string &value)
    {
        ModuleIO::Input_Item &item = items.at(key);
        item.str_values = {value};
        item.read_value(item, param);
    };
    const ModuleIO::Input_Item &output = items.at("out_dos");
    EXPECT_EQ(param.inp.out_dos[0], 0);

    set("basis_type", "lcao");
    set("out_dos", "2");
    ASSERT_EQ(param.inp.out_dos[0], 2);
    for (const char *calculation : {"scf", "nscf"})
    {
        set("calculation", calculation);
        output.check_value(output, param);
    }
    set("calculation", "md");
    EXPECT_EXIT(output.check_value(output, param), testing::ExitedWithCode(1), "");
    set("calculation", "scf");
    set("esolver_type", "lr");
    EXPECT_EXIT(output.check_value(output, param), testing::ExitedWithCode(1), "");
    set("esolver_type", "ksdft");
    set("basis_type", "pw");
    EXPECT_EXIT(output.check_value(output, param), testing::ExitedWithCode(1), "");
    set("out_dos", "1");
    output.check_value(output, param);
}

TEST_F(InputParaTest, OpticalGaugeCanDisableSpectrum)
{
    ModuleIO::ReadInput readinput(0);
    std::map<std::string, ModuleIO::Input_Item> lists;
    for (const std::pair<std::string, ModuleIO::Input_Item> &entry : readinput.get_input_lists())
    {
        lists.emplace(entry.first, entry.second);
    }
    ModuleIO::Input_Item item = lists.at("abs_gauge");
    Parameter param;
    for (const char *const &gauge : {"velocity", "length", "none"})
    {
        item.str_values = {gauge};
        item.read_value(item, param);
        item.check_value(item, param);
        EXPECT_EQ(param.inp.abs_gauge, gauge);
    }
    const auto error = item.domain.validate_explicit(item.label, {"invalid"});
    EXPECT_FALSE(error.empty());
}

TEST_F(InputParaTest, OpticalGaugeDefaultsToCommutatorForGroundStateExactExchange)
{
    ModuleIO::ReadInput reader(0);
    const auto& list = reader.get_input_lists();
    const std::map<std::string, ModuleIO::Input_Item> items(list.begin(), list.end());
    auto item = items.at("abs_gauge");
    const auto set = [&items](Parameter& parameter, const std::string& label, const std::string& value) {
        auto option = items.at(label);
        option.str_values = {value};
        option.read_value(option, parameter);
    };
    for (const std::string functional : {"HSE", "cam_pbeh", "hf", "pbe0", "wp22"})
    {
        Parameter parameter;
        set(parameter, "basis_type", "lcao");
        set(parameter, "esolver_type", "ks-lr");
        set(parameter, "dft_functional", functional);
        set(parameter, "xc_kernel", "rpa");
        item.reset_value(item, parameter);
        EXPECT_EQ(parameter.inp.abs_gauge, "velocity_comm") << functional;
        item.check_value(item, parameter);
    }

    Parameter parameter;
    set(parameter, "basis_type", "lcao");
    set(parameter, "esolver_type", "ks-lr");
    set(parameter, "dft_functional", "pbe");
    set(parameter, "xc_kernel", "hse");
    item.reset_value(item, parameter);
    EXPECT_EQ(parameter.inp.abs_gauge, "velocity");

    set(parameter, "dft_functional", "hse");
    set(parameter, "xc_kernel", "hse");
    set(parameter, "gamma_only", "1");
    item.reset_value(item, parameter);
    EXPECT_EQ(parameter.inp.abs_gauge, "velocity");

    set(parameter, "gamma_only", "0");
    set(parameter, "esolver_type", "lr");
    set(parameter, "xc_kernel", "bse");
    item.reset_value(item, parameter);
    EXPECT_EQ(parameter.inp.abs_gauge, "velocity");

    set(parameter, "esolver_type", "ks-lr");
    set(parameter, "dft_functional", "hse");
    set(parameter, "xc_kernel", "hse");
    for (const std::string gauge : {"velocity", "velocity_comm", "length", "none"})
    {
        item.str_values = {gauge};
        item.read_value(item, parameter);
        item.reset_value(item, parameter);
        EXPECT_EQ(parameter.inp.abs_gauge, gauge);
        item.check_value(item, parameter);
    }
}

TEST_F(InputParaTest, OpticalGaugeSkipsCsrChecksForRiHartreeBenchmark)
{
    ModuleIO::ReadInput reader(0);
    const std::vector<std::pair<std::string, ModuleIO::Input_Item>>& list = reader.get_input_lists();
    const std::map<std::string, ModuleIO::Input_Item> items(list.begin(), list.end());
    const std::map<std::string, std::string> values{
        {"basis_type", "lcao"},
        {"esolver_type", "lr"},
        {"gamma_only", "0"},
        {"dft_functional", "hse"},
        {"xc_kernel", "rpa"},
        {"ri_hartree_benchmark", "abacus"},
    };
    Parameter parameter;
    for (const std::pair<const std::string, std::string>& value : values)
    {
        ModuleIO::Input_Item option = items.at(value.first);
        option.str_values = {value.second};
        option.read_value(option, parameter);
    }
    const std::string overlap_file = parameter.globalv.global_readin_dir + "sr_nao.csr";
    const std::string hamiltonian_file = parameter.globalv.global_readin_dir + "hrs1_nao.csr";
    ASSERT_FALSE(std::ifstream(overlap_file).good());
    ASSERT_FALSE(std::ifstream(hamiltonian_file).good());

    ModuleIO::Input_Item gauge = items.at("abs_gauge");
    gauge.reset_value(gauge, parameter);
    EXPECT_EQ(parameter.inp.abs_gauge, "velocity");
    gauge.check_value(gauge, parameter);

    gauge.str_values = {"velocity_comm"};
    gauge.read_value(gauge, parameter);
    gauge.reset_value(gauge, parameter);
    EXPECT_EQ(parameter.inp.abs_gauge, "velocity_comm");
    gauge.check_value(gauge, parameter);
}

TEST_F(InputParaTest, ScalarLrSpinSelection)
{
    ModuleIO::ReadInput reader(0);
    const auto &list = reader.get_input_lists();
    const std::map<std::string, ModuleIO::Input_Item> items(list.begin(), list.end());
    Parameter parameter;
    EXPECT_EQ(parameter.inp.lr_target_spin, "singlet");
    auto item = items.at("lr_target_spin");
    for (const std::string spin : {"singlet", "triplet"})
    {
        item.str_values = {spin};
        item.read_value(item, parameter);
        EXPECT_EQ(parameter.inp.lr_target_spin, spin);
        EXPECT_NO_THROW(item.check_value(item, parameter));
    }
    for (const std::string spin : {"updown", "invalid"})
    {
        item.str_values = {spin};
        item.read_value(item, parameter);
        EXPECT_EXIT(item.check_value(item, parameter), testing::ExitedWithCode(1), "");
    }
}
