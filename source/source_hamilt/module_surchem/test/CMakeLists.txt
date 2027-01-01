abacus_disable_feature_definitions(__LCAO)
abacus_disable_feature_definitions(__LIBXC)
abacus_copy_test_files(support)

list(APPEND depend_files)

addtest(
  TARGET MODULE_HAMILT_surchem_cal_epsilon
  LIBS parameter planewave device base
  SOURCES cal_epsilon_test.cpp ../cal_epsilon.cpp ../surchem.cpp)

addtest(
  TARGET MODULE_HAMILT_surchem_cal_pseudo
  LIBS parameter planewave device base psi
  SOURCES cal_pseudo_test.cpp ../cal_pseudo.cpp ../surchem.cpp
          ../cal_epsilon.cpp ../../../source_cell/stru_fac.cpp)

addtest(
  TARGET MODULE_HAMILT_surchem_cal_totn
  LIBS parameter planewave device base
  SOURCES cal_totn_test.cpp ../cal_totn.cpp ../surchem.cpp)

addtest(
  TARGET MODULE_HAMILT_surchem_cal_vcav
  LIBS parameter planewave device base container
  SOURCES cal_vcav_test.cpp
          ../cal_vcav.cpp
          ../surchem.cpp
          ../../module_xc/xc_grad.cpp
          ../../module_xc/xc_grad_prepare.cpp
          ../../module_xc/xc_grad_kernel.cpp
          ../../module_xc/xc_grad_assemble.cpp
          ../../module_xc/xc_grad_wfc.cpp
          ../../module_xc/xc_grad_utils.cpp
          ../../module_xc/xc_functional.cpp
          ../../module_xc/xc_functional_ncgga_sf.cpp
          ../../module_xc/xc_ncgga_radial.cpp
          ../../module_xc/xc_lda_wrap.cpp
          ../../module_xc/xc_gga_wrap.cpp
          ../../module_xc/libxc_setup.cpp
          ../../module_xc/libxc_pot.cpp
          ../../module_xc/libxc_lda_wrap.cpp
          ../../module_xc/libxc_gga_wrap.cpp
          ../../module_xc/libxc_mgga_wrap.cpp
          ../../module_xc/xc_gga_corr.cpp
          ../../module_xc/xc_lda_corr.cpp
          ../../module_xc/xc_gga_exch.cpp
          ../../module_xc/xc_lda_exch.cpp
          ../../module_xc/xc_hcth.cpp
          ../../module_vdw/nonlocal_xc.cpp
          ../../module_vdw/rvv10_kernel.cpp
          ../../module_vdw/rvv10_table.cpp
          ../../module_vdw/rvv10_half_sphere.cpp)

addtest(
  TARGET MODULE_HAMILT_surchem_cal_vel
  LIBS parameter planewave device base container
  SOURCES cal_vel_test.cpp
          ../cal_vel.cpp
          ../surchem.cpp
          ../cal_epsilon.cpp
          ../minimize_cg.cpp
          ../../module_xc/xc_grad.cpp
          ../../module_xc/xc_grad_prepare.cpp
          ../../module_xc/xc_grad_kernel.cpp
          ../../module_xc/xc_grad_assemble.cpp
          ../../module_xc/xc_grad_wfc.cpp
          ../../module_xc/xc_grad_utils.cpp
          ../../module_xc/xc_functional.cpp
          ../../module_xc/xc_functional_ncgga_sf.cpp
          ../../module_xc/xc_ncgga_radial.cpp
          ../../module_xc/xc_lda_wrap.cpp
          ../../module_xc/xc_gga_wrap.cpp
          ../../module_xc/libxc_setup.cpp
          ../../module_xc/libxc_pot.cpp
          ../../module_xc/libxc_lda_wrap.cpp
          ../../module_xc/libxc_gga_wrap.cpp
          ../../module_xc/libxc_mgga_wrap.cpp
          ../../module_xc/xc_gga_corr.cpp
          ../../module_xc/xc_lda_corr.cpp
          ../../module_xc/xc_gga_exch.cpp
          ../../module_xc/xc_lda_exch.cpp
          ../../module_xc/xc_hcth.cpp
          ../../module_vdw/nonlocal_xc.cpp
          ../../module_vdw/rvv10_kernel.cpp
          ../../module_vdw/rvv10_table.cpp
          ../../module_vdw/rvv10_half_sphere.cpp)
