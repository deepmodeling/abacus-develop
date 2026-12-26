add_subdirectory(module_rt)
add_subdirectory(module_deepks)
add_subdirectory(module_dftu)
add_subdirectory(module_deltaspin)
add_subdirectory(module_op)

if(ENABLE_LCAO AND ENABLE_LIBRI)
  add_subdirectory(module_bse)
endif()

if(ENABLE_LCAO)
  add_subdirectory(module_operator_lcao)
  list(
    APPEND
    objects
    hamilt_lcao.cpp
    hamilt_lcao_factory.cpp
    module_operator_lcao/operator_lcao.cpp
    module_operator_lcao/veff_lcao.cpp
    module_operator_lcao/veff_dh.cpp
    module_operator_lcao/meta_lcao.cpp
    module_operator_lcao/deepks_lcao.cpp
    module_operator_lcao/op_exx_lcao.cpp
    module_operator_lcao/overlap.cpp
    module_operator_lcao/ovlp_block.cpp
    module_operator_lcao/overlap_fs.cpp
    module_operator_lcao/ekinetic.cpp
    module_operator_lcao/ekinetic_fs.cpp
    module_operator_lcao/ekinetic_dh.cpp
    module_operator_lcao/nonlocal.cpp
    module_operator_lcao/tb09_augmentation.cpp
    module_operator_lcao/tb09_augmentation_mixing.cpp
    module_operator_lcao/tb09_radial_data.cpp
    module_operator_lcao/tb09_sphere.cpp
    module_operator_lcao/tb09_spin_sphere_correction.cpp
    module_operator_lcao/tb09_spin_projectors.cpp
    module_operator_lcao/nonlocal_dh.cpp
    module_operator_lcao/nonlocal_fs.cpp
    module_operator_lcao/td_ekinetic_lcao.cpp
    module_operator_lcao/td_nonlocal_lcao.cpp
    module_operator_lcao/td_pot_hybrid.cpp
    module_operator_lcao/td_pot_hybrid_fs.cpp
    module_operator_lcao/dspin_lcao.cpp
    module_operator_lcao/dspin_fs.cpp
    module_operator_lcao/operator_fs_utils.cpp
    setup_dftu_lcao.cpp
    pulay_fs_center2.cpp
    force_stress_lcao.cpp
    force_stress_assemble.cpp
    force_stress_terms.cpp
    stress_tools.cpp
    edm.cpp
    spar_dh.cpp
    spar_exx.cpp
    spar_hsr.cpp
    spar_st.cpp
    lcao_set.cpp
    lcao_set_fs.cpp
    lcao_set_st.cpp
    lcao_nl_mu.cpp
    lcao_set_zero.cpp
    lcao_allocate.cpp
    lcao_set_mat2d.cpp
    lcao_init_basis.cpp
    lcao_memory_check.cpp
    setup_nonlocal.cpp
    setup_exx.cpp
    setup_deepks.cpp
    allocate_dm.cpp
    rho_tau_lcao.cpp
    center2orb.cpp
    center2orb_orb11.cpp
    center2orb_orb21.cpp
    center2orb_orb22.cpp)

  add_library(hamilt_lcao OBJECT ${objects})

  if(ENABLE_COVERAGE)
    add_coverage(hamilt_lcao)
  endif()

  if(BUILD_TESTING)
    add_subdirectory(test)
    add_subdirectory(unittests)
  endif()

endif()
