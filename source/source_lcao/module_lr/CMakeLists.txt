if(ENABLE_LCAO)
  add_subdirectory(utils)
  add_subdirectory(ao_to_mo_transformer)
  add_subdirectory(dm_trans)
  add_subdirectory(ri_benchmark)
  if(BUILD_TESTING)
    add_subdirectory(unittests)
  endif()

  list(
    APPEND
    objects
    utils/lr_util.cpp
    utils/lr_sparse.cpp
    utils/lr_io.cpp
    utils/exciton_plotter.cpp
    ao_to_mo_transformer/ao_to_mo_parallel.cpp
    ao_to_mo_transformer/ao_to_mo_serial.cpp
    ao_to_mo_transformer/cvcx_par.cpp
    ao_to_mo_transformer/cvcx_serial.cpp
    dm_trans/dm_trans_parallel.cpp
    dm_trans/dm_trans_serial.cpp
    operator_casida/operator_lr_hxc.cpp
    operator_casida/operator_lr_exx.cpp
    potentials/pot_hxc_lrtd.cpp
    potentials/lr_gs_pot.cpp
    potentials/pot_grad_xc.cpp
    kernel_pots.cpp
    lr_dim.cpp
    lr_gs.cpp
    lr_dm.cpp
    lr_relax.cpp
    lr_mpl.cpp
    lr_zeq.cpp
    lr_sforce.cpp
    lr_core.cpp
    init_helpers.cpp
    hsolver_lrtd.cpp
    lr_davidson.cpp
    zeq_solver.cpp
    zeq_cg.cpp
    hamilt_ulr.cpp
    lr_density.cpp
    utils/spectrum_mo.cpp
    utils/spectrum_out.cpp
    dm_trans/dm_diff_ser.cpp
    dm_trans/dm_diff_par.cpp
    lr_spectrum.cpp
    lr_spectrum_velocity.cpp
    hamilt_casida.cpp
    potentials/xc_kernel.cpp
    potentials/xc_kxc.cpp
    gradient_output.cpp
    window_response.cpp
    window_response_math.cpp
    lr_grad_cs.cpp
    lr_grad_os.cpp
    lr_force.cpp
    exx_proj.cpp
    lr_force_aux.cpp
    grad_degen.cpp
    state_group.cpp
    state_track.cpp
    state_ovlp.cpp
    grad_jt.cpp
    cal_edm.cpp
    zeqlin_solv.cpp)

  # The RI k-point list reader requires LibRI headers.
  if(ENABLE_LIBRI)
    list(APPEND objects utils/lr_io_krlist.cpp)
  endif()

  add_library(lr OBJECT ${objects})

endif()
