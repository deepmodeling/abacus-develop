# Call after AddTest in the test's directory so the direct run and its MPI
# variants share one executable and working directory.
function(pw_mpi_tests target rank_env)
  foreach(np IN ITEMS 1 2 4)
    set(entry ${target})
    if(np GREATER 1)
      if(NOT MPIEXEC_EXECUTABLE)
        message(WARNING "No MPI launcher for ${target} with ${np} ranks")
        continue()
      endif()
      set(entry ${target}_mpi_${np})
      add_test(
        NAME ${entry}
        COMMAND
          ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${np}
          ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${target}> ${MPIEXEC_POSTFLAGS})
    endif()
    set_tests_properties(${entry} PROPERTIES PROCESSORS ${np})
    set_property(
      TEST ${entry}
      APPEND
      PROPERTY ENVIRONMENT "${rank_env}=${np}" "OMP_NUM_THREADS=1"
               "OPENBLAS_NUM_THREADS=1" "MKL_NUM_THREADS=1")
  endforeach()
endfunction()

add_subdirectory(module_proj)
add_subdirectory(module_pwdft)
add_subdirectory(module_ofdft)
add_subdirectory(module_stodft)
add_subdirectory(module_dfpt)
add_subdirectory(module_rt)
