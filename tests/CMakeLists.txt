add_subdirectory(integrate)
add_subdirectory(tests_pw_ksdft)
add_subdirectory(tests_pw_dfpt)
add_subdirectory(tests_basic_nao_gamma)
add_subdirectory(tests_basic_nao_multik)
add_subdirectory(04_FF)
add_subdirectory(05_rtTDDFT)
add_subdirectory(tests_pw_sdft)
# The OFDFT cases belong to the PW-only build with LibXC (CI: abacus_pw_para).
# Registering them in every BUILD_TESTING build would make unrelated
# executables re-run the same suite with a binary it was not written for.
if(NOT ENABLE_LCAO AND ENABLE_LIBXC)
  add_subdirectory(tests_pw_ofdft)
endif()
add_subdirectory(08_RI)
add_subdirectory(10_others)

if(ENABLE_MLALGO)
  add_subdirectory(09_DeePKS)
endif()
