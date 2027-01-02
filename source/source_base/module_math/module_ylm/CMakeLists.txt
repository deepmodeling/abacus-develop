target_sources(base PRIVATE ylm.cpp ylm_batch.cpp)

if(BUILD_TESTING)
  add_subdirectory(unittests)
endif()
