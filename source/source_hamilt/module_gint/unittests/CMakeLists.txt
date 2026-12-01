addtest(
  TARGET MODULE_LCAO_gint_big_grid
  LIBS parameter base device
  SOURCES test_big_grid.cpp ../big_grid.cpp ../biggrid_info.cpp
          ../localcell_info.cpp ../unitcell_info.cpp)
