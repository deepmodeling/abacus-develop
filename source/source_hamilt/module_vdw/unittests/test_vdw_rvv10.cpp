// make_vdw with vdw_method rvv10.
#include "source_cell/unitcell.h"
#include "source_hamilt/module_vdw/vdw.h"
#include "source_io/module_parameter/input_parameter.h"

#include "gtest/gtest.h"

// rVV10 is part of the XC functional (nonlocal_xc.cpp), so make_vdw returns no pairwise correction
TEST(vdwRvv10Test, MakeVdwHasNoPairwiseTerm)
{
    UnitCell ucell;
    Input_para input;
    input.vdw_method = "rvv10";
    EXPECT_TRUE(vdw::make_vdw(ucell, input) == nullptr);
}
