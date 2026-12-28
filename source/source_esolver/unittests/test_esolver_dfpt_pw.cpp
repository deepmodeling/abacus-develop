#include "source_esolver/esolver_dfpt_pw.h"

#include "source_cell/unitcell.h"
#include "source_io/module_parameter/input_parameter.h"

#include <gtest/gtest.h>

namespace
{
class DfptGroundState : public ModuleESolver::ESolver_DFPT_PW
{
  public:
    double next_diag_thr(const Input_para &scf_params, const double prev_drho)
    {
        inp_ = &scf_params;
        diag_ethr = scf_params.pw_diag_thr;
        drho = prev_drho;
        UnitCell cell;
        const int ionic_step = 0;
        const int second_iter = 2;
        ESolver_KS::iter_init(cell, ionic_step, second_iter);
        return diag_ethr;
    }
};

TEST(DfptGroundState, AdaptiveDiag)
{
    Input_para scf_params;
    scf_params.esolver_type = "dfpt";
    scf_params.basis_type = "pw";
    scf_params.nelec = 8.0;
    scf_params.pw_diag_thr = 1.0e-2;
    const double prev_drho = 8.0e-4;
    DfptGroundState ground_state;
    const double diag_thr = ground_state.next_diag_thr(scf_params, prev_drho);
    EXPECT_DOUBLE_EQ(1.0e-5, diag_thr);
    EXPECT_EQ("dfpt", scf_params.esolver_type);
}
} // namespace
