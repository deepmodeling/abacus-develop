#ifndef SETUP_DFTU_PW_H
#define SETUP_DFTU_PW_H

#include "source_base/matrix.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/chg_mix.h"

struct Input_para;
class Plus_U_Base; // mohan add 2025-11-06

namespace DFTU_BASE
{

/// Shared projection policy for preparation and occupation evaluation.
bool should_project_occ_pw(int iter, int istep, int init_occ_mat);

/// Initialize history and save the input only when this iteration will project.
void prepare_mixing_dftu_pw(int iter, int istep, const UnitCell &ucell,
                           Plus_U_Base &dftu, Charge_Mixing &chgmix);

void iter_init_dftu_pw(
    const int iter,
    const int istep,
    Plus_U_Base &dftu, // mohan add 2025-11-06
    const void *psi,
    const ModuleBase::matrix &wg,
    const UnitCell &ucell,
    Charge_Mixing *p_chgmix,
    const int dft_plus_u,
    const int *isk,
    const int nspin,
    const int kpar);

}

#endif
