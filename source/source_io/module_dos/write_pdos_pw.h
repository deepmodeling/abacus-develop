#ifndef WRITE_PDOS_PW_H
#define WRITE_PDOS_PW_H

#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_estate/fp_energy.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_io/module_parameter/system_parameter.h"
#include "source_psi/psi.h"

namespace ModuleIO
{
/// Collinear norm-conserving PW PDOS, using an independent NAO subspace.
void write_pdos_pw(const UnitCell& cell,
                   const psi::Psi<std::complex<double>>& wavefunctions,
                   const ModulePW::PW_Basis_K& basis,
                   const K_Vectors& kv,
                   const ModuleBase::matrix& eigenvalues,
                   const ModuleBase::matrix& occupations,
                   const elecstate::Efermi& fermi,
                   const Input_para& input,
                   const System_para& system,
                   std::ofstream& log);
} // namespace ModuleIO
#endif
