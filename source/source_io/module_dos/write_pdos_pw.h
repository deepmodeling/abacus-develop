#ifndef WRITE_PDOS_PW_H
#define WRITE_PDOS_PW_H

#include "write_dos.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_estate/fp_energy.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_io/module_parameter/system_parameter.h"
#include "source_psi/psi.h"

namespace ModuleIO
{
/// Direct NAO projections for collinear norm-conserving PW wavefunctions.
void write_pdos_pw(const UnitCell& cell,
                   const psi::Psi<std::complex<double>>& wavefunctions,
                   const ModulePW::PW_Basis_K& basis,
                   const K_Vectors& kv,
                   const ModuleBase::matrix& eigenvalues,
                   const elecstate::Efermi& fermi,
                   const Input_para& input,
                   const System_para& system,
                   const DosOutput& output,
                   int istep,
                   std::ofstream& log);
} // namespace ModuleIO
#endif
