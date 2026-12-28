#ifndef STO_WFC_OUTPUT_H
#define STO_WFC_OUTPUT_H

#include "source_basis/module_pw/pw_basis_k.h"
#include "source_io/module_output/output_context.h"
#include "source_io/module_parameter/input_parameter.h"
#include "sto_wf.h"

namespace ModuleIO
{
// Dump the wavefunctions of an SDFT/MDFT run once per selected ionic step.
// KS orbitals keep the plain KSDFT name and are written only when bndpar == 1.
// Stochastic orbitals carry the _sto (raw) or _sto_ortho (orthogonalized
// against the KS subspace) tag. No electronic-step block is embedded.
// istep is the file-name sentinel: -1 keeps the g block out of the name.
// append_step is the real ionic step that decides whether out_app_flag == 1
// appends a frame instead of truncating the file.
template <typename T, typename Device>
void write_sto_wfc(const OutputContext& output, const Input_para& input,
                   const K_Vectors& kv, const ModulePW::PW_Basis_K& basis,
                   const psi::Psi<T, Device>& ks,
                   const Stochastic_WF<T, Device>& stochastic,
                   const int istep, const int append_step);
}
#endif
