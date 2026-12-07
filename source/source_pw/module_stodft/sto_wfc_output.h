#ifndef STO_WFC_OUTPUT_H
#define STO_WFC_OUTPUT_H

#include "source_io/module_output/output_context.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "sto_wf.h"

namespace ModuleIO
{
template <typename T, typename Device>
void write_sto_wfc(const OutputContext& output, const Input_para& input,
                   const K_Vectors& kv, const ModulePW::PW_Basis_K& basis,
                   const psi::Psi<T, Device>& ks, const Stochastic_WF<T, Device>& stochastic);
}
#endif
