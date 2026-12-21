#ifndef DEEPKS_SPRE_H
#define DEEPKS_SPRE_H

#ifdef __MLALGO

#include "deepks_param.h"
#include <torch/script.h>
#include <torch/torch.h>

namespace DeePKS_domain
{
//------------------------
// deepks_spre.cpp
//------------------------

// Calculate descriptor derivatives with respect to strain.
void cal_gvepsl(const int nat,
                const DeePKS_Param& deepks_param,
                const std::vector<torch::Tensor>& gevdm,
                const torch::Tensor& gdmepsl,
                torch::Tensor& gvepsl,
                const int rank);

// For deepks_grad: generate the stress metric A^T A with A = flat(gvepsl).
void cal_gvepsl_square(const torch::Tensor &gvepsl, torch::Tensor &gvepsl_square);

} // namespace DeePKS_domain
#endif
#endif
