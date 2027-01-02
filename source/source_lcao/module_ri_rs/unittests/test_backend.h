#ifndef ABACUS_RIRS_TEST_BACKEND_H
#define ABACUS_RIRS_TEST_BACKEND_H
#ifdef __CUDA
#include "../kernels/cuda/rirs_cuda_backend.h"
using TestDevice = rirs::Cuda;
#else
#include "../rirs_cpu_backend.h"
using TestDevice = rirs::CPU;
#endif
#endif
