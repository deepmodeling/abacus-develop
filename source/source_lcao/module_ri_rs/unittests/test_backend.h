#ifndef ABACUS_RIRS_TEST_BACKEND_H
#define ABACUS_RIRS_TEST_BACKEND_H
#ifdef __CUDA
#include "../cuda/gpu.h"
using TestDevice = rirs::Cuda;
#else
#include "../cpu.h"
using TestDevice = rirs::CPU;
#endif
#endif
