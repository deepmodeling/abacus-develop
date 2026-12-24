#ifndef RIRS_QUADRATURE_LIBRARY_H
#define RIRS_QUADRATURE_LIBRARY_H

#include <cublas_v2.h>
#include <cstdlib>
#include <dlfcn.h>
#include <memory>
#include <stdexcept>

namespace rirs
{
struct QuadratureLibrary
{
    std::unique_ptr<void,decltype(&dlclose)> lib{nullptr,&dlclose};
    cublasHandle_t handle=nullptr;

    void open(const char* path)
    {
        if (handle) return;
        if (!path || !*path) throw std::invalid_argument("Missing CUDA quadrature library path in RIRS_LIB");
        lib.reset(dlopen(path,RTLD_NOW));
        if (!lib) throw std::runtime_error(dlerror());
        if (cublasCreate(&handle)!=CUBLAS_STATUS_SUCCESS) throw std::runtime_error("cuBLAS init");
    }

    ~QuadratureLibrary() { if (handle) cublasDestroy(handle); }
};
}
#endif
