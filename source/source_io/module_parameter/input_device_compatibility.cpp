#include "input_device_compatibility.h"

#include "input_domain.h"

#ifdef __ELPA
#include <elpa/elpa_version.h>
#if ELPA_API_VERSION >= 20221101
#include <elpa/elpa_configured_options.h>
#endif
#endif

namespace ModuleIO
{
std::string validate_input_device_compatibility(const Input_para& input)
{
    if (input.basis_type == "lcao" && input.ks_solver == "elpa" && input.device == "gpu")
    {
        std::string elpa_gpu_error;
#ifndef __ELPA
        elpa_gpu_error = "device gpu with ks_solver elpa requires ABACUS built with -DENABLE_ELPA=ON.";
#elif defined(__CUDA)
#if !ELPA_WITH_NVIDIA_GPU_VERSION
        elpa_gpu_error = "device gpu with ks_solver elpa requires an ELPA build with NVIDIA GPU support.";
#endif
#elif defined(__ROCM)
#if ELPA_API_VERSION < 20241103
        elpa_gpu_error = "device gpu with ks_solver elpa requires ELPA API >= 20241103 for AMD GPU support.";
#elif !ELPA_WITH_AMD_GPU_VERSION || ELPA_WITH_NVIDIA_GPU_VERSION
        elpa_gpu_error = "device gpu with ks_solver elpa requires an AMD GPU ELPA build matching USE_ROCM, without NVIDIA GPU support.";
#endif
#else
        elpa_gpu_error = "device gpu with ks_solver elpa requires ABACUS built with -DUSE_CUDA=ON or -DUSE_ROCM=ON.";
#endif
        if (!elpa_gpu_error.empty())
        {
            return elpa_gpu_error + "\nSee " + input_manual_link("ks_solver") + "\n";
        }
    }

#if !defined(ABACUS_LIBXC_CUDA) || !defined(__CUDA)
    // Return a shared error before any legacy callback can terminate rank 0 alone.
    if (input.device == "gpu" && input.device_xc == "gpu")
    {
#ifdef __ROCM
        return "device_xc gpu is not available in ROCm builds. Use device_xc cpu.\nSee "
#else
        return "device_xc gpu requires ABACUS built with -DENABLE_LIBXC_CUDA=ON.\nSee "
#endif
               + input_manual_link("device_xc") + "\n";
    }
#endif

    return {};
}
} // namespace ModuleIO
