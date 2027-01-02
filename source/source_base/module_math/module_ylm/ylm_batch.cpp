#include "source_base/module_math/module_ylm/ylm_batch.h"
#include "source_base/module_math/module_ylm/kernels/ylm_op.h"
#include "source_base/tool_quit.h"

#include <cmath>

namespace ModuleBase
{

namespace
{

bool empty_batch(int channels, int ng)
{
    if (ng < 0 || channels < 0)
    {
        WARNING_QUIT("YLM_REAL", "Negative batch size or channel count.");
    }
    return ng == 0 || channels == 0;
}

int batch_degree(int channels, const void *g, const void *out)
{
    if (channels == 1 && out)
    {
        return 0;
    }
    const int dim = static_cast<int>(std::sqrt(channels));
    if (dim * dim != channels)
    {
        WARNING_QUIT("YLM_REAL", "Expected a square number of channels.");
    }
    if (out == nullptr || (dim > 1 && g == nullptr))
    {
        WARNING_QUIT("YLM_REAL", "Missing input or output array.");
    }
    return dim - 1;
}
} // namespace

template <typename FPTYPE, typename Device>
void YlmReal::Ylm_Real(
    Device *ctx,
    const int lmax2,
    const int ng,
    const FPTYPE *g,
    FPTYPE *ylm)
{
    if (empty_batch(lmax2, ng))
    {
        return;
    }

    const int lmax = batch_degree(lmax2, g, ylm);
    cal_ylm_real_op<FPTYPE, Device>()(ctx, ng, lmax, g, ylm);
}

void YlmReal::Ylm_Real(
    const int lmax2,
    const int ng,
    const ModuleBase::Vector3<double> *g,
    matrix &ylm)
{
    if (empty_batch(lmax2, ng))
    {
        return;
    }

    if (ylm.nr < lmax2 || ylm.nc < ng)
    {
        ModuleBase::WARNING_QUIT("YLM_REAL", "output matrix dimensions are smaller than (lmax2, ng).");
    }
    const int lmax = batch_degree(lmax2, g, ylm.c);
    eval_ylm_real_cpu_vec3(ng, lmax, ylm.nc, g, ylm.c);
}

template <typename Real>
void YlmReal::grad_sph_harm(
    int lmax2,
    int ng,
    const Real *g,
    Real *grad,
    int axis)
{
    if (empty_batch(lmax2, ng))
    {
        return;
    }
    if (axis < 0 || axis > 3)
    {
        WARNING_QUIT("YlmReal::grad_sph_harm", "Expected x, y, z or all three directions.");
    }
    const int lmax = batch_degree(lmax2, g, grad);
    ylm_grad_cpu(lmax, ng, g, grad, axis);
}

template <typename Real>
void YlmReal::value_grad(
    int lmax2,
    int ng,
    const Real *g,
    Real *values,
    Real *grad)
{
    if (empty_batch(lmax2, ng))
    {
        return;
    }
    if (!grad)
    {
        WARNING_QUIT("YlmReal::value_grad", "Missing gradient output.");
    }
    const int lmax = batch_degree(lmax2, g, values);
    ylm_value_grad(lmax, ng, g, values, grad);
}

template void YlmReal::value_grad(
    int,
    int,
    const float *,
    float *,
    float *);
template void YlmReal::value_grad(
    int,
    int,
    const double *,
    double *,
    double *);

template void YlmReal::grad_sph_harm(
    int,
    int,
    const float *,
    float *,
    int);
template void YlmReal::grad_sph_harm(
    int,
    int,
    const double *,
    double *,
    int);

template void YlmReal::Ylm_Real<float, base_device::DEVICE_CPU>(
    base_device::DEVICE_CPU *,
    int,
    int,
    const float *,
    float *);
template void YlmReal::Ylm_Real<double, base_device::DEVICE_CPU>(
    base_device::DEVICE_CPU *,
    int,
    int,
    const double *,
    double *);
#if ((defined __CUDA) || (defined __ROCM))
template void YlmReal::Ylm_Real<float, base_device::DEVICE_GPU>(
    base_device::DEVICE_GPU *,
    int,
    int,
    const float *,
    float *);
template void YlmReal::Ylm_Real<double, base_device::DEVICE_GPU>(
    base_device::DEVICE_GPU *,
    int,
    int,
    const double *,
    double *);
#endif
} // namespace ModuleBase
