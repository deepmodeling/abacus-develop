#include "gint_rho_gpu.h"
#include "batch_biggrid.h"
#include "kernel/cuda_mem_wrapper.h"
#include "kernel/phi_operator_gpu.h"
#include "source_base/module_device/device_check.h"

namespace ModuleGint
{

template <typename Real>
void cal_rho_gpu(const GintInfo &info, const HContainer<double> &layout,
                 const std::vector<const Real *> &values, double **rho, bool is_dm_symm)
{
    const int device = info.get_dev_id();
    const GintDeviceGuard guard(device);
    const int nspin = values.size();
    const std::size_t nnr = layout.get_nnr();
    std::vector<CudaMemWrapper<Real>> buffers(nspin);
    std::vector<const Real *> device_values(nspin);
    for (int is = 0; is < nspin && nnr != 0; ++is)
    {
        buffers[is] = CudaMemWrapper<Real>(nnr, 0, false);
        device_values[is] = buffers[is].get_device_ptr();
        CHECK_CUDA(cudaMemcpy(buffers[is].get_device_ptr(), values[is], nnr * sizeof(Real), cudaMemcpyHostToDevice));
    }
    cal_rho_gpu_device(info, layout, device_values, rho, is_dm_symm);
}

template <typename Real>
void cal_rho_gpu_device(const GintInfo &info, const HContainer<double> &layout,
                        const std::vector<const Real *> &device_values, double **rho, bool is_dm_symm)
{
    const int nspin = device_values.size();
    const int local_mgrid_num = info.get_local_mgrid_num();
    if (local_mgrid_num == 0)
    {
        return;
    }
    std::vector<CudaMemWrapper<double>> rho_d_vec(nspin);
    for (CudaMemWrapper<double> &spin : rho_d_vec)
    {
        spin = CudaMemWrapper<double>(local_mgrid_num, 0, false);
    }
#pragma omp parallel num_threads(info.get_streams_num())
    {
        // 20240620 Note that it must be set again here because
        // cuda's device is not safe in a multi-threaded environment.
        CHECK_CUDA(cudaSetDevice(info.get_dev_id()));
        cudaStream_t stream;
        CHECK_CUDA(cudaStreamCreate(&stream));
        const GridBatchDimensions &dims = info.get_batch_dimensions();
        const std::shared_ptr<const GintGpuVars> gpu_vars = info.get_gpu_vars();
        PhiOperatorGpu<Real> phi_op(gpu_vars, dims, stream);
        CudaMemWrapper<Real> phi(dims.max_phi_len, stream, false);
        // phi_dm is always double: the gemm_nn_vbatch kernel accumulates fp32
        // multiplies into a fp64 register, then atomicAdd's into phi_dm.
        CudaMemWrapper<double> phi_dm(dims.max_phi_len, stream, false);
#pragma omp for schedule(dynamic)
        for (int i = 0; i < info.get_bgrid_batches_num(); ++i)
        {
            const std::shared_ptr<BatchBigGrid>& bgrid_batch = info.get_bgrid_batches()[i];
            if (bgrid_batch->empty())
            {
                continue;
            }
            phi_op.set_bgrid_batch(bgrid_batch);
            phi_op.set_phi(phi.get_device_ptr());
            for (int is = 0; is < nspin; is++)
            {
                phi_op.phi_mul_dm(
                    phi.get_device_ptr(), device_values[is], layout, is_dm_symm,
                    phi_dm.get_device_ptr());
                phi_op.phi_dot_phi(phi.get_device_ptr(), phi_dm.get_device_ptr(), rho_d_vec[is].get_device_ptr());
            }
        }
        CHECK_CUDA(cudaStreamSynchronize(stream));
        CHECK_CUDA(cudaStreamDestroy(stream));
    }

    for (int is = 0; is < nspin; is++)
    {
        CHECK_CUDA(cudaMemcpy(
            rho[is], rho_d_vec[is].get_device_ptr(), local_mgrid_num * sizeof(double), cudaMemcpyDeviceToHost));
    }
}

template void cal_rho_gpu(const GintInfo &, const HContainer<double> &, const std::vector<const double *> &, double **, bool);
template void cal_rho_gpu(const GintInfo &, const HContainer<double> &, const std::vector<const float *> &, double **, bool);
template void cal_rho_gpu_device(const GintInfo &, const HContainer<double> &, const std::vector<const double *> &, double **, bool);
} // namespace ModuleGint
