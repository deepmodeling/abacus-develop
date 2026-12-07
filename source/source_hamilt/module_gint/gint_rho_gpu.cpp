#include "gint_rho_gpu.h"
#include "gint_rho.h"
#include "batch_biggrid.h"
#include "kernel/cuda_mem_wrapper.h"
#include "kernel/phi_operator_gpu.h"
#include "source_base/module_device/device_check.h"

namespace ModuleGint
{

void Gint_rho_gpu::cal_gint()
{
    const int device = gint_info_->get_dev_id();
    const GintDeviceGuard guard(device);
    if (gint_info_->get_exec_precision() == GintPrecision::fp32)
    {
        std::vector<std::vector<float>> storage;
        const std::vector<const float *> data = float_dm_values(dm_layout_, dm_values_, storage);
        cal_gint_impl_(data);
    }
    else
    {
        cal_gint_impl_(dm_values_);
    }
}

template <typename Real>
void Gint_rho_gpu::cal_gint_impl_(const std::vector<const Real *> &dm_values) const
{
    const std::size_t nnr = dm_layout_.get_nnr();
    std::vector<CudaMemWrapper<Real>> buffers(dm_values.size());
    std::vector<const Real *> dm_device(dm_values.size());
    for (std::size_t is = 0; is < dm_values.size() && nnr != 0; ++is)
    {
        buffers[is] = CudaMemWrapper<Real>(nnr, 0, false);
        dm_device[is] = buffers[is].get_device_ptr();
        CHECK_CUDA(cudaMemcpy(buffers[is].get_device_ptr(), dm_values[is], nnr * sizeof(Real), cudaMemcpyHostToDevice));
    }
    cal_rho_(dm_device);
}

void Gint_rho_gpu::cal_gint_device(const std::vector<const double *> &dm_device) const
{
    cal_rho_(dm_device);
}

template <typename Real>
void Gint_rho_gpu::cal_rho_(const std::vector<const Real *> &dm_device) const
{
    const int nspin = dm_device.size();
    const int local_mgrid_num = gint_info_->get_local_mgrid_num();
    if (local_mgrid_num == 0)
    {
        return;
    }
    std::vector<CudaMemWrapper<double>> rho_d_vec(nspin);
    for (CudaMemWrapper<double> &rho_spin : rho_d_vec)
    {
        rho_spin = CudaMemWrapper<double>(local_mgrid_num, 0, false);
    }
#pragma omp parallel num_threads(gint_info_->get_streams_num())
    {
        // 20240620 Note that it must be set again here because
        // cuda's device is not safe in a multi-threaded environment.
        CHECK_CUDA(cudaSetDevice(gint_info_->get_dev_id()));
        cudaStream_t stream;
        CHECK_CUDA(cudaStreamCreate(&stream));
        const GridBatchDimensions &dims = gint_info_->get_batch_dimensions();
        const std::shared_ptr<const GintGpuVars> gpu_vars = gint_info_->get_gpu_vars();
        PhiOperatorGpu<Real> phi_op(gpu_vars, dims, stream);
        CudaMemWrapper<Real> phi(dims.max_phi_len, stream, false);
        // phi_dm is always double: the gemm_nn_vbatch kernel accumulates fp32
        // multiplies into a fp64 register, then atomicAdd's into phi_dm.
        CudaMemWrapper<double> phi_dm(dims.max_phi_len, stream, false);
#pragma omp for schedule(dynamic)
        for (int i = 0; i < gint_info_->get_bgrid_batches_num(); ++i)
        {
            const std::shared_ptr<BatchBigGrid>& bgrid_batch = gint_info_->get_bgrid_batches()[i];
            if (bgrid_batch->empty())
            {
                continue;
            }
            phi_op.set_bgrid_batch(bgrid_batch);
            phi_op.set_phi(phi.get_device_ptr());
            for (int is = 0; is < nspin; is++)
            {
                phi_op.phi_mul_dm(
                    phi.get_device_ptr(), dm_device[is], dm_layout_, is_dm_symm_,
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
            rho_[is], rho_d_vec[is].get_device_ptr(), local_mgrid_num * sizeof(double), cudaMemcpyDeviceToHost));
    }
}

} // namespace ModuleGint
