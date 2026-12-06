#include "gint_tau_gpu.h"
#include "gint_rho_gpu.h"
#include "batch_biggrid.h"
#include "kernel/cuda_mem_wrapper.h"
#include "kernel/phi_operator_gpu.h"
#include "source_base/module_device/device_check.h"

namespace ModuleGint
{

void Gint_tau_gpu::cal_gint()
{
    cal_gint(nullptr);
}

void Gint_tau_gpu::cal_gint(double **rho)
{
    if (gint_info_->get_local_mgrid_num() == 0)
    {
        return;
    }
    const int device = gint_info_->get_dev_id();
    const GintDeviceGuard guard(device);
    transfer_cpu_to_gpu_();
    if (rho)
    {
        std::vector<const double *> dm_device;
        for (const CudaMemWrapper<double> &dm_spin : dm_gint_d_vec_)
        {
            dm_device.push_back(dm_spin.get_device_ptr());
        }
        Gint_rho_gpu gint_rho(*gint_info_, dm_layout_, dm_values_, rho, is_dm_symm_);
        gint_rho.cal_gint_device(dm_device);
    }
    cal_tau_();
    transfer_gpu_to_cpu_();
}

void Gint_tau_gpu::transfer_cpu_to_gpu_()
{
    const std::size_t nnr = dm_layout_.get_nnr();
    const int nrxx = gint_info_->get_local_mgrid_num();
    dm_gint_d_vec_.resize(dm_values_.size());
    kin_d_vec_.resize(dm_values_.size());
    for (std::size_t is = 0; is < dm_values_.size(); ++is)
    {
        kin_d_vec_[is] = CudaMemWrapper<double>(nrxx, 0, false);
        if (nnr != 0)
        {
            dm_gint_d_vec_[is] = CudaMemWrapper<double>(nnr, 0, false);
            CHECK_CUDA(cudaMemcpy(
                dm_gint_d_vec_[is].get_device_ptr(), dm_values_[is], nnr * sizeof(double), cudaMemcpyHostToDevice));
        }
    }
}

void Gint_tau_gpu::transfer_gpu_to_cpu_()
{
    const int nrxx = gint_info_->get_local_mgrid_num();
    for (std::size_t is = 0; is < dm_values_.size(); ++is)
    {
        CHECK_CUDA(cudaMemcpy(kin_[is], kin_d_vec_[is].get_device_ptr(), nrxx * sizeof(double), cudaMemcpyDeviceToHost));
    }
}

void Gint_tau_gpu::cal_tau_()
{
#pragma omp parallel num_threads(gint_info_->get_streams_num())
    {
        // 20240620 Note that it must be set again here because
        // cuda's device is not safe in a multi-threaded environment.
        CHECK_CUDA(cudaSetDevice(gint_info_->get_dev_id()));
        cudaStream_t stream;
        CHECK_CUDA(cudaStreamCreate(&stream));
        const GridBatchDimensions &dims = gint_info_->get_batch_dimensions();
        const std::shared_ptr<const GintGpuVars> gpu_vars = gint_info_->get_gpu_vars();
        PhiOperatorGpu<double> phi_op(gpu_vars, dims, stream);
        CudaMemWrapper<double> dphi_x(dims.max_phi_len, stream, false);
        CudaMemWrapper<double> dphi_y(dims.max_phi_len, stream, false);
        CudaMemWrapper<double> dphi_z(dims.max_phi_len, stream, false);
        CudaMemWrapper<double> dphi_x_dm(dims.max_phi_len, stream, false);
        CudaMemWrapper<double> dphi_y_dm(dims.max_phi_len, stream, false);
        CudaMemWrapper<double> dphi_z_dm(dims.max_phi_len, stream, false);
#pragma omp for schedule(dynamic)
        for (int i = 0; i < gint_info_->get_bgrid_batches_num(); ++i)
        {
            const std::shared_ptr<BatchBigGrid>& bgrid_batch = gint_info_->get_bgrid_batches()[i];
            if (bgrid_batch->empty())
            {
                continue;
            }
            phi_op.set_bgrid_batch(bgrid_batch);
            phi_op.set_phi_dphi(nullptr, dphi_x.get_device_ptr(), dphi_y.get_device_ptr(), dphi_z.get_device_ptr());
            for (int is = 0; is < dm_values_.size(); is++)
            {
                phi_op.phi_mul_dm(
                    dphi_x.get_device_ptr(), dm_gint_d_vec_[is].get_device_ptr(), dm_layout_, is_dm_symm_,
                    dphi_x_dm.get_device_ptr());
                phi_op.phi_mul_dm(
                    dphi_y.get_device_ptr(), dm_gint_d_vec_[is].get_device_ptr(), dm_layout_, is_dm_symm_,
                    dphi_y_dm.get_device_ptr());
                phi_op.phi_mul_dm(
                    dphi_z.get_device_ptr(), dm_gint_d_vec_[is].get_device_ptr(), dm_layout_, is_dm_symm_,
                    dphi_z_dm.get_device_ptr());
                phi_op.phi_dot_phi(
                    dphi_x.get_device_ptr(), dphi_x_dm.get_device_ptr(), kin_d_vec_[is].get_device_ptr());
                phi_op.phi_dot_phi(
                    dphi_y.get_device_ptr(), dphi_y_dm.get_device_ptr(), kin_d_vec_[is].get_device_ptr());
                phi_op.phi_dot_phi(
                    dphi_z.get_device_ptr(), dphi_z_dm.get_device_ptr(), kin_d_vec_[is].get_device_ptr());
            }
        }
        CHECK_CUDA(cudaStreamSynchronize(stream));
        CHECK_CUDA(cudaStreamDestroy(stream));
    }
}

} // namespace ModuleGint
