#include "gint_tau_gpu.h"
#include "batch_biggrid.h"
#include "gint_rho_gpu.h"
#include "kernel/cuda_mem_wrapper.h"
#include "kernel/phi_operator_gpu.h"
#include "source_base/module_device/device_check.h"

namespace ModuleGint
{

void cal_tau_gpu_local(const GintInfo &info, const std::vector<HContainer<double>> &dm_gint,
                       double **kin, double **rho)
{
    const int device = info.get_dev_id();
    const GintDeviceGuard guard(device);
    const int nspin = dm_gint.size();
    const int nrxx = info.get_local_mgrid_num();
    if (nrxx == 0)
    {
        return;
    }
    std::vector<CudaMemWrapper<double>> dm_device(nspin);
    std::vector<CudaMemWrapper<double>> kin_device(nspin);
    std::vector<const double *> dm_values_device(nspin);
    for (int is = 0; is < nspin; ++is)
    {
        kin_device[is] = CudaMemWrapper<double>(nrxx, 0, false);
        const std::size_t nnr = dm_gint[is].get_nnr();
        if (nnr != 0)
        {
            dm_device[is] = CudaMemWrapper<double>(nnr, 0, false);
            dm_values_device[is] = dm_device[is].get_device_ptr();
            CHECK_CUDA(cudaMemcpy(dm_device[is].get_device_ptr(), dm_gint[is].get_wrapper(),
                                  nnr * sizeof(double), cudaMemcpyHostToDevice));
        }
    }
    if (rho)
    {
        cal_rho_gpu_device(info, dm_gint.front(), dm_values_device, rho, true);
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
        PhiOperatorGpu<double> phi_op(gpu_vars, dims, stream);
        CudaMemWrapper<double> dphi_x(dims.max_phi_len, stream, false);
        CudaMemWrapper<double> dphi_y(dims.max_phi_len, stream, false);
        CudaMemWrapper<double> dphi_z(dims.max_phi_len, stream, false);
        CudaMemWrapper<double> dphi_x_dm(dims.max_phi_len, stream, false);
        CudaMemWrapper<double> dphi_y_dm(dims.max_phi_len, stream, false);
        CudaMemWrapper<double> dphi_z_dm(dims.max_phi_len, stream, false);
#pragma omp for schedule(dynamic)
        for (int i = 0; i < info.get_bgrid_batches_num(); ++i)
        {
            const std::shared_ptr<BatchBigGrid>& bgrid_batch = info.get_bgrid_batches()[i];
            if (bgrid_batch->empty())
            {
                continue;
            }
            phi_op.set_bgrid_batch(bgrid_batch);
            phi_op.set_phi_dphi(nullptr, dphi_x.get_device_ptr(), dphi_y.get_device_ptr(), dphi_z.get_device_ptr());
            for (int is = 0; is < nspin; is++)
            {
                const bool is_symm = true;
                phi_op.phi_mul_dm(
                    dphi_x.get_device_ptr(), dm_values_device[is], dm_gint[is], is_symm,
                    dphi_x_dm.get_device_ptr());
                phi_op.phi_mul_dm(
                    dphi_y.get_device_ptr(), dm_values_device[is], dm_gint[is], is_symm,
                    dphi_y_dm.get_device_ptr());
                phi_op.phi_mul_dm(
                    dphi_z.get_device_ptr(), dm_values_device[is], dm_gint[is], is_symm,
                    dphi_z_dm.get_device_ptr());
                phi_op.phi_dot_phi(
                    dphi_x.get_device_ptr(), dphi_x_dm.get_device_ptr(), kin_device[is].get_device_ptr());
                phi_op.phi_dot_phi(
                    dphi_y.get_device_ptr(), dphi_y_dm.get_device_ptr(), kin_device[is].get_device_ptr());
                phi_op.phi_dot_phi(
                    dphi_z.get_device_ptr(), dphi_z_dm.get_device_ptr(), kin_device[is].get_device_ptr());
            }
        }
        CHECK_CUDA(cudaStreamSynchronize(stream));
        CHECK_CUDA(cudaStreamDestroy(stream));
    }
    for (int is = 0; is < nspin; ++is)
    {
        CHECK_CUDA(cudaMemcpy(kin[is], kin_device[is].get_device_ptr(), nrxx * sizeof(double), cudaMemcpyDeviceToHost));
    }
}

} // namespace ModuleGint
