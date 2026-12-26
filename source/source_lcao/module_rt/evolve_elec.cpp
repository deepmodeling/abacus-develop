#include "evolve_elec.h"

#include <algorithm>

#include "evolve_psi.h"
#include "selected_bands.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#ifdef __CUBLASMP
#include "source_base/module_device/device.h"
#include "source_base/module_device/device_check.h"
#include "source_hsolver/kernels/cusolvermp_context.h"
#endif

namespace module_rt
{
template <typename Device>
Evolve_elec<Device>::Evolve_elec() {};
template <typename Device>
Evolve_elec<Device>::~Evolve_elec() {};

template <typename Device>
ct::DeviceType Evolve_elec<Device>::ct_device_type = ct::DeviceTypeToEnum<Device>::value;

// this routine only serves for TDDFT using LCAO basis set
template <typename Device>
bool Evolve_elec<Device>::solve_psi(const std::vector<EijOutputInfo>& eij_output,
                                    PropagationBands& state,
                                    OccupiedLowdinWorkspace& workspace,
                                    const Input_para& input,
                                    std::vector<std::vector<std::complex<double>>>& dmk,
                                    hamilt::Hamilt<std::complex<double>>* phm,
                                    const Parallel_Blkcyclic& matrix_layout,
                                    const Parallel_Blkcyclic& wfc_layout,
                                    const Parallel_Blkcyclic& mo_repr_layout,
                                    psi::Psi<std::complex<double>>* psi,
                                    psi::Psi<std::complex<double>>* psi_laststep,
                                    ct::Tensor& Hk_laststep,
                                    ct::Tensor& Sk_laststep,
                                    ModuleBase::matrix& ekb,
                                    std::ofstream& ofs_running,
                                    const bool use_tensor,
                                    const bool use_lapack,
                                    module_rt::TD_MovingGauge* td_mg,
                                    const UnitCell* ucell,
                                    const std::vector<ModuleBase::Vector3<double>>& kvec_d,
                                    const bool use_td_moving_gauge)
{
    ModuleBase::TITLE("Evolve_elec", "solve_psi");
    ModuleBase::timer::start("Evolve_elec", "solve_psi");

    const int nband = input.nbands;
    const int nlocal = matrix_layout.nrglb();
    const int propagator = input.propagator;
    const int nks = psi->get_nk();
    const std::size_t local_k = static_cast<std::size_t>(nks);
    const bool compact = state.begin(input, nks, use_tensor);
    if (!psi_laststep || psi_laststep->get_nk() != nks || ekb.nr != nks || eij_output.size() != local_k
        || (compact && dmk.size() != local_k) || (use_td_moving_gauge && kvec_d.size() < local_k))
    {
        ModuleBase::WARNING_QUIT("Evolve_elec::solve_psi", "Inconsistent local k-point counts for RT propagation");
    }
    // Control the print of matrix to running_md.log
    const int print_matrix = 0;

    // Multi-GPU support
    CublasMpResources local_resources;
    CublasMpResources* resources = &local_resources;
#ifdef __CUBLASMP
    hsolver::release_cusolvermp_contexts();
    const bool use_cublasmp = use_tensor && !use_lapack;
    hsolver::CublasmpContext* context = hsolver::cublasmp_context();
    const bool reuse = use_cublasmp && context;
    if (context && !reuse)
    {
        context->release();
    }
    if (use_cublasmp)
    {
        const int device = base_device::DeviceContext::instance().get_device_id();
        const int* desc = matrix_layout.desc();
        if (reuse)
        {
            resources = &context->acquire(device, desc, ofs_running);
        }
        else
        {
            init_cublasmp_resources(local_resources, device, desc, ofs_running);
        }
    }
#endif
    CublasMpResources& cublas_res = *resources;

    for (int ik = 0; ik < nks; ik++)
    {
        phm->updateHk(ik);

        ModuleBase::timer::start("TD_Efficiency", "evolve_k");
        psi->fix_k(ik);
        psi_laststep->fix_k(ik);

        if (!use_tensor)
        {
            // Construct the local P_k matrix for moving spatial gauge, CPU only for now
            std::vector<std::complex<double>> P_k_local(matrix_layout.size(), {0.0, 0.0});
            if (use_td_moving_gauge && td_mg != nullptr)
            {
                td_mg->get_P_k(ucell, kvec_d[ik], P_k_local.data(), matrix_layout.size(), matrix_layout.nrloc());
            }

            const int len_HS_laststep = use_lapack ? nlocal * nlocal : matrix_layout.size();
#ifdef __MPI
            const OccupiedBands* bands = state.occupations.at(ik);
            SelectedBands* selected = compact ? &state.selected[ik] : nullptr;
            std::complex<double>* previous = psi_laststep[0].get_pointer();
            std::complex<double>* current = psi[0].get_pointer();
            double* energies = &ekb(ik, 0);
            if (selected)
            {
                selected->bind(*bands, wfc_layout, previous);
                std::fill_n(energies, nband, 0.0);
            }
            if (!selected || !bands->indices.empty())
            {
                const Parallel_Blkcyclic& wfc = selected ? selected->wfc : wfc_layout;
                const Parallel_Blkcyclic& mo = selected ? selected->mo : mo_repr_layout;
                std::complex<double>* trial = selected ? selected->trial(current) : current;
                double* values = selected ? selected->energies(energies) : energies;
                evolve_psi(matrix_layout, wfc, mo, phm, trial, previous,
                           Hk_laststep.data<std::complex<double>>() + ik * len_HS_laststep,
                           Sk_laststep.data<std::complex<double>>() + ik * len_HS_laststep,
                           P_k_local.data(), use_td_moving_gauge, values,
                           propagator, ofs_running, print_matrix, eij_output[ik], bands, workspace);
            }
            if (selected)
            {
                selected->finish_energies(*bands, energies);
                selected->density(*bands, matrix_layout, current, dmk[ik].data(), state.weighted);
            }
#endif
        }
        else
        {
            ModuleBase::timer::start("TD_Efficiency", "host_device_comm");

            const int len_psi_k_1 = use_lapack ? nband : psi->get_nbands();
            const int len_psi_k_2 = use_lapack ? nlocal : psi->get_nbasis();
            const int len_HS_laststep = use_lapack ? nlocal * nlocal : matrix_layout.size();

            // Create Tensor for psi_k, psi_k_laststep, H_laststep, S_laststep, ekb
            ct::Tensor psi_k_tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({len_psi_k_1, len_psi_k_2}));
            ct::Tensor psi_k_laststep_tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({len_psi_k_1, len_psi_k_2}));
            ct::Tensor H_laststep_tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({len_HS_laststep}));
            ct::Tensor S_laststep_tensor(ct::DataType::DT_COMPLEX_DOUBLE, ct_device_type, ct::TensorShape({len_HS_laststep}));
            ct::Tensor ekb_tensor(ct::DataType::DT_DOUBLE, ct_device_type, ct::TensorShape({nband}));

            // Global psi
            module_rt::Matrix_g<std::complex<double>> psi_g;
            module_rt::Matrix_g<std::complex<double>> psi_laststep_g;

            // Prepare host pointers for psi and psi_laststep
            std::complex<double>* p_psi_host = nullptr;
            std::complex<double>* p_psi_last_host = nullptr;

            if (use_lapack)
            {
#ifdef __MPI
                int myid = 0;
                const int root_proc = 0;
                int num_procs = 1;
                MPI_Comm_rank(MPI_COMM_WORLD, &myid);
                MPI_Comm_size(MPI_COMM_WORLD, &num_procs);

                if (num_procs == 1)
                {
                    // Single process: directly point to local data without gather
                    p_psi_host = psi[0].get_pointer();
                    p_psi_last_host = psi_laststep[0].get_pointer();
                }
                else
                {
                    // Multiple processes: gather data to the root process (myid == 0) and point to the gathered data
                    gatherPsi(myid, root_proc, psi[0].get_pointer(), wfc_layout, psi_g);
                    gatherPsi(myid, root_proc, psi_laststep[0].get_pointer(), wfc_layout, psi_laststep_g);

                    if (myid == root_proc)
                    {
                        p_psi_host = psi_g.p.get();
                        p_psi_last_host = psi_laststep_g.p.get();
                    }
                }

                // Only the root process (myid == 0) performs the copy
                if (myid == root_proc)
                {
                    syncmem_complex_h2d_op()(psi_k_tensor.data<std::complex<double>>(), p_psi_host, len_psi_k_1 * len_psi_k_2);
                    syncmem_complex_h2d_op()(psi_k_laststep_tensor.data<std::complex<double>>(),
                                             p_psi_last_host,
                                             len_psi_k_1 * len_psi_k_2);
                }
#endif
            }
            else
            {
                // Syncronize data from CPU to Device
                syncmem_complex_h2d_op()(psi_k_tensor.data<std::complex<double>>(), psi[0].get_pointer(), len_psi_k_1 * len_psi_k_2);
                syncmem_complex_h2d_op()(psi_k_laststep_tensor.data<std::complex<double>>(),
                                         psi_laststep[0].get_pointer(),
                                         len_psi_k_1 * len_psi_k_2);
            }

            syncmem_complex_h2d_op()(H_laststep_tensor.data<std::complex<double>>(),
                                     Hk_laststep.data<std::complex<double>>() + ik * len_HS_laststep,
                                     len_HS_laststep);
            syncmem_complex_h2d_op()(S_laststep_tensor.data<std::complex<double>>(),
                                     Sk_laststep.data<std::complex<double>>() + ik * len_HS_laststep,
                                     len_HS_laststep);
            syncmem_double_h2d_op()(ekb_tensor.data<double>(), &(ekb(ik, 0)), nband);

            ModuleBase::timer::end("TD_Efficiency", "host_device_comm");

            evolve_psi_tensor<Device>(nband,
                                      nlocal,
                                      matrix_layout,
                                      wfc_layout,
                                      mo_repr_layout,
                                      phm,
                                      psi_k_tensor,
                                      psi_k_laststep_tensor,
                                      H_laststep_tensor,
                                      S_laststep_tensor,
                                      ekb_tensor,
                                      propagator,
                                      ofs_running,
                                      print_matrix,
                                      use_lapack,
                                      cublas_res,
                                      eij_output[ik]);

            ModuleBase::timer::start("TD_Efficiency", "host_device_comm");
            // Need to distribute global psi back to all processes
            if (use_lapack)
            {
#ifdef __MPI
                int myid = 0;
                int num_procs = 1;
                MPI_Comm_rank(MPI_COMM_WORLD, &myid);
                MPI_Comm_size(MPI_COMM_WORLD, &num_procs);

                if (myid == 0)
                {
                    syncmem_complex_d2h_op()(p_psi_host, psi_k_tensor.data<std::complex<double>>(), len_psi_k_1 * len_psi_k_2);
                    syncmem_complex_d2h_op()(p_psi_last_host,
                                             psi_k_laststep_tensor.data<std::complex<double>>(),
                                             len_psi_k_1 * len_psi_k_2);
                }

                // If it's multi-process, distribute back; if it's single-process, the data is already in psi[0]
                if (num_procs > 1)
                {
                    distributePsi(wfc_layout, psi[0].get_pointer(), psi_g);
                    distributePsi(wfc_layout, psi_laststep[0].get_pointer(), psi_laststep_g);
                }
#endif
            }
            else
            {
                // Syncronize data from Device to CPU
                syncmem_complex_d2h_op()(psi[0].get_pointer(), psi_k_tensor.data<std::complex<double>>(), len_psi_k_1 * len_psi_k_2);
                syncmem_complex_d2h_op()(psi_laststep[0].get_pointer(),
                                         psi_k_laststep_tensor.data<std::complex<double>>(),
                                         len_psi_k_1 * len_psi_k_2);
            }
            syncmem_complex_d2h_op()(Hk_laststep.data<std::complex<double>>() + ik * len_HS_laststep,
                                     H_laststep_tensor.data<std::complex<double>>(),
                                     len_HS_laststep);
            syncmem_complex_d2h_op()(Sk_laststep.data<std::complex<double>>() + ik * len_HS_laststep,
                                     S_laststep_tensor.data<std::complex<double>>(),
                                     len_HS_laststep);
            syncmem_double_d2h_op()(&(ekb(ik, 0)), ekb_tensor.data<double>(), nband);

#ifdef __MPI
            const int root_proc = 0;
            if (use_lapack)
            {
                // Synchronize ekb to all MPI processes
                MPI_Bcast(&(ekb(ik, 0)), nband, MPI_DOUBLE, root_proc, MPI_COMM_WORLD);
            }
#endif

            ModuleBase::timer::end("TD_Efficiency", "host_device_comm");

            // GlobalV::ofs_running << "Print ekb: " << std::endl;
            // ekb.print(GlobalV::ofs_running);
        }

        ModuleBase::timer::end("TD_Efficiency", "evolve_k");
    } // end k

#ifdef __CUBLASMP
    if (use_cublasmp)
    {
        if (reuse)
        {
            CHECK_CUDA(cudaStreamSynchronize(cublas_res.stream));
        }
        else
        {
            finalize_cublasmp_resources(local_resources);
        }
    }
#endif

    ModuleBase::timer::end("Evolve_elec", "solve_psi");
    return compact;
}

template class Evolve_elec<base_device::DEVICE_CPU>;
#if ((defined __CUDA) /* || (defined __ROCM) */)
template class Evolve_elec<base_device::DEVICE_GPU>;
#endif
} // namespace module_rt
