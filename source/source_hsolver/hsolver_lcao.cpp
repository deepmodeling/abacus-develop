#include "hsolver_lcao.h"

#include "diag_sk_cut.h"

#include "source_base/matrix_block.h"

#ifdef __MPI
#include "source_base/module_external/scalapack_connector.h"
#endif

#ifdef __PEXSI
#include "diago_pexsi.h"
#include "source_estate/elecstate_lcao.h"
#endif

#ifdef __DDLA
#include "diago_ddla.h"
#include "source_base/module_external/ddla_context.h"
#endif

#include "source_base/module_device/device.h"
#include "source_estate/elecstate_tools.h"
#include "source_base/memory_recorder.h"
#include "source_base/timer.h"
#include "source_estate/module_dm/dm_from_psi.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_hsolver/parallel_k2d.h"

#include <iostream>

namespace hsolver
{
template <typename TK>
void HSolverLCAO<TK>::solve(HSMatrix<TK>& hs,
                          psi::Psi<TK>& psi,
                          elecstate::ElecState* pes,
                          module_dm::DensityMatrix<TK, double>& dm,
                          Charge& chr,
                          const int nspin,
                          const double omega,
                          const bool skip_charge,
                          DmToRho dm2rho)
{
    ModuleBase::TITLE("HSolverLCAO", "solve");
    ModuleBase::timer::start("HSolverLCAO", "solve");

    if (this->method != "pexsi")
    {
#ifdef __DDLA
        // ks_solver ddla: one LibDDLA handle on the grid of H(k), S(k), psi and the
        // density matrix serves every k point and the density matrix. The caller's
        // handle also serves its later solves; binding it again to the same grid
        // keeps the existing handle.
        ModuleBase::DdlaContext local_ddla;
        ModuleBase::DdlaContext* ddla = nullptr;
        if (this->method == "ddla")
        {
            ddla = (this->ddla_context != nullptr) ? this->ddla_context : &local_ddla;
        }
#endif
        // ks_solver ddla with kpar 1 on the caller's handle: the factors of S(k)
        // and the eigenvectors stay in the handle's memory, and the density
        // matrix is formed there from the eigenvectors.
        DdlaResidency<TK>* resident = nullptr;
    #ifdef __MPI
    #ifdef __CUDA
        if (this->method == "cusolver" && this->world_nproc > 1)
        {
            this->parakSolve_cusolver(hs, psi, pes);
        }else 
    #endif
        if (this->kpar_lcao > 1
            && (this->method == "genelpa" || this->method == "elpa" || this->method == "scalapack_gvx" || this->method == "lapack"
                || this->method == "ddla"))
        {
            this->parakSolve(hs, psi, pes, this->kpar_lcao, nspin);
        } else
    #endif
        if (this->kpar_lcao == 1)
        {
            const ModuleBase::DdlaContext* ddla_k = nullptr;
#ifdef __DDLA
            if (ddla != nullptr)
            {
                if (ddla == this->ddla_context && this->ddla_resident != nullptr && this->overlap_cutoff <= 0.0)
                {
                    resident = this->ddla_resident;
                    // A bind to another grid or backend replaces the handle;
                    // the matrices kept on the old one are freed first.
                    const Parallel_Blkcyclic& dist = this->ParaV->para_2d();
                    if (!ddla->is_bound() || ddla->ictxt() != dist.ictxt() || ddla->on_gpu() != this->use_gpu)
                    {
                        resident->release();
                    }
                }
                ddla->bind(this->ParaV->para_2d(), this->use_gpu);
                ddla_k = ddla;
            }
#endif
            /// Loop over k points for solve Hamiltonian to eigenpairs(eigenvalues and eigenvectors).
            for (int ik = 0; ik < psi.get_nk(); ++ik)
            {
                /// H(k) and S(k) are all the eigensolvers need from the Hamiltonian
                ModuleBase::MatrixBlock<TK> hk, sk;
                hs.hs_at_k(ik, hk, sk);

                /// find psi pointer for each k point
                psi.fix_k(ik);

                /// solve eigenvector and eigenvalue for H(k)
                double* eigenvalues = &pes->ekb(ik, 0);
                this->hamiltSolvePsiK(hk, sk, psi, eigenvalues, ik, nullptr, ddla_k, resident);
            }
        }
        else
        {
            ModuleBase::WARNING_QUIT("HSolverLCAO::solve",
                                     "This method and KPAR setting is not supported for lcao basis in ABACUS!");
        }

        elecstate::calculate_weights(pes->ekb,
                                     pes->wg,
                                     pes->klist,
                                     pes->eferm,
                                     pes->f_en,
                                     pes->nelec_spin,
                                     this->nbands,
                                     pes->skip_weights);

        elecstate::calEBand(pes->ekb, pes->wg, pes->f_en);
        // ks_solver ddla: the density matrix on the handle of the solve, now on
        // the grid of psi (after kpar pools too); ScaLAPACK otherwise.
        const ModuleBase::DdlaContext* ddla_dm = nullptr;
#ifdef __DDLA
        if (ddla != nullptr)
        {
            ddla->bind(this->ParaV->para_2d(), this->use_gpu);
            ddla_dm = ddla;
        }
#endif
#ifdef __DDLA
        if (resident != nullptr)
        {
            // Only the k-point blocks of the density matrix are copied to the host.
            module_dm::dm_from_psi(this->ParaV, pes->wg, resident->eigenvectors(), dm);
        }
        else
#endif
        {
        module_dm::dm_from_psi(this->ParaV, pes->wg, psi, dm, ddla_dm);
        }
        dm.cal_dmr(-1);
        if (!skip_charge)
        {
            dm2rho(dm.get_dmr_vec(), nspin, &chr, this->nelec, omega, false);
        }
    }
    else if (this->method == "pexsi")
    {
#ifdef __PEXSI // other purification methods should follow this routine
        DiagoPexsi<TK> pe(ParaV, nspin, this->nlocal, this->nelec, this->world_nproc);
        for (int ik = 0; ik < psi.get_nk(); ++ik)
        {
            psi.fix_k(ik);
            ModuleBase::MatrixBlock<TK> hk, sk;
            hs.hs_at_k(ik, hk, sk);
            // solve eigenvector and eigenvalue for H(k)
            pe.diag(hk, sk, psi, nullptr);
        }
        auto _pes = dynamic_cast<elecstate::ElecStateLCAO<TK>*>(pes);
        pes->f_en.eband = pe.totalFreeEnergy;
        // maybe eferm could be dealt with in the future
        _pes->dm2rho(pe.DM, pe.EDM, &dm, omega);
#endif
    }

    ModuleBase::timer::end("HSolverLCAO", "solve");
    return;
}

template <typename T>
void HSolverLCAO<T>::hamiltSolvePsiK(ModuleBase::MatrixBlock<T>& hk,
                                    ModuleBase::MatrixBlock<T>& sk,
                                    psi::Psi<T>& psi,
                                    double* eigenvalue,
                                    const int kpoint,
                                    const Parallel_Blkcyclic* pool,
                                    const ModuleBase::DdlaContext* ddla,
                                    DdlaResidency<T>* resident)
{
    ModuleBase::TITLE("HSolverLCAO", "hamiltSolvePsiK");
    ModuleBase::timer::start("HSolverLCAO", "hamiltSolvePsiK");

#ifdef __DDLA
    if (this->method == "ddla" && this->overlap_cutoff <= 0.0)
    {
        DiagoDdla<T> solver(*ddla, this->nlocal, this->nbands);
        if (resident != nullptr)
        {
            solver.diag(hk, sk, kpoint, *resident, psi, eigenvalue);
        }
        else
        {
            solver.diag(hk, sk, psi, eigenvalue);
        }
        ModuleBase::timer::end("HSolverLCAO", "hamiltSolvePsiK");
        return;
    }
#endif

    const LcaoDiagOptions options{this->method, this->nlocal, this->nbands, this->use_gpu, pool, true, ddla};
    if (this->overlap_cutoff > 0.0)
    {
        bool report = this->world_rank == 0;
        if (pool != nullptr)
        {
            report = pool->irproc() == 0 && pool->icproc() == 0;
        }
#ifdef __CUDA
        if (this->method == "cusolver")
        {
            report = true; // the GPU assigned to this k point owns the serial solve
        }
#endif
        std::ostream* log = report ? &std::cout : nullptr;
        diag_sk_cut(hk, sk, psi, eigenvalue, options, kpoint, this->overlap_cutoff, log);
    }
    else
    {
        diag_lcao(hk, sk, psi, eigenvalue, options);
    }

    ModuleBase::timer::end("HSolverLCAO", "hamiltSolvePsiK");
}

template <typename T>
void HSolverLCAO<T>::parakSolve(HSMatrix<T>& hs,
                                        psi::Psi<T>& psi,
                                        elecstate::ElecState* pes,
                                        const int kpar,
                                        const int nspin)
{
#ifdef __MPI
    ModuleBase::timer::start("HSolverLCAO", "parakSolve");
    Parallel_K2D<T> k2d;
    k2d.set_kpar(kpar);
    int nbands = this->ParaV->get_nbands();
    int nks = psi.get_nk();
    int nrow = this->ParaV->para_2d().nrglb();
    int nb2d = this->ParaV->para_2d().nb();
    k2d.set_para_env(psi.get_nk(), nrow, nb2d, this->world_nproc, this->world_rank, nspin);
    /// set psi_pool
    const int zero = 0;
    int coord_col = k2d.get_p2D_pool()->icproc();
    const int pool_grid_cols = k2d.get_p2D_pool()->ncproc();
    int ncol_bands_pool = numroc_(&(nbands), &(nb2d), &coord_col, &zero, &pool_grid_cols);
#ifdef __DDLA
    // One LibDDLA handle on the process grid of this k-point pool serves all of
    // its k points; it is released before the pool grid.
    ModuleBase::DdlaContext pool_ddla;
    if (this->method == "ddla")
    {
        pool_ddla.bind(*k2d.get_p2D_pool(), this->use_gpu);
    }
#endif
    /// Loop over k points for solve Hamiltonian to charge density
    for (int ik = 0; ik < k2d.get_pKpoints()->get_max_nks_pool(); ++ik)
    {
        // if nks is not equal to the number of k points in the pool
        std::vector<int> ik_kpar;
        int ik_avail = 0;
        for (int i = 0; i < k2d.get_kpar(); i++)
        {
            if (ik + k2d.get_pKpoints()->startk_pool[i] < nks && ik < k2d.get_pKpoints()->nks_pool[i])
            {
                ik_avail++;
            }
        }
        if (ik_avail == 0)
        {
            ModuleBase::WARNING_QUIT("HSolverLCAO::solve", "ik_avail is 0!");
        }
        else
        {
            ik_kpar.resize(ik_avail);
            for (int i = 0; i < ik_avail; i++)
            {
                ik_kpar[i] = ik + k2d.get_pKpoints()->startk_pool[i];
            }
        }
        k2d.distribute_hsk(hs, ik_kpar, nrow);
        /// global index of k point
        int ik_global = ik + k2d.get_pKpoints()->startk_pool[k2d.get_my_pool()];
        const int pool_local_rows = k2d.get_p2D_pool()->nrloc();
        psi::Psi<T> psi_pool = psi::Psi<T>(1, ncol_bands_pool, pool_local_rows, pool_local_rows, true);
        ModuleBase::Memory::record("HSolverLCAO::psi_pool", nrow * ncol_bands_pool * sizeof(T));
        if (ik_global < psi.get_nk() && ik < k2d.get_pKpoints()->nks_pool[k2d.get_my_pool()])
        {
            /// local psi in pool
            psi_pool.fix_k(0);
            ModuleBase::MatrixBlock<T> hk_pool = ModuleBase::MatrixBlock<T>{k2d.hk_pool.data(),
                                                                            (size_t)k2d.get_p2D_pool()->nrloc(),
                                                                            (size_t)k2d.get_p2D_pool()->ncloc(),
                                                                            k2d.get_p2D_pool()->desc()};
            ModuleBase::MatrixBlock<T> sk_pool = ModuleBase::MatrixBlock<T>{k2d.sk_pool.data(),
                                                                            (size_t)k2d.get_p2D_pool()->nrloc(),
                                                                            (size_t)k2d.get_p2D_pool()->ncloc(),
                                                                            k2d.get_p2D_pool()->desc()};
            const ModuleBase::DdlaContext* pool_context = nullptr;
#ifdef __DDLA
            if (this->method == "ddla") { pool_context = &pool_ddla; }
#endif
            double* eigenvalues = &pes->ekb(ik_global, 0);
            const auto* pool = k2d.get_p2D_pool();
            this->hamiltSolvePsiK(hk_pool, sk_pool, psi_pool, eigenvalues, ik_global, pool, pool_context, nullptr);
        }
        MPI_Barrier(MPI_COMM_WORLD);
        ModuleBase::timer::start("HSolverLCAO", "collect_psi");
        for (int ipool = 0; ipool < ik_kpar.size(); ++ipool)
        {
            int source = k2d.get_pKpoints()->get_startpro_pool(ipool);
            MPI_Bcast(&(pes->ekb(ik_kpar[ipool], 0)), nbands, MPI_DOUBLE, source, MPI_COMM_WORLD);
            constexpr int DESCRIPTOR_ENTRY_COUNT = 9;
            int desc_pool[DESCRIPTOR_ENTRY_COUNT];
            const int* const pool_descriptor = k2d.get_p2D_pool()->desc();
            std::copy(pool_descriptor, pool_descriptor + DESCRIPTOR_ENTRY_COUNT, desc_pool);
            if (k2d.get_my_pool() != ipool)
            {
                desc_pool[1] = -1;
            }
            psi.fix_k(ik_kpar[ipool]);
            Cpxgemr2d(nrow,
                      nbands,
                      psi_pool.get_pointer(),
                      1,
                      1,
                      desc_pool,
                      psi.get_pointer(),
                      1,
                      1,
                      const_cast<int*>(k2d.get_p2D_global()->desc()),
                      k2d.get_p2D_global()->ictxt());
        }
        MPI_Barrier(MPI_COMM_WORLD);
        ModuleBase::timer::end("HSolverLCAO", "collect_psi");
    }
#ifdef __DDLA
    pool_ddla.release();
#endif
    k2d.unset_para_env();
    ModuleBase::timer::end("HSolverLCAO", "parakSolve");
#endif
}

#if defined (__MPI) && defined (__CUDA)
template <typename T>
void HSolverLCAO<T>::parakSolve_cusolver(HSMatrix<T>& hs,
                                            psi::Psi<T>& psi,
                                            elecstate::ElecState* pes)
{
    ModuleBase::timer::start("HSolverLCAO", "parakSolve");
    // GPU device is already bound by DeviceContext::init() in read_input.cpp
    auto& dev_ctx = base_device::DeviceContext::instance();
    const int local_rank = dev_ctx.get_local_rank();
    const int device_count = dev_ctx.get_device_count();

    const int world_rank = this->world_rank;
    const int world_size = this->world_nproc;

    // Determine if this process is active (assigned a dedicated GPU)
    // We enforce 1 process per GPU by checking local_rank < device_count.
    bool is_active = (local_rank < device_count);
    int is_active_int = is_active ? 1 : 0;

    std::vector<int> all_local_ranks(world_size);
    std::vector<int> all_is_active(world_size);

    MPI_Allgather(&local_rank, 1, MPI_INT, 
                  all_local_ranks.data(), 1, MPI_INT, MPI_COMM_WORLD);
    MPI_Allgather(&is_active_int, 1, MPI_INT, 
                  all_is_active.data(), 1, MPI_INT, MPI_COMM_WORLD);

    int total_active_ranks = 0;
    int max_local_rank = 0;
    for (int i = 0; i < world_size; ++i) {
        if (all_is_active[i]) {
            total_active_ranks++;
            if(all_local_ranks[i] > max_local_rank) max_local_rank = all_local_ranks[i];
        }
    }

    // active_ranks will store the global ranks of all active processes across all nodes
    // The order of global ranks stored here determines the order in which they will be assigned to k-points.
    // The k-points will be distributed among these ranks in a round-robin fashion.
    // The purpose of setting the order is to ensure load balancing among nodes as much as possible
    std::vector<int> active_ranks;
    for(int r = 0; r <= max_local_rank; r++)
    {
        for(int j = 0; j < world_size; j++)
        {
            if(all_is_active[j] && all_local_ranks[j] == r)
            {
                active_ranks.push_back(j);
            }
        }
    }
    
    const int nks = psi.get_nk();  // total number of k points
    const int nbands = this->ParaV->get_nbands();
    // Set the parallel storage scheme for the matrix and psi
    Parallel_Blkcyclic mat_para_global;    // store the info about how the origin matrix is distributed in parallel
    Parallel_Blkcyclic mat_para_local;     // store the info about how the matrix is distributed after collected from all processes
    Parallel_Blkcyclic psi_para_global;    // store the info about how the psi is distributed in parallel
    Parallel_Blkcyclic psi_para_local;     // store the info about how the psi is distributed before distributing to all processes

    MPI_Comm self_comm;  // the communicator that only contains the current process itself
    MPI_Comm_split(MPI_COMM_WORLD, world_rank, 0, &self_comm);
    int nrow = this->ParaV->para_2d().nrglb(); // number of rows in the global matrix
    int ncol = nrow;
    int nb2d = this->ParaV->para_2d().nb();      // block size for the 2D matrix distribution
    mat_para_global.init(nrow, ncol, nb2d, MPI_COMM_WORLD, false);
    psi_para_global.init(nrow, nbands, nb2d, MPI_COMM_WORLD, false);
    mat_para_local.init(nrow, ncol, nb2d, self_comm, false);
    psi_para_local.init(nrow, nbands, nb2d, self_comm, false);

    std::vector<T> hk_mat; // temporary storage for H(k) matrix collected from all processes
    std::vector<T> sk_mat; // temporary storage for S(k) matrix collected from all processes
    constexpr int DESCRIPTOR_ENTRY_COUNT = 9;
    constexpr int DESCRIPTOR_BLACS_CONTEXT_INDEX = 1;
    // In each iteration, we process total_active_ranks k-points.
    for(int ik_start = 0; ik_start < nks; ik_start += total_active_ranks)
    {
        int kpt_assigned = -1; // the k-point assigned to the current MPI process in this iteration
        // Compute and gather the hk and sk matrices distributed across different processes in parallel,
        // preparing for subsequent transfer to the GPU for computation.
        for(int ik = ik_start; ik < ik_start + total_active_ranks && ik < nks; ik++)
        {
            // `is_active` indicates whether this MPI process is assigned to compute the current k-point
            bool is_active = world_rank == active_ranks[ik % total_active_ranks];
            if (is_active)
            {
                kpt_assigned = ik;
                hk_mat.resize(nrow * ncol);
                sk_mat.resize(nrow * ncol);
            }
            ModuleBase::MatrixBlock<T> hk_2D, sk_2D;
            hs.hs_at_k(ik, hk_2D, sk_2D);
            int desc_tmp[DESCRIPTOR_ENTRY_COUNT];
            T* hk_local_ptr = hk_mat.data();
            T* sk_local_ptr = sk_mat.data();
            const int* const local_descriptor = mat_para_local.desc();
            std::copy(local_descriptor, local_descriptor + DESCRIPTOR_ENTRY_COUNT, desc_tmp);
            if( !is_active)
            {
                desc_tmp[DESCRIPTOR_BLACS_CONTEXT_INDEX] = -1;
            }

            Cpxgemr2d(nrow, ncol, hk_2D.p, 1, 1,
                      const_cast<int*>(mat_para_global.desc()),
                      hk_local_ptr, 1, 1, desc_tmp,
                      mat_para_global.ictxt());
            Cpxgemr2d(nrow, ncol, sk_2D.p, 1, 1,
                      const_cast<int*>(mat_para_global.desc()),
                      sk_local_ptr, 1, 1, desc_tmp,
                      mat_para_global.ictxt());
        }

        // diagonalize the Hamiltonian matrix using cusolver
        psi::Psi<T> psi_local{};
        if(kpt_assigned != -1)
        {
            psi_local.resize(1, nbands, nrow);
            ModuleBase::MatrixBlock<T> hk_local = ModuleBase::MatrixBlock<T>{
                    hk_mat.data(), (size_t)nrow, (size_t)ncol,
                    mat_para_local.desc()};
            ModuleBase::MatrixBlock<T> sk_local = ModuleBase::MatrixBlock<T>{
                    sk_mat.data(), (size_t)nrow, (size_t)ncol,
                    mat_para_local.desc()};
            double* eigenvalues = &pes->ekb(kpt_assigned, 0);
            this->hamiltSolvePsiK(hk_local, sk_local, psi_local, eigenvalues, kpt_assigned, nullptr, nullptr, nullptr);
        }

        // transfer the eigenvectors and eigenvalues to all processes
        for(int ik = ik_start; ik < ik_start + total_active_ranks && ik < nks; ik++)
        {
            int root = active_ranks[ik % total_active_ranks];
            MPI_Bcast(&(pes->ekb(ik, 0)), nbands, MPI_DOUBLE, root, MPI_COMM_WORLD);
            int desc_pool[DESCRIPTOR_ENTRY_COUNT];
            const int* const psi_local_descriptor = psi_para_local.desc();
            std::copy(psi_local_descriptor,
                      psi_local_descriptor + DESCRIPTOR_ENTRY_COUNT,
                      desc_pool);
            T* psi_local_ptr = nullptr;
            if (world_rank != root)
            {
                desc_pool[1] = -1;
            }else
            {
                psi_local_ptr = psi_local.get_pointer();
            }
            psi.fix_k(ik);
            Cpxgemr2d(nrow,
                      nbands,
                      psi_local_ptr,
                      1,
                      1,
                      desc_pool,
                      psi.get_pointer(),
                      1,
                      1,
                      const_cast<int*>(psi_para_global.desc()),
                      psi_para_global.ictxt());
        }
    }

    MPI_Comm_free(&self_comm);
    ModuleBase::timer::end("HSolverLCAO", "parakSolve");
}
#endif


template class HSolverLCAO<double>;
template class HSolverLCAO<std::complex<double>>;

} // namespace hsolver
