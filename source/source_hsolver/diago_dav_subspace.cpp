#include <algorithm>
#include "diago_dav_subspace.h"

#include "diago_iter_assist.h"

#include "source_base/module_device/device.h"
#include "source_base/parallel_cell.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/kernels/math_kernel_op.h"
#include "source_base/kernels/dsp/dsp_connector.h"
// #include "source_base/module_container/ATen/kernels/lapack.h"

#include <ATen/core/tensor_map.h>
#include <ATen/kernels/lapack.h>

#include "source_hsolver/kernels/hegvd_op.h"
#include "source_hsolver/diag_hs_para.h"
#include "source_hsolver/kernels/bpcg_kernel_op.h" // precondition_op

#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <type_traits>
#include <vector>

#ifdef __MPI
#include <mpi.h>
#include "source_base/parallel_comm.h"
#include "source_base/parallel_device.h"
#endif

using namespace hsolver;

template <typename T, typename Device>
Diago_DavSubspace<T, Device>::Diago_DavSubspace(const std::vector<Real>& precondition_in,
                                                const int& nband_in,
                                                const int& nbasis_in,
                                                const int& david_ndim_in,
                                                const double& diag_thr_in,
                                                const int& diag_nmax_in,
                                                const diag_comm_info& diag_comm_in,
                                                const int diag_subspace_in,
                                                const int diago_subspace_bs_in)
    : precondition(precondition_in), n_band(nband_in), dim(nbasis_in), nbase_x(nband_in * david_ndim_in),
      diag_thr(diag_thr_in), iter_nmax(diag_nmax_in), diag_comm(diag_comm_in),
        diag_subspace(diag_subspace_in), diago_subspace_bs(diago_subspace_bs_in)
{
    this->device = base_device::get_device_type(this->ctx);

    this->one = &one_;
    this->zero = &zero_;
    this->neg_one = &neg_one_;

    assert(david_ndim_in > 1);
    // Block ownership can be empty or uneven; use the actual communicator sum.
    ModuleBase::CommunicationDomain domain;
#ifdef __MPI
    domain.initialize(this->diag_comm.comm);
#endif
    const int global_dimension = domain.sum(this->dim);
    if (this->nbase_x >= global_dimension)
    {
        const std::string msg = "dav_subspace requires pw_diag_ndim x nbands = " + std::to_string(this->nbase_x)
                                + " plane-wave basis functions, but only " + std::to_string(global_dimension)
                                + " are available at this k-point. Increase ecutwfc, reduce nbands or "
                                + "pw_diag_ndim, or use another ks_solver (e.g. cg).";
        ModuleBase::WARNING_QUIT("Diago_DavSubspace", msg);
    }
    assert(diag_subspace >= 0 && diag_subspace < 3);

    // TODO: Added memory usage statistics

    const int local_storage = std::max(this->nbase_x * this->dim, 1);
    //<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<
    resmem_complex_op()(this->psi_in_iter, local_storage, "DAV::psi_in_iter");
    setmem_complex_op()(this->psi_in_iter, 0, this->nbase_x * this->dim);

    // the product of H and psi in the reduced psi set
    resmem_complex_op()(this->hpsi, local_storage, "DAV::hpsi");
    setmem_complex_op()(this->hpsi, 0, this->nbase_x * this->dim);

    // the product of S and psi in the reduced psi set
    resmem_complex_op()(this->spsi, local_storage, "DAV::spsi");
    setmem_complex_op()(this->spsi, 0, this->nbase_x * this->dim);

    // Hamiltonian on the reduced psi set
    resmem_complex_op()(this->hcc, this->nbase_x * this->nbase_x, "DAV::hcc");
    setmem_complex_op()(this->hcc, 0, this->nbase_x * this->nbase_x);

    // Overlap on the reduced psi set
    resmem_complex_op()(this->scc, this->nbase_x * this->nbase_x, "DAV::scc");
    setmem_complex_op()(this->scc, 0, this->nbase_x * this->nbase_x);

    // Eigenvectors
    resmem_complex_op()(this->vcc, this->nbase_x * this->nbase_x, "DAV::vcc");
    setmem_complex_op()(this->vcc, 0, this->nbase_x * this->nbase_x);
    //<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<

#if defined(__CUDA) || defined(__ROCM)
    if (this->device == base_device::GpuDevice)
    {
        resmem_real_op()(this->d_precondition, nbasis_in);
        syncmem_var_h2d_op()(this->d_precondition, this->precondition.data(), nbasis_in);
        resmem_complex_op()(this->d_scc, this->nbase_x * this->nbase_x);
        resmem_real_op()(this->d_eigenvalue, this->nbase_x);
    }
#endif
}

template <typename T, typename Device>
Diago_DavSubspace<T, Device>::~Diago_DavSubspace()
{
    delmem_complex_op()(this->psi_in_iter);

    delmem_complex_op()(this->hpsi);
    delmem_complex_op()(this->spsi);
    delmem_complex_op()(this->hcc);
    delmem_complex_op()(this->scc);
    delmem_complex_op()(this->vcc);

#if defined(__CUDA) || defined(__ROCM)
    if (this->device == base_device::GpuDevice)
    {
        delmem_real_op()(this->d_precondition);
        delmem_complex_op()(this->d_scc);
        delmem_real_op()(this->d_eigenvalue);
    }
#endif
}

template <typename T, typename Device>
int Diago_DavSubspace<T, Device>::diag_once(const HSOperator<T, Device>& op,
                                            T* psi_in,
                                            const int psi_in_dmax,
                                            Real* eigenvalue_in_hsolver,
                                            const std::vector<double>& ethr_band,
                                            const int ik)
{
    ModuleBase::timer::start("Diago_DavSubspace", "diag_once");
    const int matrix_ld = std::max(this->dim, 1);
    const int psi_ld = std::max(psi_in_dmax, 1);

    // the eigenvalues in dav iter
    std::vector<Real> eigenvalue_iter(this->nbase_x, 0.0);

    // convflag[m] = true if the m th band is convergent
    std::vector<bool> convflag(this->n_band, false);

    // unconv[m] store the number of the m th unconvergent band
    std::vector<int> unconv(this->n_band);

    // the dimension of the reduced psi set
    int nbase = 0;

    // the number of the unconvergent bands
    this->notconv = this->n_band;

    ModuleBase::timer::start("Diago_DavSubspace", "first");

    syncmem_complex_2d_op()(this->psi_in_iter, this->dim, psi_in, psi_in_dmax, this->dim, this->n_band);
    for (int m = 0; m < this->n_band; m++)
    {
        unconv[m] = m;
    }

    // compute h*psi_in_iter
    // NOTE: bands after the first n_band should yield zero
    // hpsi[:, 0:nbase_x] = H * psi_in_iter[:, 0:nbase_x]
    op.hpsi(this->psi_in_iter, this->hpsi, this->dim, this->notconv);

    // compute s*psi_in_iter
    // spsi[:, 0:nbase_x] = S * psi_in_iter[:, 0:nbase_x]
    op.spsi(this->psi_in_iter, this->spsi, this->dim, this->notconv);

    this->cal_elem(this->dim, nbase, this->notconv, this->psi_in_iter, this->spsi, this->hpsi, this->hcc, this->scc);

    this->diag_zhegvx(nbase, this->notconv, this->hcc, this->scc, this->nbase_x, &eigenvalue_iter, this->vcc);

    for (size_t m = 0; m < this->n_band; m++)
    {
        eigenvalue_in_hsolver[m] = eigenvalue_iter[m];
    }

    ModuleBase::timer::end("Diago_DavSubspace", "first");

    int dav_iter = 0;

    do
    {
        dav_iter++;

        this->cal_grad(op,
                       this->dim,
                       nbase,
                       this->notconv,
                       this->psi_in_iter,
                       this->hpsi,
                       this->spsi,
                       this->vcc,
                       unconv.data(),
                       &eigenvalue_iter,
                       ethr_band,
                       ik);

        if (this->notconv > 0)
        {
            this->cal_elem(this->dim,
                           nbase,
                           this->notconv,
                           this->psi_in_iter,
                           this->spsi,
                           this->hpsi,
                           this->hcc,
                           this->scc);

            this->diag_zhegvx(nbase, this->n_band, this->hcc, this->scc, this->nbase_x, &eigenvalue_iter, this->vcc);

            // check convergence and update eigenvalues
            ModuleBase::timer::start("Diago_DavSubspace", "check_update");

            this->notconv = 0;
            for (int m = 0; m < this->n_band; m++)
            {
                convflag[m] = (std::abs(eigenvalue_iter[m] - eigenvalue_in_hsolver[m]) < ethr_band[m]);

                if (!convflag[m])
                {
                    unconv[this->notconv] = m;
                    this->notconv++;
                }

                eigenvalue_in_hsolver[m] = eigenvalue_iter[m];
            }

            ModuleBase::timer::end("Diago_DavSubspace", "check_update");
        }

        if ((this->notconv == 0) || (nbase + this->notconv + 1 > this->nbase_x) || (dav_iter == this->iter_nmax))
        {
            ModuleBase::timer::start("Diago_DavSubspace", "last");

            // updata eigenvectors of Hamiltonian
            setmem_complex_op()(psi_in, 0, n_band * psi_in_dmax);

#ifdef __DSP
            ModuleBase::gemm_op_mt<T, Device>() // In order to not coding another whole template, using this method to
                                                // minimize the code change.
#else
            ModuleBase::gemm_op<T, Device>()
#endif
                ('N',
                 'N',
                 this->dim,
                 this->n_band,
                 nbase,
                 this->one,
                 this->psi_in_iter,
                 matrix_ld,
                 this->vcc,
                 this->nbase_x,
                 this->zero,
                 psi_in,
                 psi_ld);

            if (!this->notconv || (dav_iter == this->iter_nmax))
            {
                // overall convergence or last iteration: exit the iteration

                ModuleBase::timer::end("Diago_DavSubspace", "last");
                break;
            }
            else
            {
                // if the dimension of the reduced basis set is becoming too large,
                // then replace the first N (=nband) basis vectors with the current
                // estimate of the eigenvectors and set the basis dimension to N;

                // update this->psi_in_iter according to psi_in
                syncmem_complex_2d_op()(this->psi_in_iter, this->dim, psi_in, psi_in_dmax, this->dim, this->n_band);

                this->refresh(this->dim,
                              this->n_band,
                              nbase,
                              eigenvalue_in_hsolver,
                              this->psi_in_iter,
                              this->hpsi,
                              this->spsi,
                              this->hcc,
                              this->scc,
                              this->vcc);

                ModuleBase::timer::end("Diago_DavSubspace", "last");
            }
        }

    } while (true);

    ModuleBase::timer::end("Diago_DavSubspace", "diag_once");

    return dav_iter;
}

template <typename T, typename Device>
void Diago_DavSubspace<T, Device>::cal_grad(const HSOperator<T, Device>& op,
                                            const int& dim,
                                            const int& nbase,
                                            int& notconv,
                                            T* psi_iter,
                                            T* hpsi,
                                            T* spsi,
                                            T* vcc,
                                            int* unconv,
                                            const std::vector<Real>* eigenvalue_iter,
                                            const std::vector<double>& ethr_band,
                                            const int ik)
{
    ModuleBase::timer::start("Diago_DavSubspace", "cal_grad");
    const int matrix_ld = std::max(this->dim, 1);

    // Keep the full Ritz solution intact for output and restart, including when
    // every residual vanishes and there is no subsequent reduced solve.
    T* active_vcc = nullptr;
    resmem_complex_op()(active_vcc, this->nbase_x * notconv);
    std::vector<Real> active_eigenvalues(this->nbase_x, 0);
    for (int i = 0; i < notconv; ++i)
    {
        syncmem_complex_op()(active_vcc + i * this->nbase_x, vcc + unconv[i] * this->nbase_x, nbase);
        active_eigenvalues[i] = (*eigenvalue_iter)[unconv[i]];
    }

    if (notconv > 1){

#ifdef __DSP
    ModuleBase::gemm_op_mt<T, Device>()
#else
    ModuleBase::gemm_op<T, Device>()
#endif
                        ('N',
                         'N',
                         this->dim,
                         notconv,
                         nbase,
                         this->one,
                         hpsi,
                         matrix_ld,
                         active_vcc,
                         this->nbase_x,
                         this->zero,
                         psi_iter + (nbase) * this->dim,
                         matrix_ld);
    } else
    {

#ifdef __DSP
    ModuleBase::gemv_op_mt<T, Device>()
#else
    ModuleBase::gemv_op<T, Device>()
#endif
                        ('N',
                         this->dim,     // m: row of A
                         nbase,         // n: col of A
                         this->one,     // alpha
                         hpsi,          // A dim * nbase
                         matrix_ld,     // LDA: if(N) max(1,m)
                         active_vcc,           // X nbase
                         1,             // incx
                         this->zero,    // beta
                         psi_iter + (nbase) * this->dim,  // Y dim
                         1              // incy
                        );
    }

    // Form S*x before multiplying by lambda, so the coefficient matrix is not
    // rounded a second time before the matrix product.
    T *const ritz_spsi = hpsi + nbase * dim;
    if (notconv > 1){

#ifdef __DSP
        ModuleBase::gemm_op_mt<T, Device>()
#else
        ModuleBase::gemm_op<T, Device>()
#endif
            ('N', 'N', this->dim, notconv, nbase, this->one, spsi, matrix_ld, active_vcc, this->nbase_x, this->zero,
                ritz_spsi, matrix_ld);
    } else
    {
#ifdef __DSP
        ModuleBase::gemv_op_mt<T, Device>()
#else
        ModuleBase::gemv_op<T, Device>()
#endif
            ('N',
                this->dim,  // m: row of A
                nbase,      // n: col of A
                this->one,  // alpha
                spsi,       // A dim * nbase
                matrix_ld,  // LDA: if(N) max(1,m)
                active_vcc, // X nbase
                1,          // incx
                this->zero, // beta
                ritz_spsi,  // Y dim
                1           // incy
            );
    }

    delmem_complex_op()(active_vcc);

    // Estimate cancellation roundoff from the two actual residual terms. Their
    // norms track a rescaling of S, unlike an eigenvalue-only scale. The unused
    // H workspace holds S*x until the correction is formed below.
    // Only bands in the incoming unconv list are populated and queried below;
    // compaction retains a subset of that list, so all other entries stay unused.
    std::vector<double> residual_thresholds(this->n_band, 0.0);
    const bool reduce_norm = this->diag_comm.nproc > 1;
    for (int i = 0; i < notconv; ++i)
    {
        const int offset = i * dim;
        T *const hx = psi_iter + (nbase + i) * dim;
        T *const sx = ritz_spsi + offset;
        const Real h_squared = ModuleBase::dot_real_op<T, Device>()(dim, hx, hx, reduce_norm);
        const Real s_squared = ModuleBase::dot_real_op<T, Device>()(dim, sx, sx, reduce_norm);
        const double h_norm = std::sqrt(h_squared);
        const Real eigenvalue = active_eigenvalues[i];
        const double s_norm = std::abs(eigenvalue) * std::sqrt(s_squared);
        if (!std::isfinite(h_norm) || !std::isfinite(s_norm))
        {
            ModuleBase::WARNING_QUIT("Diago_DavSubspace::cal_grad", "Nonfinite Ritz residual term norm.");
        }
        const double roundoff = std::numeric_limits<Real>::epsilon() * (h_norm + s_norm);
        const double tiny_norm = std::max(1.0e-12, roundoff);
        const int band = unconv[i];
        residual_thresholds[band] = std::min(ethr_band[band], tiny_norm);
        const Real minus_eigenvalue = -eigenvalue;
        const Real unit = 1;
        ModuleBase::vector_add_vector_op<T, Device, Real>()(dim, hx, hx, unit, sx, minus_eigenvalue);
    }

    const auto residual_threshold = [&](const int band) { return residual_thresholds[band]; };

    const auto breakdown = [&](const int band, const Real residual, const Real direction,
                               const char* reason)
    {
        std::ostringstream message;
        message << std::setprecision(std::numeric_limits<Real>::max_digits10)
                << "Diago_DavSubspace::cal_grad: " << reason
                << "; band=" << band + 1 << ", k-point=";
        if (ik >= 0)
        {
            message << ik + 1 << " (1-based, pool-local k index)";
        }
        else
        {
            message << "n/a (operator without single-k context)";
        }
        message << ", eigenvalue=" << (*eigenvalue_iter)[band]
                << ", residual_norm=" << residual
                << ", residual_threshold=" << residual_threshold(band)
                << ", band_threshold=" << ethr_band[band]
                << ", direction_norm=" << direction
                << ", direction_min=" << std::numeric_limits<Real>::min()
                << ". The correction cannot be normalized safely.";
        ModuleBase::WARNING_QUIT("Diago_DavSubspace::cal_grad", message.str());
    };

    // The Ritz vectors are S-normalized. Check the unpreconditioned residual
    // before deciding that a correction is unnecessary.
    std::vector<Real> residual_norm(notconv, 0);
    int active = 0;
    for (int i = 0; i < notconv; ++i)
    {
        T* residual = psi_iter + (nbase + i) * dim;
        const Real norm = std::sqrt(ModuleBase::dot_real_op<T, Device>()(
            dim, residual, residual, this->diag_comm.nproc > 1));
        const int band = unconv[i];
        if (!std::isfinite(norm))
        {
            breakdown(band, norm, std::numeric_limits<Real>::quiet_NaN(), "nonfinite eigen-residual");
        }
        if (norm <= residual_threshold(band))
        {
            continue;
        }
        if (active != i)
        {
            syncmem_complex_op()(psi_iter + (nbase + active) * dim, residual, dim);
        }
        residual_norm[active] = norm;
        active_eigenvalues[active] = (*eigenvalue_iter)[band];
        unconv[active] = band;
        ++active;
    }
    notconv = active;
    if (notconv == 0)
    {
        ModuleBase::timer::end("Diago_DavSubspace", "cal_grad");
        return;
    }

    // Precondition section
#if defined(__CUDA) || defined(__ROCM)
    if (this->device == base_device::GpuDevice)
    {
        syncmem_var_h2d_op()(this->d_eigenvalue, active_eigenvalues.data(), notconv);
        precondition_op<T, Device>()(this->dim,
                                    psi_iter,
                                    nbase,
                                    notconv,
                                    d_precondition,
                                    this->d_eigenvalue);
    }
    else
#endif
    {
        precondition_op<T, Device>()(this->dim,
                                    psi_iter,
                                    nbase,
                                    notconv,
                                    this->precondition.data(),
                                    active_eigenvalues.data());
    }

    // Measure and validate before division. The same typed operations serve CPU
    // and GPU, and each norm includes all basis partitions in the pool.
    for (int i = 0; i < notconv; ++i)
    {
        T* direction = psi_iter + (nbase + i) * dim;
        const Real norm = std::sqrt(ModuleBase::dot_real_op<T, Device>()(
            dim, direction, direction, this->diag_comm.nproc > 1));
        if (!std::isfinite(norm) || norm < std::numeric_limits<Real>::min())
        {
            breakdown(unconv[i], residual_norm[i], norm, "unusable preconditioned direction");
        }
        ModuleBase::vector_div_constant_op<T, Device>()(dim, direction, direction, norm);
    }

    // update hpsi[:, nbase:nbase+notconv]
    // hpsi[:, nbase:nbase+notconv] = H * psi_iter[:, nbase:nbase+notconv]
    op.hpsi(psi_iter + nbase * dim, hpsi + nbase * this->dim, this->dim, notconv);
    op.spsi(psi_iter + nbase * dim, spsi + nbase * this->dim, this->dim, notconv);

    ModuleBase::timer::end("Diago_DavSubspace", "cal_grad");
    return;
}

template <typename T, typename Device>
void Diago_DavSubspace<T, Device>::cal_elem(const int& dim,
                                            int& nbase,
                                            const int& notconv,
                                            const T* psi_iter,
                                            const T* spsi,
                                            const T* hpsi,
                                            T* hcc,
                                            T* scc)
{
    ModuleBase::timer::start("Diago_DavSubspace", "cal_elem");
    const int matrix_ld = std::max(this->dim, 1);

    if (this->dim == 0)
    {
        const int contribution_size = this->nbase_x * notconv;
        T* const h_contribution = hcc + nbase * this->nbase_x;
        T* const s_contribution = scc + nbase * this->nbase_x;
        // GEMV does not overwrite its output when the local row count is zero.
        setmem_complex_op()(h_contribution, 0, contribution_size);
        setmem_complex_op()(s_contribution, 0, contribution_size);
    }

    if (notconv > 1){
#ifdef __DSP
    ModuleBase::gemm_op_mt<T, Device>()
#else
    ModuleBase::gemm_op<T, Device>()
#endif
        ('C',
         'N',
         nbase + notconv,
         notconv,
         this->dim,
         this->one,
         psi_iter,
         matrix_ld,
         &hpsi[nbase * this->dim],
         matrix_ld,
         this->zero,
         &hcc[nbase * this->nbase_x],
         this->nbase_x);

#ifdef __DSP
    ModuleBase::gemm_op_mt<T, Device>()
#else
    ModuleBase::gemm_op<T, Device>()
#endif
        ('C',
         'N',
         nbase + notconv,
         notconv,
         this->dim,
         this->one,
         psi_iter,
         matrix_ld,
         spsi + nbase * this->dim,
         matrix_ld,
         this->zero,
         &scc[nbase * this->nbase_x],
         this->nbase_x);

        } else {

#ifdef __DSP
    ModuleBase::gemv_op_mt<T, Device>()
#else
    ModuleBase::gemv_op<T, Device>()
#endif
        ('C',
         this->dim,                 // m: row of A
         nbase + notconv,          // n: col of A
         this->one,                // alpha
         psi_iter,                 // A dim * nbase
         matrix_ld,                // LDA: if(N) max(1,m)
         &hpsi[nbase * this->dim], // X nbase
         1,                        // incx
         this->zero,               // beta
         &hcc[nbase * this->nbase_x], // Y dim
         1                         // incy
        );
#ifdef __DSP
    ModuleBase::gemv_op_mt<T, Device>()
#else
    ModuleBase::gemv_op<T, Device>()
#endif
        ('C',
         this->dim,                 // m: row of A
         nbase + notconv,          // n: col of A
         this->one,                // alpha
         psi_iter,                 // A dim * nbase
         matrix_ld,                // LDA: if(N) max(1,m)
         spsi + nbase * this->dim, // X nbase
         1,                        // incx
         this->zero,               // beta
         &scc[nbase * this->nbase_x], // Y dim
         1                         // incy
        );

        }


#ifdef __MPI
    if (this->diag_comm.nproc > 1)
    {
#ifdef __DSP
        // Only on dsp hardware need an extra space to reduce data
        mtfunc::dsp_dav_subspace_reduce(hcc, scc, nbase, this->nbase_x, this->notconv, this->diag_comm.comm);
#else
        assert(this->diag_comm.comm == POOL_WORLD);
        const int offset = nbase * this->nbase_x;
        const int count = notconv * this->nbase_x;
        T* const h_contribution = hcc + offset;
        T* const s_contribution = scc + offset;
        Parallel_Common::reduce_dev<T, Device>(h_contribution, count, this->diag_comm.comm);
        Parallel_Common::reduce_dev<T, Device>(s_contribution, count, this->diag_comm.comm);
#endif
    }
#endif

    const size_t last_nbase = nbase; // init: last_nbase = 0
    nbase = nbase + notconv;

    ModuleBase::timer::end("Diago_DavSubspace", "cal_elem");
    return;
}

template <typename T, typename Device>
void Diago_DavSubspace<T, Device>::diag_zhegvx(const int& nbase,
                                               const int& nband,
                                               T* hcc,
                                               T* scc,
                                               const int& nbase_x,
                                               std::vector<Real>* eigenvalue_iter,
                                               T* vcc)
{
    ModuleBase::timer::start("Diago_DavSubspace", "diag_zhegvx");
    assert(nbase_x >= std::max(1, nbase));

    if (this->device == base_device::GpuDevice)
    {
#if defined(__CUDA) || defined(__ROCM)
        if (this->diag_comm.rank == 0)
        {
            syncmem_complex_op()(this->d_scc, scc, nbase * this->nbase_x);
            // plain if on a compile-time constant, for C++11 compatibility;
            // the dead branch is folded away and both branches are valid for
            // every instantiation of this class
            if (std::is_same<T, std::complex<float>>::value
                && std::is_same<Device, base_device::DEVICE_GPU>::value)
            {
                try
                {
                    ct::kernels::lapack_hegvd<T, ct_Device>()(nbase, this->nbase_x, this->hcc, this->d_scc, this->d_eigenvalue, this->vcc);
                }
                catch (const std::runtime_error&)
                {
                    ModuleBase::WARNING("Diago_DavSubspace",
                                        "single-precision subspace diagonalization failed; "
                                        "rebuilding the subspace matrices and retrying in double precision");
                    this->diag_zhegvx_dp_fallback(nbase, nband, eigenvalue_iter);
                }
            }
            else
            {
                ct::kernels::lapack_hegvd<T, ct_Device>()(nbase, this->nbase_x, this->hcc, this->d_scc, this->d_eigenvalue, this->vcc);
            }
            syncmem_var_d2h_op()((*eigenvalue_iter).data(), this->d_eigenvalue, this->nbase_x);
        }
#endif
    }
    else
    {
        if (this->diag_subspace == 0)
        {
            if (this->diag_comm.rank == 0)
            {
                std::vector<std::vector<T>> h_diag(nbase, std::vector<T>(nbase, *this->zero));
                std::vector<std::vector<T>> s_diag(nbase, std::vector<T>(nbase, *this->zero));

                for (size_t i = 0; i < nbase; i++)
                {
                    for (size_t j = 0; j < nbase; j++)
                    {
                        h_diag[i][j] = hcc[i * this->nbase_x + j];
                        s_diag[i][j] = scc[i * this->nbase_x + j];
                    }
                }
                hegvx_op<T, Device>()(this->ctx,
                                      nbase,
                                      this->nbase_x,
                                      this->hcc,
                                      this->scc,
                                      nband,
                                      (*eigenvalue_iter).data(),
                                      this->vcc);
                // reset:
                for (size_t i = 0; i < nbase; i++)
                {
                    for (size_t j = 0; j < nbase; j++)
                    {
                        hcc[i * this->nbase_x + j] = h_diag[i][j];
                        scc[i * this->nbase_x + j] = s_diag[i][j];
                    }

                    for (size_t j = nbase; j < this->nbase_x; j++)
                    {
                        hcc[i * this->nbase_x + j] = *this->zero;
                        hcc[j * this->nbase_x + i] = *this->zero;
                        scc[i * this->nbase_x + j] = *this->zero;
                        scc[j * this->nbase_x + i] = *this->zero;
                    }
                }
            }
        }
        else
        {
#ifdef __MPI
            std::vector<T> h_diag;
            std::vector<T> s_diag;
            std::vector<T> vcc_tmp;
            if (this->diag_comm.rank == 0)
            {
                h_diag.resize(nbase * nbase, *this->zero);
                s_diag.resize(nbase * nbase, *this->zero);
                vcc_tmp.resize(nbase * nbase, *this->zero);
                for (size_t i = 0; i < nbase; i++)
                {
                    for (size_t j = 0; j < nbase; j++)
                    {
                        h_diag[i * nbase + j] = hcc[i * this->nbase_x + j];
                        s_diag[i * nbase + j] = scc[i * this->nbase_x + j];
                    }
                }
            }
            diago_hs_para(h_diag.data(),
                          s_diag.data(),
                          nbase,
                          nband,
                          (*eigenvalue_iter).data(),
                          vcc_tmp.data(),
                          this->diag_comm.comm,
                          this->diag_subspace,
                          this->diago_subspace_bs);
            if (this->diag_comm.rank == 0)
            {
                for (size_t i = 0; i < nband; i++)
                {
                    for (size_t j = 0; j < nbase; j++)
                    {
                        vcc[i * this->nbase_x + j] = vcc_tmp[i * nbase + j];
                    }
                }
            }
#else
            std::cout << "Error: parallel diagonalization is not supported in serial mode." << std::endl;
            exit(1);
#endif
        }
    }

#ifdef __MPI
    if (this->diag_comm.nproc > 1)
    {
        // vcc: nbase * nband
        for (int i = 0; i < nband; i++)
        {
            T* const coefficients = vcc + i * this->nbase_x;
            Parallel_Common::bcast_dev<T, Device>(coefficients, nbase, this->diag_comm.comm, 0);
        }
        Parallel_Common::bcast_data((*eigenvalue_iter).data(), nband, this->diag_comm.comm, 0);
    }
#endif

    ModuleBase::timer::end("Diago_DavSubspace", "diag_zhegvx");
    return;
}

// In single precision the Davidson subspace basis can become numerically
// rank-deficient: newly added directions are almost linear combinations of
// existing basis vectors at float32 resolution, so the generalized subspace
// solve aborts inside cuSOLVER when the overlap loses positive definiteness.
// Rebuild the subspace matrices from the current basis in double precision,
// drop the directions below a relative overlap-eigenvalue threshold
// (canonical orthogonalization), and solve the projected problem in the
// remaining well-conditioned span.
template <typename T, typename Device>
void Diago_DavSubspace<T, Device>::diag_zhegvx_dp_fallback(const int& nbase,
                                                           const int& nband,
                                                           std::vector<Real>* eigenvalue_iter)
{
#if defined(__CUDA) || defined(__ROCM)
    // plain if on a compile-time constant, for C++11 compatibility; the body
    // below is valid for every instantiation and is only executed in the
    // single-precision GPU case
    if (std::is_same<T, std::complex<float>>::value
        && std::is_same<Device, base_device::DEVICE_GPU>::value)
    {
    ModuleBase::timer::start("Diago_DavSubspace", "diag_zhegvx_dp_fallback");
    using T64 = std::complex<double>;
    const int nbx = this->nbase_x;

    // lift the current subspace basis and its H/S images to double precision;
    // the basis itself is kept, only the subspace matrices are rebuilt accurately
    ct::Tensor psi64 = ct::TensorMap(this->psi_in_iter, ct::DataTypeToEnum<T>::value,
                                     ct::DeviceType::GpuDevice, {nbase, this->dim}).cast<T64>();
    ct::Tensor hpsi64 = ct::TensorMap(this->hpsi, ct::DataTypeToEnum<T>::value,
                                      ct::DeviceType::GpuDevice, {nbase, this->dim}).cast<T64>();
    ct::Tensor spsi64 = ct::TensorMap(this->spsi, ct::DataTypeToEnum<T>::value,
                                      ct::DeviceType::GpuDevice, {nbase, this->dim}).cast<T64>();
    ct::Tensor hcc64(ct::DataType::DT_COMPLEX_DOUBLE, ct::DeviceType::GpuDevice, {nbx, nbx});
    ct::Tensor scc64(ct::DataType::DT_COMPLEX_DOUBLE, ct::DeviceType::GpuDevice, {nbx, nbx});
    ct::Tensor vcc64(ct::DataType::DT_COMPLEX_DOUBLE, ct::DeviceType::GpuDevice, {nbx, nbx});
    ct::Tensor hpp64(ct::DataType::DT_COMPLEX_DOUBLE, ct::DeviceType::GpuDevice, {nbx, nbx});
    ct::Tensor dmat64(ct::DataType::DT_COMPLEX_DOUBLE, ct::DeviceType::GpuDevice, {nbx, nbx});
    ct::Tensor emat64(ct::DataType::DT_COMPLEX_DOUBLE, ct::DeviceType::GpuDevice, {nbx, nbx});
    ct::Tensor ev64(ct::DataType::DT_DOUBLE, ct::DeviceType::GpuDevice, {nbx});
    ev64.zero();

    const T64 one64 = 1.0;
    const T64 zero64 = 0.0;
    ModuleBase::gemm_op<T64, Device>()('C', 'N', nbase, nbase, this->dim,
                                       &one64, psi64.data<T64>(), this->dim, hpsi64.data<T64>(), this->dim,
                                       &zero64, hcc64.data<T64>(), nbx);
    ModuleBase::gemm_op<T64, Device>()('C', 'N', nbase, nbase, this->dim,
                                       &one64, psi64.data<T64>(), this->dim, spsi64.data<T64>(), this->dim,
                                       &zero64, scc64.data<T64>(), nbx);

    // scc64 -> eigenvectors Q; heevd returns the overlap eigenvalues in ascending order
    ct::kernels::lapack_heevd<T64, ct_Device>()(nbase, scc64.data<T64>(), nbx, ev64.data<double>());
    std::vector<double> lam(nbase, 0.0);
    base_device::memory::synchronize_memory_op<double, base_device::DEVICE_CPU, Device>()(lam.data(), ev64.data<double>(), nbase);
    // truncation threshold: directions whose overlap eigenvalue is below
    // lambda_max * 1e-10 carry no numerically representable information and are
    // dropped; the 1e-30 floor covers a pathological all-zero overlap
    const double tau = std::max(std::abs(lam[nbase - 1]) * 1e-10, 1e-30);
    // count the leading degenerate directions
    int m0 = 0;
    while (m0 < nbase && lam[m0] <= tau)
    {
        m0++;
    }
    // well-conditioned dimension of the retained span
    const int m = nbase - m0;
    if (m < nband)
    {
        // the retained span cannot cover the requested bands, so there is
        // nothing meaningful left to solve
        ModuleBase::timer::end("Diago_DavSubspace", "diag_zhegvx_dp_fallback");
        ModuleBase::WARNING_QUIT("Diago_DavSubspace",
                                 "single-precision Davidson subspace is severely rank-deficient "
                                 "(well-conditioned dimension smaller than the number of bands)");
    }

    // H'' = Q_keep^H H Q_keep, with Q_keep the eigenvectors for lam > tau
    const T64* qkeep = scc64.data<T64>() + static_cast<size_t>(m0) * nbx;
    ModuleBase::gemm_op<T64, Device>()('N', 'N', nbase, m, nbase,
                                       &one64, hcc64.data<T64>(), nbx, qkeep, nbx,
                                       &zero64, vcc64.data<T64>(), nbx); // vcc64 holds H Q_keep for now
    ModuleBase::gemm_op<T64, Device>()('C', 'N', m, m, nbase,
                                       &one64, qkeep, nbx, vcc64.data<T64>(), nbx,
                                       &zero64, hpp64.data<T64>(), m);

    // the overlap in the Q_keep basis is diag(lam_keep), well conditioned by
    // construction, so the Cholesky factorization inside hegvd cannot fail
    std::vector<T64> dmat_h(static_cast<size_t>(m) * m, T64(0.0, 0.0));
    for (int j = 0; j < m; j++)
    {
        dmat_h[static_cast<size_t>(j) + static_cast<size_t>(j) * m] = lam[m0 + j];
    }
    const size_t dmat_len = static_cast<size_t>(m) * m;
    base_device::memory::synchronize_memory_op<T64, Device, base_device::DEVICE_CPU>()(dmat64.data<T64>(), dmat_h.data(),
                                                                                       dmat_len);
    ct::kernels::lapack_hegvd<T64, ct_Device>()(m, m, hpp64.data<T64>(), dmat64.data<T64>(), ev64.data<double>(),
                                                emat64.data<T64>());

    // Ritz coefficients in the original basis: C = Q_keep E[:, :nband]
    vcc64.zero();
    ModuleBase::gemm_op<T64, Device>()('N', 'N', nbase, nband, m,
                                       &one64, qkeep, nbx, emat64.data<T64>(), m,
                                       &zero64, vcc64.data<T64>(), nbx);

    // bring the results back to single precision
    const size_t nbase_nbx = static_cast<size_t>(nbase) * nbx;
    base_device::memory::cast_memory_op<T, T64, Device, Device>()(this->vcc, vcc64.data<T64>(), nbase_nbx);
    base_device::memory::cast_memory_op<Real, double, Device, Device>()(this->d_eigenvalue, ev64.data<double>(), nbx);

    ModuleBase::timer::end("Diago_DavSubspace", "diag_zhegvx_dp_fallback");
    }
#endif
    return;
}

template <typename T, typename Device>
void Diago_DavSubspace<T, Device>::refresh(const int& dim,
                                           const int& nband,
                                           int& nbase,
                                           const Real* eigenvalue_in_hsolver,
                                           //    const psi::Psi<T, Device>& psi,
                                           T* psi_iter,
                                           T* hpsi,
                                           T* spsi,
                                           T* hcc,
                                           T* scc,
                                           T* vcc)
{
    ModuleBase::timer::start("Diago_DavSubspace", "refresh");
    const int matrix_ld = std::max(this->dim, 1);

#ifdef __DSP
    ModuleBase::gemm_op_mt<T, Device>()
#else
    ModuleBase::gemm_op<T, Device>()
#endif
                        ('N',
                         'N',
                         this->dim,
                         nband,
                         nbase,
                         this->one,
                         this->hpsi,
                         matrix_ld,
                         this->vcc,
                         this->nbase_x,
                         this->zero,
                         psi_iter + nband * this->dim,
                         matrix_ld);

    // update hpsi
    syncmem_complex_op()(hpsi, psi_iter + nband * this->dim, this->dim * nband);

#ifdef __DSP
    ModuleBase::gemm_op_mt<T, Device>()
#else
    ModuleBase::gemm_op<T, Device>()
#endif
        ('N',
         'N',
         this->dim,
         nband,
         nbase,
         this->one,
         this->spsi,
         matrix_ld,
         this->vcc,
         this->nbase_x,
         this->zero,
         psi_iter + nband * this->dim,
         matrix_ld);

    // update spsi
    syncmem_complex_op()(spsi, psi_iter + nband * this->dim, this->dim * nband);

    nbase = nband;

    // set hcc/scc/vcc to 0
    setmem_complex_2d_op()(hcc, this->nbase_x, 0, nbase, nbase);
    setmem_complex_2d_op()(scc, this->nbase_x, 0, nbase, nbase);
    setmem_complex_2d_op()(vcc, this->nbase_x, 0, nbase, nbase);

    if (this->device == base_device::GpuDevice)
    {
#if defined(__CUDA) || defined(__ROCM)
        syncmem_var_h2d_op()(this->d_eigenvalue, eigenvalue_in_hsolver, nbase);
#endif
        refresh_hcc_scc_vcc_op<T, Device>()(nbase, hcc, scc, vcc, this->nbase_x, this->d_eigenvalue, this->one_);
    }
    else
    {
        for (int i = 0; i < nbase; i++)
        {
            hcc[i * this->nbase_x + i] = eigenvalue_in_hsolver[i];
            scc[i * this->nbase_x + i] = this->one[0];
            vcc[i * this->nbase_x + i] = this->one[0];
        }
    }
    ModuleBase::timer::end("Diago_DavSubspace", "refresh");

    return;
}

template <typename T, typename Device>
int Diago_DavSubspace<T, Device>::diag(const HSOperator<T, Device>& op,
                                       T* psi_in,
                                       const int psi_in_dmax,
                                       Real* eigenvalue_in_hsolver,
                                       const std::vector<double>& ethr_band,
                                       const bool& scf_type)
{
    return this->diag(op, psi_in, psi_in_dmax, eigenvalue_in_hsolver, ethr_band, scf_type, -1);
}

template <typename T, typename Device>
int Diago_DavSubspace<T, Device>::diag(const HSOperator<T, Device>& op,
                                       T* psi_in,
                                       const int psi_in_dmax,
                                       Real* eigenvalue_in_hsolver,
                                       const std::vector<double>& ethr_band,
                                       const bool& scf_type,
                                       const int ik)
{
    /// record the times of trying iterative diagonalization
    this->notconv = 0;

    int sum_iter = 0;
    int ntry = 0;

    do
    {

        sum_iter += this->diag_once(op, psi_in, psi_in_dmax, eigenvalue_in_hsolver, ethr_band, ik);

        ++ntry;

    } while (this->test_exit_cond(ntry, this->notconv, scf_type));

    if (notconv > std::max(5, this->n_band / 4))
    {
        std::cout << "\n notconv = " << this->notconv;
        std::cout << "\n Diago_DavSubspace::diag', too many bands are not converged! \n";
    }

    return sum_iter;
}

template <typename T, typename Device>
bool Diago_DavSubspace<T, Device>::test_exit_cond(const int& ntry, const int& notconv, const bool& scf)
{
    // scf = true; // scf
    // scf = false; // nscf

    // If ntry <=5, try to do it better, if ntry > 5, exit.
    const bool f1 = (ntry <= 5);

    // In non-self consistent calculation, do until totally converged.
    const bool f2 = ((!scf && (notconv > 0)));

    // if self consistent calculation, if not converged > 5
    const bool f3 = ((scf && (notconv > 5)));

    return (f1 && (f2 || f3));
}

namespace hsolver
{

template class Diago_DavSubspace<std::complex<float>, base_device::DEVICE_CPU>;
template class Diago_DavSubspace<std::complex<double>, base_device::DEVICE_CPU>;

#if ((defined __CUDA) || (defined __ROCM))
template class Diago_DavSubspace<std::complex<float>, base_device::DEVICE_GPU>;
template class Diago_DavSubspace<std::complex<double>, base_device::DEVICE_GPU>;
#endif

#ifdef __LCAO
template class Diago_DavSubspace<double, base_device::DEVICE_CPU>;

#if ((defined __CUDA) || (defined __ROCM))
template class Diago_DavSubspace<double, base_device::DEVICE_GPU>;
#endif

#endif
} // namespace hsolver
