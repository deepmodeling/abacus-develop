#include "diago_lobpcg.h"
#include "lobpcg_internal.h"
#include "dense_eigensolver.h"
#include "source_base/kernels/math_kernel_op.h"
#include "source_base/memory_recorder.h"
#include "source_base/module_container/ATen/kernels/memory.h"
#include "source_base/parallel_device.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <random>
#include <type_traits>
#include <utility>

namespace hsolver
{
using lobpcg_internal::host_tensor;
using lobpcg_internal::host_tensor_cast_or_view;

/// Store the caller configuration and allocate Device wavefunction and host RR workspaces.
template <typename T, typename Device>
DiagoLOBPCG<T, Device>::DiagoLOBPCG(const Real* precondition,
    const int nband,
    const int ndim,
    const int nmax,
    const LobpcgBasisLayout& layout,
    const diag_comm_info& comm,
    const int para_rr_method,
    const int para_rr_block_size,
    const bool use_overlap,
    const LobpcgLocking locking,
    dense::ParallelDenseEigensolver& rr_solver,
    dense::GpuDenseEigensolver& gpu_rr_solver)
    : n_band_(nband), n_dim_(ndim), n_max_(nmax), layout_(layout), comm_(comm), para_rr_method_(para_rr_method),
      para_rr_bs_(para_rr_block_size), use_overlap_(use_overlap), locking_(locking), rr_solver_(rr_solver),
      gpu_rr_solver_(gpu_rr_solver), algebra_(comm)
{
    if (n_max_ < n_band_)
    {
        ModuleBase::WARNING_QUIT("DiagoLOBPCG", "LOBPCG block must contain all requested bands.");
    }
    r_type_ = ct::DataTypeToEnum<Real>::value;
    t_type_ = ct::DataTypeToEnum<T>::value;
    device_type_ = ct::DeviceTypeToEnum<Device>::value;

    prec_ = ct::Tensor(r_type_, device_type_, {n_dim_});
    syncmem_var_h2d_op()(prec_.data<Real>(), precondition, n_dim_);
    allocate_workspace();
}

/// Record the final owned algebra workspace capacity before its buffers are released.
template <typename T, typename Device>
DiagoLOBPCG<T, Device>::~DiagoLOBPCG()
{
    const std::size_t host_bytes = algebra_.storage_bytes(ct::DeviceType::CpuDevice);
    ModuleBase::Memory::record("LOBPCG::algebra", host_bytes, false);
#if defined(__CUDA) || defined(__ROCM)
    const std::size_t device_bytes = algebra_.storage_bytes(ct::DeviceType::GpuDevice);
    ModuleBase::Memory::record_gpu("LOBPCG::algebra", device_bytes, false);
#endif
}

// Entry and generalized iteration.
/// Solve H X = S X Lambda by generalized RR in [X,P,W], with prefix locking and failure-only repair.
template <typename T, typename Device>
bool DiagoLOBPCG<T, Device>::diag(const HSOperator<T, Device>& op,
    T* psi_in,
    const int ld_psi,
    Real* eigenvalue_in,
    const double tolerance,
    const int max_iter,
    const std::vector<double>& ethr_band)
{
    ModuleBase::timer::Scope timer("DiagoLOBPCG", "diag");
    iterations_ = 0;
    error_message_.clear();

    double global_dim = static_cast<double>(layout_.npw) * layout_.npol;
#ifdef __MPI
    if (comm_.nproc > 1)
    {
        Parallel_Common::reduce_data(&global_dim, 1, comm_.comm);
    }
#endif
    // A full [X,P,W] block needs at least 3*n_max_ physical rows; trim only optional buffer bands.
    if (3 * n_max_ > global_dim)
    {
        if (n_band_ > static_cast<int>(global_dim) / 3)
        {
            ModuleBase::WARNING_QUIT("DiagoLOBPCG::diag", "The requested bands cannot form a full-rank LOBPCG space.");
        }
        n_max_ = static_cast<int>(global_dim) / 3;
        allocate_workspace();
    }

    // Register optional labels in a common order across pools with different iteration paths.
    const char* optional_work[] = {"LOBPCG::rotation_coefficients",
        "LOBPCG::retained",
        "LOBPCG::cache_work",
        "LOBPCG::p_work",
        "LOBPCG::recovery_reference",
        "LOBPCG::ortho_work",
        "LOBPCG::basis_scratch"};
    for (const char* name : optional_work)
    {
        ModuleBase::Memory::record(name, 0, false);
    }
#if defined(__CUDA) || defined(__ROCM)
    ModuleBase::Memory::record_gpu("LOBPCG::cache_work", 0, false);
    ModuleBase::Memory::record_gpu("LOBPCG::basis_scratch", 0, false);
#endif

    // 1. Prepare X, then obtain its initial Ritz pairs and residual.
    std::fill(needs_search_.begin(), needs_search_.end(), true);
    initialize(psi_in, ld_psi);
    SerialGvWorkspace serial_workspace;
    ProjectionCache cache;
    bool initially_exact = true;
    { // Initial RR: retain its XX projection and release the temporary coefficients and norms.
        const VectorImages initial = basis_images(0);
        if (use_overlap_)
        {
            op.spsi(initial.x, initial.sx, n_dim_, n_max_);
            project_padding(initial.sx, n_max_);
        }
        op.hpsi(initial.x, initial.hx, n_dim_, n_max_);
        project_padding(initial.hx, n_max_);
        ct::Tensor k = host_tensor<Wide>(0, Wide(0));
        ct::Tensor g = host_tensor<Wide>(0, Wide(0));
        form_projected_matrices(initial, n_max_, nullptr, k, g);
        ModuleBase::Memory::record("LOBPCG::K", k.buffer().GetAllocatedBytes(), false);
        ModuleBase::Memory::record("LOBPCG::G", g.buffer().GetAllocatedBytes(), false);
        if (!solve_projected(k, g, n_max_, n_max_, serial_workspace))
        {
            ModuleBase::WARNING_QUIT("DiagoLOBPCG::diag", error_message_);
        }
        std::copy_n(e_red_.data<Real>(), n_max_, eig_.data<Real>());
        const int coefficient_count = n_max_ * n_max_;
        const ct::Tensor coefficients = host_tensor_cast_or_view<Wide>(ritz_coefficients_.data<T>(), coefficient_count);
        ModuleBase::Memory::record("LOBPCG::Cx", coefficients.buffer().GetAllocatedBytes(), false);
        const T* prepared = prepare_rotation_coefficients(coefficients);
        rotate_images(initial, n_max_, n_max_, prepared, initial, evec_.data<T>());
        // In the Ritz basis, X^H H X = diag(eig) and X^H S X = I.
        // Float rotations use the stored vectors for the first expanded projection.
        if (std::is_same<T, Wide>::value)
        {
            cache.columns = n_max_;
            cache.k = std::move(k);
            cache.g = std::move(g);
            if (comm_.rank == 0)
            {
                cache.k.zero();
                cache.g.zero();
                for (int i = 0; i < n_max_; ++i)
                {
                    cache.k.template data<Wide>()[i + i * n_max_] = eig_.data<Real>()[i];
                    cache.g.template data<Wide>()[i + i * n_max_] = Wide(1);
                }
            }
        }
        // R = HX - SX*Lambda. Exclude roundoff-only directions before normalizing W;
        // if every requested residual vanishes, these Ritz pairs already solve H/S.
        // With no initial P, store the residual directly in the first W block.
        T* residual = basis_images(n_max_).x;
        form_residual(initial, n_max_, 0, eig_.data<Real>(), residual);
        ct::Tensor residual_norm_squared = host_tensor<Real>(n_max_, Real(0));
        for (int i = 0; i < n_max_; ++i)
        {
            const T* column = residual + i * n_dim_;
            const Real norm = nrm2_op_(n_dim_, column, 1);
            residual_norm_squared.data<Real>()[i] = norm * norm;
        }
#ifdef __MPI
        if (comm_.nproc > 1)
        {
            Parallel_Common::reduce_data(residual_norm_squared.data<Real>(), n_max_, comm_.comm);
        }
#endif
        for (int i = 0; i < n_max_; ++i)
        {
            const Real norm = std::sqrt(residual_norm_squared.data<Real>()[i]);
            const Real scale = std::max(static_cast<Real>(1), std::abs(eig_.data<Real>()[i]));
            const Real roundoff = static_cast<Real>(32) * std::numeric_limits<Real>::epsilon() * scale;
            if (i < n_band_)
            {
                initially_exact = initially_exact && norm <= roundoff;
            }
            if (norm <= roundoff)
            {
                T* column = residual + i * n_dim_;
                setmem_complex_op()(column, zero_, n_dim_);
            }
        }
    } // End initial RR and roundoff-residual filtering.
    // All requested residuals are roundoff-sized: return these Ritz pairs without constructing W.
    if (initially_exact)
    {
        write_results(psi_in, ld_psi, eigenvalue_in);
        return true;
    }
    const bool soft = locking_ == LobpcgLocking::Soft;
    int first_active = 0;
    int first_w = n_max_;
    int n_w = build_search(op, 0, n_max_, n_max_);
    if (n_w <= 0)
    {
        error_message_ = "No nonzero initial search directions.";
        ModuleBase::WARNING_QUIT("DiagoLOBPCG::diag", error_message_);
    }
    int working_columns = n_max_ + n_w;

    ct::Tensor eig_prev(eig_);
    ct::Tensor tol_band = host_tensor<Real>(n_max_, static_cast<Real>(tolerance));
    for (int i = 0; i < n_band_ && i < static_cast<int>(ethr_band.size()); ++i)
    {
        tol_band.data<Real>()[i] = static_cast<Real>(ethr_band[i]);
    }

    for (int iter = 0; iter < max_iter; ++iter)
    {
        iterations_ = iter + 1;
        // 2. Apply H to new W and assemble the current K/G pair.
        if (n_w > 0)
        {
            const VectorImages search = basis_images(first_w);
            op.hpsi(search.x, search.hx, n_dim_, n_w);
            project_padding(search.hx, n_w);
        }
        const int rr_off = soft ? 0 : first_active;
        int rr_dim = working_columns - rr_off;
        const int x_columns = n_max_ - rr_off;
        const VectorImages rr = basis_images(rr_off);
        ct::Tensor projected = host_tensor<Wide>(0, Wide(0));
        ct::Tensor gram = host_tensor<Wide>(0, Wide(0));
        form_projected_matrices(rr, rr_dim, &cache, projected, gram);
        ModuleBase::Memory::record("LOBPCG::K", projected.buffer().GetAllocatedBytes(), false);
        ModuleBase::Memory::record("LOBPCG::G", gram.buffer().GetAllocatedBytes(), false);
        // 3. Solve generalized RR; only actual failure enters recovery.
        if (!solve_projected(projected, gram, rr_dim, x_columns, serial_workspace))
        {
            // Release stale projections while retaining reusable scratch capacity.
            cache.columns = 0;
            cache.k = host_tensor<Wide>(0, Wide(0));
            cache.g = host_tensor<Wide>(0, Wide(0));
            if (!recover_projected(op, rr, working_columns, x_columns, projected, gram, serial_workspace))
            {
                ModuleBase::WARNING_QUIT("DiagoLOBPCG::diag", error_message_);
            }
            rr_dim = working_columns - rr_off;
        }
        // 4. Decide convergence from Ritz values before updating the physical basis.
        Real* active_eigenvalues = eig_.data<Real>() + rr_off;
        std::copy_n(e_red_.data<Real>(), x_columns, active_eigenvalues);
        const int coefficient_count = rr_dim * x_columns;
        const ct::Tensor coefficients = host_tensor_cast_or_view<Wide>(ritz_coefficients_.data<T>(), coefficient_count);
        ModuleBase::Memory::record("LOBPCG::Cx", coefficients.buffer().GetAllocatedBytes(), false);
        const bool converged = lock_converged(eig_prev, tol_band, first_active);
        if (converged || iter + 1 == max_iter)
        {
            // The last RR needs only X for the caller, with no next-step H/S images.
            const VectorImages vectors = {rr.x, nullptr, nullptr};
            const T* prepared = prepare_rotation_coefficients(coefficients);
            rotate_images(vectors, rr_dim, x_columns, prepared, vectors, evec_.data<T>());
            if (converged)
            {
                write_results(psi_in, ld_psi, eigenvalue_in);
                return true;
            }
            break;
        }

        // 5. Update X and the selected P together, applying one transform to each H/S image.
        const int active_columns = n_max_ - first_active;
        const int n_p = update_basis(rr, rr_dim, x_columns, active_columns, coefficients, gram);
        // 6. Retain X/P projections from K/G and coefficients in the preceding basis.
        const int first_retained = soft ? 0 : x_columns - active_columns;
        const int retained_columns = x_columns - first_retained;
        const Real* retained_values = active_eigenvalues + first_retained;
        // Prefix projection can fill the old-X rows of C_P.
        const int p_zero_prefix = x_columns == active_columns ? x_columns : 0;
        retain_pair(projected,
            gram,
            rr_dim,
            coefficients,
            first_retained,
            retained_columns,
            n_p,
            retained_values,
            p_zero_prefix,
            cache);
        first_w = n_max_ + n_p;

        // 7. Form compact U residuals directly in the next W block, then precondition them.
        const VectorImages search_ritz = basis_images(first_active);
        const Real* search_values = eig_.data<Real>() + first_active;
        T* residual = basis_images(first_w).x;
        form_residual(search_ritz, active_columns, first_active, search_values, residual);
        n_w = build_search(op, first_active, active_columns, first_w);
        if (n_w == 0 && n_p == 0)
        {
            error_message_ = "No nonzero search or history directions remain.";
            write_results(psi_in, ld_psi, eigenvalue_in);
            ModuleBase::WARNING_QUIT("DiagoLOBPCG::diag", error_message_);
        }
        working_columns = n_max_ + n_p + n_w;
    }
    iterations_ = max_iter;
    for (int i = 0; i < n_band_; ++i)
    {
        if (!std::isfinite(eig_.data<Real>()[i]))
        {
            error_message_ = "Non-finite target Ritz eigenvalue.";
            ModuleBase::WARNING_QUIT("DiagoLOBPCG::diag", error_message_);
        }
    }
    write_results(psi_in, ld_psi, eigenvalue_in);
    return false;
}

// Main algorithm operations, in execution order.
/// Copy the input X, seed optional buffer bands, and zero inactive rows in each spinor component.
template <typename T, typename Device>
void DiagoLOBPCG<T, Device>::initialize(T* psi_in, const int ld_psi)
{
    ModuleBase::timer::Scope function_timer("DiagoLOBPCG", "initialize");
    T* x = space_.data<T>();
    syncmem_complex_2d_op()(x, n_dim_, psi_in, ld_psi, n_dim_, n_band_);
    const int stride = n_dim_ / layout_.npol;
    for (int j = n_band_; j < n_max_; ++j)
    {
        ct::Tensor seed = host_tensor<T>(n_dim_, zero_);
        std::seed_seq seed_key{comm_.rank, j};
        std::mt19937 generator(seed_key);
        std::uniform_real_distribution<double> uniform(-0.5, 0.5);
        for (int component = 0; component < layout_.npol; ++component)
        {
            for (int ig = 0; ig < layout_.npw; ++ig)
            {
                seed.data<T>()[component * stride + ig] = static_cast<T>(uniform(generator));
            }
        }
        syncmem_complex_h2d_op()(x + j * n_dim_, seed.data<T>(), n_dim_);
    }
    // Seeded buffer columns already have zero padding; only the caller's columns need clearing.
    project_padding(x, n_band_);
}

/// Form R_U = HX_U - SX_U*Lambda_U directly in consecutive search columns.
template <typename T, typename Device>
void DiagoLOBPCG<T, Device>::form_residual(
    const VectorImages& vectors, const int count, const int first_band, const Real* eigenvalues, T* residual)
{
    ModuleBase::timer::Scope function_timer("DiagoLOBPCG", "form_residual");
    const T* metric_x = vectors.sx == nullptr ? vectors.x : vectors.sx;
    int selected = 0;
    for (int j = 0; j < count; ++j)
    {
        if (!needs_search_[first_band + j]) { continue; }
        const T* hx = vectors.hx + j * n_dim_;
        const T* sx = metric_x + j * n_dim_;
        T* target = residual + selected * n_dim_;
        if (std::is_same<Device, base_device::DEVICE_CPU>::value)
        {
            for (int i = 0; i < n_dim_; ++i)
            {
                target[i] = hx[i] - sx[i] * eigenvalues[j];
            }
        }
        else
        {
            syncmem_complex_op()(target, hx, n_dim_);
            const T alpha = static_cast<T>(-eigenvalues[j]);
            axpy_op_(n_dim_, &alpha, sx, 1, target, 1);
        }
        ++selected;
    }
}

/// Precondition compact U residuals, project out the converged prefix, and normalize W.
template <typename T, typename Device>
int DiagoLOBPCG<T, Device>::build_search(
    const HSOperator<T, Device>& op, const int locked, const int count, const int first_w)
{
    ModuleBase::timer::Scope function_timer("DiagoLOBPCG", "build_search");
    const int n = n_dim_;
    const VectorImages block = basis_images(first_w);
    // W already holds compact residuals in increasing band order; pack matching Ritz values.
    std::vector<Real> values;
    values.reserve(count);
    for (int i = locked; i < locked + count; ++i)
    {
        if (needs_search_[i]) { values.push_back(eig_.data<Real>()[i]); }
    }
    const int selected = values.size();
    syncmem_var_h2d_op()(eig_device_.data<Real>(), values.data(), selected);
    // Residual padding is zero; division by the positive preconditioner preserves it.
    precondition_op_(n_dim_, space_.data<T>(), first_w, selected, prec_.data<Real>(), eig_device_.data<Real>());
    if (use_overlap_)
    {
        op.spsi(block.x, block.sx, n_dim_, selected);
        project_padding(block.sx, selected);
    }
    if (locked > 0)
    {
        const VectorImages reference = basis_images(0);
        const T* metric = block.sx == nullptr ? block.x : block.sx;
        const ct::Tensor cross = algebra_.cross_tensor(n, n, locked, selected, reference.x, metric);
        const T* prepared = prepare_rotation_coefficients(cross);
        // W = X_F (X_F^H S W) - W; the overall sign preserves the search space.
        const T minus_one(-1);
        algebra_.expand_prepared(n, n, locked, selected, reference.x, prepared, block.x, minus_one);
        if (block.sx != nullptr)
        {
            algebra_.expand_prepared(n, n, locked, selected, reference.sx, prepared, block.sx, minus_one);
        }
    }
    const VectorImages search = {block.x, nullptr, block.sx};
    return normalize_columns(search, selected, nullptr, 0);
}

/// Select unconverged P/W bands and lock the converged prefix; soft locking can reactivate any band.
template <typename T, typename Device>
bool DiagoLOBPCG<T, Device>::lock_converged(ct::Tensor& eig_prev, const ct::Tensor& tol_band, int& locked)
{
    ModuleBase::timer::Scope function_timer("DiagoLOBPCG", "lock_converged");
    const int previous_locked = locked;
    locked = 0;
    const bool soft = locking_ == LobpcgLocking::Soft;
    bool prefix = true;
    for (int i = 0; i < n_max_; ++i)
    {
        const double delta = std::abs(eig_.data<Real>()[i] - eig_prev.data<Real>()[i]);
        const double band_tolerance = tol_band.data<Real>()[i];
        const bool band_ok = delta < band_tolerance;
        // Hard retains locked vectors; soft lets their prefix reactivate.
        const bool previous = !soft && i < previous_locked;
        needs_search_[i] = !previous && !band_ok;
        prefix = prefix && (previous || band_ok);
        locked += prefix;
        eig_prev.data<Real>()[i] = eig_.data<Real>()[i];
    }
    return locked >= n_band_;
}

/// Form C_P for U and update X/P and their H/S images in place, returning the retained P width.
template <typename T, typename Device>
int DiagoLOBPCG<T, Device>::update_basis(const VectorImages& basis,
    const int dimension,
    const int x_columns,
    const int suffix_columns,
    const ct::Tensor& x_coefficients,
    const ct::Tensor& g)
{
    ModuleBase::timer::Scope function_timer("DiagoLOBPCG", "update_basis");
    // x_columns is the RR X width; suffix_columns counts bands after the current prefix.
    // selected stores RR coefficient-column indices for U, rather than global band indices.
    std::vector<int> selected;
    for (int j = 0; j < suffix_columns; ++j)
    {
        if (needs_search_[n_max_ - suffix_columns + j]) { selected.push_back(x_columns - suffix_columns + j); }
    }
    const int search_columns = selected.size();
    T* direction = u_p_.data<T>();
    const int coefficient_count = dimension * search_columns;
    std::size_t p_bytes = 0;
    {
        // Hard: newly locked columns in this RR. Soft: the entire current converged prefix.
        const int prefix_columns = x_columns - suffix_columns;
        const Wide* coefficients = x_coefficients.data<Wide>();
        Wide* projected_direction = reinterpret_cast<Wide*>(direction);
        ct::Tensor direction_wide = host_tensor<Wide>(0, Wide(0));
        if (!std::is_same<T, Wide>::value && comm_.rank == 0)
        {
            const int64_t direction_size = static_cast<int64_t>(dimension) * search_columns;
            direction_wide.resize({direction_size});
            projected_direction = direction_wide.data<Wide>();
            p_bytes = direction_wide.buffer().GetAllocatedBytes();
        }
        if (comm_.rank == 0)
        {
            // Native P: select C_U, then zero its old-X rows to obtain D.
            for (int j = 0; j < search_columns; ++j)
            {
                std::copy_n(coefficients + selected[j] * dimension, dimension, projected_direction + j * dimension);
                std::fill_n(projected_direction + j * dimension, x_columns, Wide(0));
            }
            // C_P = D - C_F * (C_F^H * G * D), with C_F the prefix Ritz coefficients.
            if (prefix_columns > 0)
            {
                ct::Tensor left = host_tensor<Wide>(static_cast<std::size_t>(prefix_columns) * dimension, Wide(0));
                ct::Tensor cross = host_tensor<Wide>(static_cast<std::size_t>(prefix_columns) * search_columns, Wide(0));
                p_bytes = left.buffer().GetAllocatedBytes() + cross.buffer().GetAllocatedBytes() +
                          direction_wide.buffer().GetAllocatedBytes();
                const Wide one(1);
                const Wide zero(0);
                const Wide minus_one(-1);
                ModuleBase::gemm_op<Wide, base_device::DEVICE_CPU>()('C',
                    'N',
                    prefix_columns,
                    dimension,
                    dimension,
                    &one,
                    coefficients,
                    dimension,
                    g.data<Wide>(),
                    dimension,
                    &zero,
                    left.data<Wide>(),
                    prefix_columns);
                ModuleBase::gemm_op<Wide, base_device::DEVICE_CPU>()('N',
                    'N',
                    prefix_columns,
                    search_columns,
                    dimension,
                    &one,
                    left.data<Wide>(),
                    prefix_columns,
                    projected_direction,
                    dimension,
                    &zero,
                    cross.template data<Wide>(),
                    prefix_columns);
                ModuleBase::gemm_op<Wide, base_device::DEVICE_CPU>()('N',
                    'N',
                    dimension,
                    search_columns,
                    prefix_columns,
                    &minus_one,
                    coefficients,
                    dimension,
                    cross.template data<Wide>(),
                    prefix_columns,
                    &one,
                    projected_direction,
                    dimension);
            }
        }
        if (!std::is_same<T, Wide>::value && comm_.rank == 0)
        {
            for (int i = 0; i < dimension * search_columns; ++i)
            {
                direction[i] = static_cast<T>(projected_direction[i]);
            }
        }
        ModuleBase::Memory::record("LOBPCG::p_work", p_bytes, false);
        broadcast(direction, coefficient_count);
    }
    // Pack [C_X,C_P] so each large basis image is read by one GEMM.
    const int kept_columns = x_columns + search_columns;
    const int x_coefficient_count = dimension * x_columns;
    const int64_t packed_size = static_cast<int64_t>(dimension) * kept_columns;
    ct::Tensor packed = host_tensor<Wide>(packed_size, Wide(0));
    std::copy_n(x_coefficients.data<Wide>(), x_coefficient_count, packed.data<Wide>());
    for (int i = 0; i < coefficient_count; ++i)
    {
        packed.data<Wide>()[dimension * x_columns + i] = static_cast<Wide>(direction[i]);
    }
    ModuleBase::Memory::record("LOBPCG::rotation_coefficients", packed.buffer().GetAllocatedBytes(), false);
    const VectorImages history = basis_images(n_max_);
    const T* prepared = prepare_rotation_coefficients(packed);
    T* basis_blocks[] = {basis.x, basis.hx, basis.sx};
    T* history_blocks[] = {history.x, history.hx, history.sx};
    const int p_elements = n_dim_ * search_columns;
    // Finish each image in scratch before overwriting its X and P blocks.
    for (int image = 0; image < 3; ++image)
    {
        if (basis_blocks[image] == nullptr) { continue; }
        // Hard-locked X needs its S image for projection, but no longer needs HX.
        const int first = image == 1 && locking_ == LobpcgLocking::Hard ? x_columns - suffix_columns : 0;
        const int columns = kept_columns - first;
        const T* image_coefficients = prepared + first * dimension;
        algebra_.expand_prepared(n_dim_, n_dim_, dimension, columns, basis_blocks[image],
            image_coefficients, evec_.data<T>(), zero_);
        const int x_elements = n_dim_ * (x_columns - first);
        T* rotated_x = basis_blocks[image] + first * n_dim_;
        const T* rotated_p = evec_.data<T>() + x_elements;
        syncmem_complex_op()(rotated_x, evec_.data<T>(), x_elements);
        syncmem_complex_op()(history_blocks[image], rotated_p, p_elements);
    }
    return normalize_columns(history, search_columns, direction, dimension);
}

/// Copy only the requested Ritz pairs back to the caller, preserving its leading dimension.
template <typename T, typename Device>
void DiagoLOBPCG<T, Device>::write_results(T* psi_in, const int ld_psi, Real* eigenvalue_in)
{
    syncmem_complex_2d_op()(psi_in, ld_psi, space_.data<T>(), n_dim_, n_dim_, n_band_);
    std::copy_n(eig_.data<Real>(), n_band_, eigenvalue_in);
}

// Shared vector transformations and storage.
/// Apply the same right coefficient matrix to each supplied X/HX/SX image; scratch permits overlap.
template <typename T, typename Device>
void DiagoLOBPCG<T, Device>::rotate_images(const VectorImages& source,
    const int source_columns,
    const int target_columns,
    const T* coefficients,
    const VectorImages& target,
    T* scratch)
{
    ModuleBase::timer::Scope function_timer("DiagoLOBPCG", "rotate_images");
    const T* inputs[] = {source.x, source.hx, source.sx};
    T* outputs[] = {target.x, target.hx, target.sx};
    const int elements = n_dim_ * target_columns;
    for (int image = 0; image < 3; ++image)
    {
        if (inputs[image] == nullptr)
        {
            continue;
        }
        T* destination = scratch == nullptr ? outputs[image] : scratch;
        algebra_.expand_prepared(
            n_dim_, n_dim_, source_columns, target_columns, inputs[image], coefficients, destination, zero_);
        if (scratch != nullptr)
        {
            syncmem_complex_op()(outputs[image], scratch, elements);
        }
    }
}

/// Scale nonzero columns by their global Euclidean norm and compact images and coefficients together.
template <typename T, typename Device>
int DiagoLOBPCG<T, Device>::normalize_columns(
    const VectorImages& block, const int columns, T* coefficients, const int coefficient_rows)
{
    ModuleBase::timer::Scope function_timer("DiagoLOBPCG", "normalize_columns");
    const int n = n_dim_;
    ct::Tensor norms = host_tensor<double>(columns, 0.0);
    if (std::is_same<Device, base_device::DEVICE_CPU>::value)
    {
        for (int j = 0; j < columns; ++j)
        {
            for (int i = 0; i < n; ++i)
            {
                const Wide value = static_cast<Wide>(block.x[i + j * n]);
                norms.data<double>()[j] += std::norm(value);
            }
        }
#ifdef __MPI
        Parallel_Common::reduce_data(norms.data<double>(), columns, comm_.comm);
#endif
    }
    else
    {
        // dots_tensor returns globally reduced products for corresponding columns.
        const int stride = n * columns;
        const ct::Tensor dots = algebra_.dots_tensor(n, n, columns, 1, stride, block.x, block.x);
        for (int j = 0; j < columns; ++j)
        {
            norms.data<double>()[j] = dots.template data<Wide>()[j].real();
        }
    }
    int kept = 0;
    for (int j = 0; j < columns; ++j)
    {
        if (!std::isfinite(norms.data<double>()[j]))
        {
            ModuleBase::WARNING_QUIT("DiagoLOBPCG::normalize_columns", "Nonfinite LOBPCG search direction.");
        }
        if (norms.data<double>()[j] <= std::numeric_limits<Real>::min())
        {
            continue;
        }
        const Real scale = static_cast<Real>(1.0 / std::sqrt(norms.data<double>()[j]));
        // Compaction is monotone (kept <= j); no unread column is overwritten.
        for (T* image : {block.x, block.hx, block.sx})
        {
            if (image == nullptr)
            {
                continue;
            }
            T* target = image + kept * n;
            const T* source = image + j * n;
            if (std::is_same<Device, base_device::DEVICE_CPU>::value)
            {
                // A serial loop avoids the vector kernel's per-column OpenMP overhead.
                for (int i = 0; i < n; ++i)
                {
                    target[i] = source[i] * scale;
                }
            }
            else
            {
                ModuleBase::vector_mul_real_op<T, Device>()(n, target, source, scale);
            }
        }
        if (coefficients != nullptr)
        {
            for (int i = 0; i < coefficient_rows; ++i)
            {
                coefficients[i + kept * coefficient_rows] = coefficients[i + j * coefficient_rows] * scale;
            }
        }
        ++kept;
    }
    return kept;
}

/// Borrow host double coefficients on CPU, or convert/upload them into reusable algebra scratch.
template <typename T, typename Device>
const T* DiagoLOBPCG<T, Device>::prepare_rotation_coefficients(const ct::Tensor& coefficients)
{
    // CPU double BLAS can consume the caller-owned coefficients directly.
    // The caller retains them through every synchronous local rotation.
    const Wide* input = coefficients.data<Wide>();
    if (std::is_same<Device, base_device::DEVICE_CPU>::value && std::is_same<T, Wide>::value)
    {
        return reinterpret_cast<const T*>(input);
    }
    const int64_t count = coefficients.NumElements();
    return algebra_.prepare_coefficients(input, count);
}

/// Return non-owning X/HX/SX pointers at one column offset in the shared trial-basis storage.
template <typename T, typename Device>
typename DiagoLOBPCG<T, Device>::VectorImages DiagoLOBPCG<T, Device>::basis_images(const int first)
{
    const int offset = first * n_dim_;
    T* sx = use_overlap_ ? sspace_.data<T>() + offset : nullptr;
    return {space_.data<T>() + offset, hspace_.data<T>() + offset, sx};
}

/// Zero unused rows of every spinor component so full-stride BLAS products exclude nonphysical entries.
template <typename T, typename Device>
void DiagoLOBPCG<T, Device>::project_padding(T* x, const int columns) const
{
    const int stride = n_dim_ / layout_.npol;
    for (int j = 0; j < columns; ++j)
    {
        for (int component = 0; component < layout_.npol; ++component)
        {
            T* first = x + j * n_dim_ + component * stride;
            const int padding = stride - layout_.npw;
            if (padding > 0)
            {
                setmem_complex_op()(first + layout_.npw, zero_, padding);
            }
        }
    }
}

/// Allocate wavefunction blocks and small RR buffers for the current internal width, and record capacity.
template <typename T, typename Device>
void DiagoLOBPCG<T, Device>::allocate_workspace()
{
    ModuleBase::timer::Scope function_timer("DiagoLOBPCG", "allocate_workspace");
    needs_search_.assign(n_max_, true);
    // Active columns are filled by initialization, operator application or rotation before use.
    const int len_space = 3 * n_max_;
    const ct::DeviceType host = ct::DeviceType::CpuDevice;
    eig_ = ct::Tensor(r_type_, host, {n_max_});
    eig_device_ = ct::Tensor(r_type_, device_type_, {n_max_});
    evec_ = ct::Tensor(t_type_, device_type_, {n_dim_, 2 * n_max_});
    space_ = ct::Tensor(t_type_, device_type_, {n_dim_, len_space});
    hspace_ = ct::Tensor(t_type_, device_type_, {n_dim_, len_space});
    // C has at most (3*b) rows and b requested Ritz columns.
    ritz_coefficients_ = ct::Tensor(t_type_, host, {len_space, n_max_});
    e_red_ = ct::Tensor(r_type_, host, {len_space});
    if (use_overlap_)
    {
        sspace_ = ct::Tensor(t_type_, device_type_, {n_dim_, len_space});
    }
    u_p_ = ct::Tensor(t_type_, host, {len_space, n_max_});

    const std::pair<const char*, const ct::Tensor*> allocations[] = {{"LOBPCG::prec", &prec_},
        {"LOBPCG::eig", &eig_},
        {"LOBPCG::eig_device", &eig_device_},
        {"LOBPCG::evec", &evec_},
        {"LOBPCG::space", &space_},
        {"LOBPCG::hspace", &hspace_},
        {"LOBPCG::sspace", &sspace_},
        {"LOBPCG::ritz_coefficients", &ritz_coefficients_},
        {"LOBPCG::e_red", &e_red_},
        {"LOBPCG::u_p", &u_p_}};
    for (const std::pair<const char*, const ct::Tensor*>& allocation : allocations)
    {
        const std::size_t bytes = allocation.second->buffer().GetAllocatedBytes();
        if (allocation.second->device_type() == ct::DeviceType::CpuDevice)
        {
            ModuleBase::Memory::record(allocation.first, bytes, false);
        }
#if defined(__CUDA) || defined(__ROCM)
        else
        {
            ModuleBase::Memory::record_gpu(allocation.first, bytes, false);
        }
#endif
    }
    const std::size_t host_bytes = algebra_.storage_bytes(ct::DeviceType::CpuDevice);
    ModuleBase::Memory::record("LOBPCG::algebra", host_bytes, false);
#if defined(__CUDA) || defined(__ROCM)
    const std::size_t device_bytes = algebra_.storage_bytes(ct::DeviceType::GpuDevice);
    ModuleBase::Memory::record_gpu("LOBPCG::algebra", device_bytes, false);
#endif
}

template class DiagoLOBPCG<std::complex<float>, base_device::DEVICE_CPU>;
template class DiagoLOBPCG<std::complex<double>, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class DiagoLOBPCG<std::complex<float>, base_device::DEVICE_GPU>;
template class DiagoLOBPCG<std::complex<double>, base_device::DEVICE_GPU>;
#endif
} // namespace hsolver
