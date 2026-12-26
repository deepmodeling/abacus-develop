#include "occupied_lowdin.h"
#include "occupied_scalapack.h"
#include "selected_bands.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_hsolver/module_linalg/orthonormal.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>

#ifdef __MPI
namespace module_rt
{
namespace
{
using Complex = std::complex<double>;

int grid_max(const int context, int value)
{
    char scope[] = "All";
    char topology[] = " ";
    int row = 0;
    int col = 0;
    Cigamx2d(context, scope, topology, 1, 1, &value, 1, &row, &col, -1, -1, -1);
    return value;
}

bool local_metric(int count, const Parallel_Blkcyclic& grid)
{
    // A 256-column complex Gram matrix occupies 1 MiB.
    constexpr int local_limit = 256;
    if (count <= local_limit) { return true; }

    // In oneMKL 2022.1, PZHEEVD can disagree on the broadcast root if
    // world rank zero is in this grid but not at (0,0). Grid-local ranks
    // already reflect the remapping. Other grids decide independently.
    int world_rank = 0;
    int world_size = 0;
    Cblacs_pinfo(&world_rank, &world_size);
    const bool displaced_root = world_rank == 0 && !grid.blacs_in_this_processor(0, 0);
    return grid_max(grid.ictxt(), displaced_root) != 0;
}

// Only the root owns the single metric tile. Collective GEMM still forms
// the Gram from distributed columns and applies the resulting transform.
void solve_local_metric(const Parallel_Blkcyclic& layout, const std::vector<Complex>& gram,
                        const std::vector<double>& weights,
                        std::vector<Complex>& transform)
{
    int failed = 0;
    if (layout.irproc() == 0 && layout.icproc() == 0)
    {
        try
        {
            failed = !hsolver::weighted_lowdin(gram, weights, transform);
        }
        catch (const std::exception&)
        {
            failed = 1;
        }
    }
    if (grid_max(layout.ictxt(), failed))
    {
        throw std::runtime_error("Occupied metric is singular or the single-owner transform failed");
    }
}

int workspace_size(const double query)
{
    if (!std::isfinite(query) || query < 1.0
        || query > static_cast<double>(std::numeric_limits<int>::max()))
    {
        return 0;
    }
    return static_cast<int>(std::ceil(query));
}

void validate_gram_eigensystem(const int context,
                               const int info,
                               const std::vector<double>& eigenvalues,
                               const double eigenvalue_floor)
{
    int failed = info != 0;
    for (const double eigenvalue : eigenvalues)
    {
        if (!std::isfinite(eigenvalue) || eigenvalue <= eigenvalue_floor)
        {
            failed = 1;
        }
    }
    if (grid_max(context, failed) != 0)
    {
        throw std::runtime_error("Occupied PZHEEVD failed or Gram matrix is singular");
    }
}

} // namespace

struct OccupiedLowdinWorkspace::Storage
{
    struct Query
    {
        std::array<int, 13> key{};
        int complex_size = 0;
        int real_size = 0;
        int integer_size = 0;

        bool matches(const std::array<int, 13>& candidate) const
        {
            return complex_size > 0 && key == candidate;
        }
    };

    struct QueryRequest
    {
        std::array<int, 13> key{};
        std::array<int, 2> missing{};
    };

    Query eigen_query;
    Query svd_query;
    std::size_t eigen_queries = 0;
    std::size_t svd_queries = 0;
    Parallel_Blkcyclic selected;
    Parallel_Blkcyclic metric;
    std::vector<Complex> occupied;
    std::vector<Complex> sc;
    std::vector<Complex> corrected;
    std::vector<Complex> gram;
    std::vector<Complex> adjoint;
    std::vector<Complex> eigenvectors;
    std::vector<Complex> scaled;
    std::vector<Complex> inverse_half;
    std::vector<Complex> weighted_half;
    std::vector<Complex> left;
    std::vector<Complex> right_adjoint;
    std::vector<Complex> rotation;
    std::vector<Complex> transform;
    occupied_scalapack::Workspace eigen_work;
    occupied_scalapack::Workspace svd_work;
    std::vector<double> eigenvalues;
    std::vector<double> singular_values;

    template <typename T>
    void reset(std::vector<T>& buffer, const std::size_t size)
    {
        // Preserve the cold path's initialized padding/sentinels and prevent
        // stale values from a different k point or local block shape.
        buffer.assign(size, T{});
    }

    const std::vector<Complex>& distributed_transform(const Parallel_Blkcyclic& layout,
        const std::vector<double>& weights, double largest_weight,
        double smallest_weight, double eigenvalue_floor);
    QueryRequest workspace_queries(const Parallel_Blkcyclic& layout, bool equal_weights) const;
    void prepare_eigen_workspace(const Parallel_Blkcyclic& layout, const QueryRequest& request);
    void prepare_svd_workspace(const Parallel_Blkcyclic& layout, const QueryRequest& request);
};

OccupiedLowdinWorkspace::OccupiedLowdinWorkspace()
{
    storage_.reset(new Storage);
}

OccupiedLowdinWorkspace::~OccupiedLowdinWorkspace() = default;

std::size_t OccupiedLowdinWorkspace::eigensystem_workspace_queries() const
{
    return storage_->eigen_queries;
}

std::size_t OccupiedLowdinWorkspace::svd_workspace_queries() const
{
    return storage_->svd_queries;
}


OccupiedLowdinWorkspace::Storage::QueryRequest
OccupiedLowdinWorkspace::Storage::workspace_queries(const Parallel_Blkcyclic& layout, const bool equal_weights) const
{
    QueryRequest request;
    std::copy(layout.desc(), layout.desc() + 9, request.key.begin());
    request.key[9] = layout.nrproc();
    request.key[10] = layout.ncproc();
    request.key[11] = layout.irproc();
    request.key[12] = layout.icproc();
    request.missing[0] = eigen_query.matches(request.key) ? 0 : 1;
    request.missing[1] = equal_weights || svd_query.matches(request.key) ? 0 : 1;
    char scope[] = "All";
    char topology[] = " ";
    int row = 0;
    int col = 0;
    // A rank-local cold/cleared cache must not split collective query order.
    Cigamx2d(layout.ictxt(), scope, topology, 1, 2, request.missing.data(), 1,
              &row, &col, -1, -1, -1);
    return request;
}

void OccupiedLowdinWorkspace::Storage::prepare_eigen_workspace(const Parallel_Blkcyclic& layout,
                                                               const QueryRequest& request)
{
    if (request.missing[0] != 0)
    {
        const int count = layout.nrglb();
        const int context = layout.ictxt();
        reset(eigen_work.work, 1);
        reset(eigen_work.rwork, 1);
        reset(eigen_work.iwork, 1);
        ++eigen_queries;
        const int info = occupied_scalapack::heevd(count, gram.data(), layout.desc(), eigenvalues.data(),
                                                    eigenvectors.data(), eigen_work, occupied_scalapack::Mode::query);
        int queried_complex = workspace_size(eigen_work.work[0].real());
        int queried_real = workspace_size(eigen_work.rwork[0]);
        int queried_integer = eigen_work.iwork[0];
        const int query_failed = info != 0 || queried_complex == 0
                                 || queried_real == 0 || queried_integer < 1;
        if (grid_max(context, query_failed) != 0)
        {
            throw std::runtime_error("Occupied PZHEEVD workspace query failed");
        }
        // Preserve the legacy global-workspace fix: all grid ranks use maxima.
        queried_complex = grid_max(context, queried_complex);
        queried_real = grid_max(context, queried_real);
        queried_integer = grid_max(context, queried_integer);
        eigen_query.key = request.key;
        eigen_query.complex_size = queried_complex;
        eigen_query.real_size = queried_real;
        eigen_query.integer_size = queried_integer;
    }
    reset(eigen_work.work, eigen_query.complex_size);
    reset(eigen_work.rwork, eigen_query.real_size);
    reset(eigen_work.iwork, eigen_query.integer_size);
}

void OccupiedLowdinWorkspace::Storage::prepare_svd_workspace(const Parallel_Blkcyclic& layout,
                                                             const QueryRequest& request)
{
    const int count = layout.nrglb();
    const std::size_t local_size = gram.size();
    reset(left, local_size);
    reset(right_adjoint, local_size);
    reset(singular_values, count);
    // PZGESVD requires RWORK(1 + 4*max(M,N)), including during its query.
    const int real_size = 1 + 4 * count;
    reset(svd_work.rwork, real_size);
    if (request.missing[1] != 0)
    {
        reset(svd_work.work, 1);
        const int context = layout.ictxt();
        ++svd_queries;
        const int info = occupied_scalapack::gesvd(count, weighted_half.data(), layout.desc(), singular_values.data(),
                                                    left.data(), right_adjoint.data(), svd_work,
                                                    occupied_scalapack::Mode::query);
        int queried_complex = workspace_size(svd_work.work[0].real());
        const int query_failed = info != 0 || queried_complex == 0;
        if (grid_max(context, query_failed) != 0)
        {
            throw std::runtime_error("Occupied PZGESVD workspace query failed");
        }
        queried_complex = grid_max(context, queried_complex);
        svd_query.key = request.key;
        svd_query.complex_size = queried_complex;
    }
    reset(svd_work.work, svd_query.complex_size);
}

const std::vector<Complex>& OccupiedLowdinWorkspace::Storage::distributed_transform(const Parallel_Blkcyclic& layout,
                                           const std::vector<double>& weights,
                                           const double largest_weight,
                                           const double smallest_weight,
                                           const double eigenvalue_floor)
{
    const int count = static_cast<int>(weights.size());
    const int context = layout.ictxt();
    const int* desc = layout.desc();
    const std::size_t local_size = gram.size();
    reset(adjoint, local_size);
    ScalapackConnector::tranc(count, count, 1.0, gram.data(), 1, 1, desc,
                              0.0, adjoint.data(), 1, 1, desc);
    ScalapackConnector::geadd('N', count, count, 0.5, adjoint.data(), 1, 1, desc,
                              0.5, gram.data(), 1, 1, desc);

    reset(eigenvalues, count);
    reset(eigenvectors, local_size);
    const bool equal_weights = largest_weight - smallest_weight
                               <= 16.0 * std::numeric_limits<double>::epsilon() * largest_weight;
    const QueryRequest request = workspace_queries(layout, equal_weights);
    prepare_eigen_workspace(layout, request);
    const int info = occupied_scalapack::heevd(count, gram.data(), desc, eigenvalues.data(),
                                                eigenvectors.data(), eigen_work, occupied_scalapack::Mode::solve);
    validate_gram_eigensystem(context, info, eigenvalues, eigenvalue_floor);
    reset(scaled, local_size);
    std::copy(eigenvectors.begin(), eigenvectors.end(), scaled.begin());
    for (int col = 0; col < layout.ncloc(); ++col)
    {
        const int eigen = layout.icglb(col);
        const double scale = 1.0 / std::sqrt(eigenvalues[eigen]);
        for (int row = 0; row < layout.nrloc(); ++row)
        {
            scaled[col * desc[8] + row] *= scale;
        }
    }
    reset(inverse_half, local_size);
    ScalapackConnector::gemm('N', 'C', count, count, count, 1.0,
                             scaled.data(), 1, 1, desc, eigenvectors.data(), 1, 1, desc,
                             0.0, inverse_half.data(), 1, 1, desc);
    if (equal_weights)
    {
        return inverse_half;
    }
    for (int col = 0; col < layout.ncloc(); ++col)
    {
        const int eigen = layout.icglb(col);
        for (int row = 0; row < layout.nrloc(); ++row)
        {
            scaled[col * desc[8] + row] *= eigenvalues[eigen];
        }
    }
    reset(weighted_half, local_size);
    ScalapackConnector::gemm('N', 'C', count, count, count, 1.0,
                             scaled.data(), 1, 1, desc, eigenvectors.data(), 1, 1, desc,
                             0.0, weighted_half.data(), 1, 1, desc);
    for (int col = 0; col < layout.ncloc(); ++col)
    {
        const int global_col = layout.icglb(col);
        const double weight = weights[global_col] / largest_weight;
        for (int row = 0; row < layout.nrloc(); ++row)
        {
            weighted_half[col * desc[8] + row] *= weight;
        }
    }
    prepare_svd_workspace(layout, request);
    const int svd_info = occupied_scalapack::gesvd(count, weighted_half.data(), desc, singular_values.data(),
                                                    left.data(), right_adjoint.data(), svd_work,
                                                    occupied_scalapack::Mode::solve);
    const bool svd_failed = svd_info != 0 || !(singular_values.back() > 0.0) || !std::isfinite(singular_values.front());
    if (grid_max(context, svd_failed) != 0)
    {
        throw std::runtime_error("Occupied PZGESVD failed on this process grid, local INFO=" + std::to_string(svd_info));
    }
    reset(rotation, local_size);
    reset(transform, local_size);
    ScalapackConnector::gemm('N', 'N', count, count, count, 1.0,
                             left.data(), 1, 1, desc, right_adjoint.data(), 1, 1, desc,
                             0.0, rotation.data(), 1, 1, desc);
    ScalapackConnector::gemm('N', 'N', count, count, count, 1.0,
                             inverse_half.data(), 1, 1, desc, rotation.data(), 1, 1, desc,
                             0.0, transform.data(), 1, 1, desc);
    return transform;
}


void OccupiedLowdinWorkspace::correct(const Parallel_Blkcyclic& matrix,
                                      const Parallel_Blkcyclic& wfc,
                                      const OccupiedBands& bands,
                                      const Complex* overlap,
                                      Complex* coefficients)
{
    const int count = bands.indices.size();
    if (count == 0)
    {
        return;
    }
    if (bands.weights.size() != bands.indices.size() || count > wfc.ncglb())
    {
        throw std::invalid_argument("Invalid occupied column count");
    }
    for (const double weight : bands.weights)
    {
        if (!(weight > 0.0) || !std::isfinite(weight))
        {
            throw std::invalid_argument("Expected positive finite RT weights");
        }
    }
    const int context = matrix.ictxt();
    const int basis = matrix.nrglb();
    const bool subset = count != wfc.ncglb();
    const bool compact = local_metric(count, matrix);
    const int block = compact ? count : matrix.nb();
    Storage& scratch = *storage_;
    Parallel_Blkcyclic& selected = scratch.selected;
    Parallel_Blkcyclic& metric = scratch.metric;
    if (metric.ictxt() != context || metric.nb() != block || metric.nrglb() != count
        || selected.nb() != wfc.nb() || selected.nrglb() != basis)
    {
        // An empty local tile is permitted. Its rank still participates.
        selected.set(basis, count, wfc.nb(), context);
        metric.set(count, count, block, context);
    }
    const std::size_t local_size = std::max<std::size_t>(1, selected.size());
    const std::size_t gram_size = std::max<std::size_t>(1, metric.size());
    Complex* columns = coefficients;
    if (subset)
    {
        scratch.reset(scratch.occupied, local_size);
        columns = scratch.occupied.data();
        transfer_columns(bands.indices, wfc, coefficients, selected, columns, true);
    }
    scratch.reset(scratch.sc, local_size);
    scratch.reset(scratch.corrected, local_size);
    scratch.reset(scratch.gram, gram_size);
    std::vector<Complex>& gram = scratch.gram;
    const int* desc = selected.desc();
    const int* md = metric.desc();
    // Use the same endpoint metric before and after the actual distributed update.
    const std::function<void(const Complex*)> form_gram = [&](const Complex* c) {
        ScalapackConnector::gemm('N', 'N', basis, count, basis, 1.0,
                                 overlap, 1, 1, matrix.desc(), c, 1, 1, desc,
                                 0.0, scratch.sc.data(), 1, 1, desc);
        ScalapackConnector::gemm('C', 'N', count, count, basis, 1.0,
                                 c, 1, 1, desc, scratch.sc.data(), 1, 1, desc,
                                 0.0, gram.data(), 1, 1, md);
    };
    form_gram(columns);
    int invalid = 0;
    for (const Complex value : gram)
    {
        if (!std::isfinite(std::abs(value))) { invalid = 1; }
    }
    if (grid_max(context, invalid))
    {
        throw std::runtime_error("Nonfinite occupied Gram matrix");
    }
    const std::vector<double>& weights = bands.weights;
    const double largest = *std::max_element(weights.begin(), weights.end());
    const double smallest = *std::min_element(weights.begin(), weights.end());
    if (compact)
    {
        scratch.reset(scratch.transform, gram_size);
        solve_local_metric(metric, gram, weights, scratch.transform);
    }
    const std::vector<Complex>& transform = compact ? scratch.transform
        : scratch.distributed_transform(metric, weights, largest, smallest, 1e-12);
    Complex* corrected = scratch.corrected.data();
    ScalapackConnector::gemm('N', 'N', basis, count, count, 1.0,
                             columns, 1, 1, desc, transform.data(), 1, 1, md,
                             0.0, corrected, 1, 1, desc);
    form_gram(corrected);
    for (int j = 0; j < metric.ncloc(); ++j)
    {
        for (int i = 0; i < metric.nrloc(); ++i)
        {
            const double target = metric.irglb(i) == metric.icglb(j) ? 1.0 : 0.0;
            if (!(std::abs(gram[i + j * md[8]] - target) <= 1e-12)) { invalid = 1; }
        }
    }
    if (grid_max(context, invalid))
    {
        throw std::runtime_error("Occupied endpoint orthonormality check failed");
    }
    if (subset)
    {
        transfer_columns(bands.indices, wfc, coefficients, selected, corrected, false);
    }
    else
    {
        std::copy_n(corrected, wfc.size(), coefficients);
    }
}
} // namespace module_rt
#endif
