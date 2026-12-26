#include "kernels.h"
#include "orbital_grid.h"
#include <cusparse.h>
#include <thrust/device_vector.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace rirs
{
namespace
{
void sparse_check(cusparseStatus_t code)
{
    if (code != CUSPARSE_STATUS_SUCCESS) throw std::runtime_error(cusparseGetErrorString(code));
}

struct SparseProduct
{
    cusparseSpMatDescr_t a = nullptr;
    cusparseDnMatDescr_t b = nullptr;
    cusparseDnMatDescr_t c = nullptr;

    ~SparseProduct()
    {
        if (b) cusparseDestroyDnMat(b);
        if (c) cusparseDestroyDnMat(c);
        if (a) cusparseDestroySpMat(a);
    }
};

// The density and momentum transfer can have different scalar types.
// Only R=0 contributes to the regularization scale and its adjoint.
__global__ void overlap_entries(int rows, int n, int r, int first, const double* ids, double* a, double* gram,
                                const double* diagonal, double* scale, double re, double im,
                                bool complex_density, bool pair, bool reverse)
{
    const int row = blockIdx.x * blockDim.x + threadIdx.x;
    const int col = first + blockIdx.y;
    if (row >= rows || col >= n) return;
    const size_t pos = row + size_t(rows) * col;
    const size_t i = complex_density ? 2 * pos : pos;
    const size_t j = pair ? 2 * pos : pos;
    const bool origin = !r && int(ids[row]) == col;
    if (reverse)
    {
        double weight = re * gram[j];
        if (pair) weight -= im * gram[j + 1];
        if (origin) weight += diagonal[col];
        a[i] *= weight;
        if (complex_density) a[i + 1] *= weight;
    }
    else
    {
        double square = a[i] * a[i];
        if (complex_density) square += a[i + 1] * a[i + 1];
        if (origin) scale[col] = 1. / fmax(1.e-15, sqrt(square));
        gram[j] += re * square;
        if (pair) gram[j + 1] += im * square;
    }
}
} // namespace

struct SparseWorkspaceOwner
{
    cusparseHandle_t handle = nullptr;
    thrust::device_vector<unsigned char> scratch;

    SparseWorkspaceOwner()
    {
        const cusparseStatus_t status = cusparseCreate(&handle);
        sparse_check(status);
    }

    ~SparseWorkspaceOwner()
    {
        if (handle) cusparseDestroy(handle);
    }

    SparseWorkspaceOwner(const SparseWorkspaceOwner&) = delete;
    SparseWorkspaceOwner& operator=(const SparseWorkspaceOwner&) = delete;
};

// Row-major dense descriptors let the same sparse left product implement
// Y X^H and W X on transposed column-major sample rows.
void sparse_multiply(SparseWorkspace& workspace, const SparseOrbitals& x, int columns, bool transpose, bool right,
                     const double* source, double* target)
{
    if (!x.entries || !columns) return;
    if (!workspace) workspace = std::make_shared<SparseWorkspaceOwner>();
    SparseWorkspaceOwner& cache = *workspace;
    SparseProduct op;
    const cudaDataType type = x.complex ? CUDA_C_64F : CUDA_R_64F;
    const cusparseIndexType_t index = CUSPARSE_INDEX_32I;
    int* offsets = const_cast<int*>(x.offsets);
    int* indices = const_cast<int*>(x.indices);
    double* values = const_cast<double*>(x.values);
    const cusparseStatus_t csr = cusparseCreateCsr(&op.a, x.rows, x.cols, x.entries, offsets, indices, values,
                                                   index, index, CUSPARSE_INDEX_BASE_ZERO, type);
    sparse_check(csr);
    const int rows = transpose ? x.cols : x.rows;
    const int inner = transpose ? x.rows : x.cols;
    const cusparseOrder_t order = right ? CUSPARSE_ORDER_ROW : CUSPARSE_ORDER_COL;
    const int ldb = right ? columns : inner;
    const int ldc = right ? columns : rows;
    double* matrix = const_cast<double*>(source);
    const cusparseStatus_t input = cusparseCreateDnMat(&op.b, inner, columns, ldb, matrix, type, order);
    sparse_check(input);
    const cusparseStatus_t output = cusparseCreateDnMat(&op.c, rows, columns, ldc, target, type, order);
    sparse_check(output);
    const cusparseOperation_t ta = transpose ? CUSPARSE_OPERATION_TRANSPOSE : CUSPARSE_OPERATION_NON_TRANSPOSE;
    const cusparseOperation_t tb = CUSPARSE_OPERATION_NON_TRANSPOSE;
    const double one[2] = {1., 0.};
    size_t bytes = 0;
    // Forward products feed the regularized Gram solve. CSR_ALG3 gives
    // them a fixed reduction order and requires a non-transposed sparse A.
    const cusparseSpMMAlg_t algorithm = transpose ? CUSPARSE_SPMM_ALG_DEFAULT : CUSPARSE_SPMM_CSR_ALG3;
    const cusparseStatus_t query = cusparseSpMM_bufferSize(cache.handle, ta, tb, one, op.a, op.b, one, op.c,
                                                          type, algorithm, &bytes);
    sparse_check(query);
    if (bytes > cache.scratch.size()) cache.scratch.resize(bytes);
    void* scratch = thrust::raw_pointer_cast(cache.scratch.data());
    const cusparseStatus_t product = cusparseSpMM(cache.handle, ta, tb, one, op.a, op.b, one, op.c,
                                                 type, algorithm, scratch);
    sparse_check(product);
}

void project_overlap(int rows, int n, int r, const double* ids, double* a, double* gram, const double* diagonal,
                     double* scale, double re, double im, bool complex_density, bool pair, bool reverse)
{
    if (!rows) return;
    const size_t row_blocks = (size_t(rows) + 255) / 256;
    for (int first = 0; first < n;)
    {
        const int remaining = n - first;
        const int width = std::min(65535, remaining);
        const dim3 blocks(row_blocks, width);
        overlap_entries<<<blocks, 256>>>(rows, n, r, first, ids, a, gram, diagonal, scale, re, im,
                                         complex_density, pair, reverse);
        first += width;
    }
    sampling_check("Bloch pair projection");
}
} // namespace rirs
