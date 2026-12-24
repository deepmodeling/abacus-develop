#ifndef ABACUS_RIRS_BLOCH_SPARSE_CUH
#define ABACUS_RIRS_BLOCH_SPARSE_CUH

#include "bloch_sparse.h"
#include <cusparse.h>

namespace rirs
{
inline void sparse_check(cusparseStatus_t code)
{
    if (code != CUSPARSE_STATUS_SUCCESS) throw std::runtime_error(cusparseGetErrorString(code));
}

struct SparseWorkspaceOwner
{
    cusparseHandle_t handle = nullptr;
    void* scratch = nullptr;
    size_t capacity = 0;

    SparseWorkspaceOwner() { sparse_check(cusparseCreate(&handle)); }
    ~SparseWorkspaceOwner()
    {
        if (scratch) cudaFree(scratch);
        if (handle) cusparseDestroy(handle);
    }

    void reserve(size_t bytes)
    {
        if (bytes <= capacity) return;
        if (scratch) cudaFree(scratch);
        scratch = nullptr;
        capacity = 0;
        if (cudaMalloc(&scratch,bytes)!=cudaSuccess)
            throw std::runtime_error("Bloch SpMM workspace allocation failed");
        capacity = bytes;
    }
};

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

// With row-major dense descriptors the same sparse left product implements
// Y X^H and W X on transposed column-major sample rows.
extern "C" void sparse_multiply(SparseWorkspace& workspace,const SparseOrbitals& x,int columns,bool transpose,bool right,
                                const double* source,double* target)
{
    if (!x.entries || !columns) return;
    if (!workspace) workspace=std::make_shared<SparseWorkspaceOwner>();
    SparseWorkspaceOwner& cache=*static_cast<SparseWorkspaceOwner*>(workspace.get());
    SparseProduct op;
    const cudaDataType type=x.complex ? CUDA_C_64F : CUDA_R_64F;
    const cusparseIndexType_t index=CUSPARSE_INDEX_32I;
    int* offsets=const_cast<int*>(x.offsets);
    int* indices=const_cast<int*>(x.indices);
    double* values=const_cast<double*>(x.values);
    sparse_check(cusparseCreateCsr(&op.a,x.rows,x.cols,x.entries,offsets,indices,values,index,index,
                                   CUSPARSE_INDEX_BASE_ZERO,type));
    const int rows=transpose ? x.cols : x.rows;
    const int inner=transpose ? x.rows : x.cols;
    const cusparseOrder_t order=right ? CUSPARSE_ORDER_ROW : CUSPARSE_ORDER_COL;
    const int ldb=right ? columns : inner;
    const int ldc=right ? columns : rows;
    double* matrix=const_cast<double*>(source);
    sparse_check(cusparseCreateDnMat(&op.b,inner,columns,ldb,matrix,type,order));
    sparse_check(cusparseCreateDnMat(&op.c,rows,columns,ldc,target,type,order));
    const cusparseOperation_t ta=transpose ? CUSPARSE_OPERATION_TRANSPOSE : CUSPARSE_OPERATION_NON_TRANSPOSE;
    const cusparseOperation_t tb=CUSPARSE_OPERATION_NON_TRANSPOSE;
    const double one[2]={1.,0.};
    size_t bytes=0;
    // The forward products feed the regularized Gram solve. Even one ulp
    // of scheduling noise here can change the density response. CSR_ALG3
    // has a fixed reduction order and requires a non-transposed sparse A.
    const cusparseSpMMAlg_t algorithm=transpose ? CUSPARSE_SPMM_ALG_DEFAULT : CUSPARSE_SPMM_CSR_ALG3;
    sparse_check(cusparseSpMM_bufferSize(cache.handle,ta,tb,one,op.a,op.b,one,op.c,type,algorithm,&bytes));
    cache.reserve(bytes);
    sparse_check(cusparseSpMM(cache.handle,ta,tb,one,op.a,op.b,one,op.c,type,algorithm,cache.scratch));
}

__global__ void overlap_entries(int rows,int n,int r,int first,const double* ids,double* a,double* gram,
                                const double* diagonal,double* scale,double re,double im,
                                bool complex_density,bool pair,bool reverse)
{
    const int row=blockIdx.x*blockDim.x+threadIdx.x;
    const int col=first+blockIdx.y;
    if (row>=rows || col>=n) return;
    const size_t pos=row+size_t(rows)*col;
    const size_t i=complex_density ? 2*pos : pos;
    const size_t j=pair ? 2*pos : pos;
    const bool origin=!r && int(ids[row])==col;
    if (reverse)
    {
        double weight=re*gram[j];
        if (pair) weight-=im*gram[j+1];
        if (origin) weight+=diagonal[col];
        a[i]*=weight;
        if (complex_density) a[i+1]*=weight;
    }
    else
    {
        double square=a[i]*a[i];
        if (complex_density) square+=a[i+1]*a[i+1];
        if (origin) scale[col]=1./fmax(1.e-15,sqrt(square));
        gram[j]+=re*square;
        if (pair) gram[j+1]+=im*square;
    }
}

extern "C" void project_overlap(int rows,int n,int r,const double* ids,double* a,double* gram,
                                const double* diagonal,double* scale,double re,double im,
                                bool complex_density,bool pair,bool reverse)
{
    if (!rows) return;
    for (int first=0; first<n; first+=65535)
    {
        const int width=std::min(65535,n-first);
        const dim3 blocks((size_t(rows)+255)/256,width);
        overlap_entries<<<blocks,256>>>(rows,n,r,first,ids,a,gram,diagonal,scale,re,im,complex_density,pair,reverse);
    }
    sampling_check("Bloch pair projection");
}
}
#endif
