#include "shell_kernel.cuh"
#include "../../shell_green.h"
#include "rirs_cuda_backend.h"

namespace rirs
{
namespace sparse
{
namespace
{
constexpr int block_size = 256;
constexpr int tile_capacity = 4 << 20;
constexpr int warp_width = 32;
constexpr bool gather_rows = true;
constexpr bool scatter_rows = false;
constexpr bool calc_field = false;
constexpr bool calc_deriv = true;

void check_blas(cublasStatus_t status)
{
    if (status != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("HSE shell GEMM failed");
}

int launch_blocks(size_t n)
{
    return (n+block_size-1)/block_size;
}

/// A gather supports masked columns, while scatter adds to overlapping injections.
template<bool gather>
__global__ void inject_rows(size_t tile_elems, int rows, const int* slots, double* packed, double* block)
{
    const size_t k = size_t(blockIdx.x)*blockDim.x + threadIdx.x;
    if (k >= tile_elems) return;
    const int col = slots[k/rows];
    if (col < 0)
    {
        if (gather) block[k] = 0.;
        return;
    }
    const size_t index = size_t(col)*rows+k%rows;
    if (gather) block[k] = packed[index];
    else atomicAdd(packed+index,block[k]);
}

/// The row labels of one owner are unique within a domain.
template<bool gather>
__global__ void move_rows(size_t tile_elems, int m, int n, const int* rows, double* from, double* to)
{
    const size_t k = size_t(blockIdx.x)*blockDim.x + threadIdx.x;
    if (k >= tile_elems) return;
    const size_t index = rows[k%m]+(k/m)*n;
    if (gather) to[k] = from[index];
    else from[index] += to[k];
}
}

template<>
void ShellGreen<Cuda>::load(int atom, int n, const double* z, const std::vector<ShellNode>& points,
                      const RealArray& transform, const std::vector<ShellNode>& equivalent)
{
    const int p = dimension(points.size());
    const int q = dimension(equivalent.size());
    const bool empty_shell = !p || !q;
    const bool bad_shape = transform.size() != size_t(p)*q;
    if (!z || bad_shape || empty_shell)
        throw std::invalid_argument("Invalid HSE charge dimensions");
    DomainCharges<Cuda>& domain_q = fine[atom];
    domain_q.rows = n;
    domain_q.points = p;
    far.points = q;
    domain_q.offsets.load(points);
    if (!far.offsets.ptr) far.offsets.load(equivalent);
    domain_q.z = z;
    cached = -1;
    const size_t fine_elems = size_t(n)*p;
    const size_t far_elems = size_t(n)*q;
    target.z.reserve(fine_elems);
    distributed::upload(target.z.ptr,z,fine_elems);
    far.z.reserve(far_elems);
    proj_work.load(transform);
    const double one = 1.;
    const double zero = 0.;
    const cublasStatus_t status = cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,n,q,p,&one,target.z.ptr,n,
                                              proj_work.ptr,p,&zero,far.z.ptr,n);
    check_blas(status);
    domain_q.equivalent.resize(far_elems);
    distributed::download(domain_q.equivalent.data(),far.z.ptr,domain_q.equivalent.size());
}

template<>
void ShellGreen<Cuda>::pullback(int atom, const RealArray& transform, RealArray& zbar)
{
    DomainCharges<Cuda>& domain_q = fine[atom];
    const int n = domain_q.rows;
    const int p = domain_q.points;
    const int q = far.points;
    proj_work.load(transform);
    const double one = 1.;
    zbar.assign(size_t(n)*p,0.);
    RealArray distant(size_t(n)*q);
    for (const DomainCharges<Cuda>::ChargeSlice& slice : domain_q.slices)
        for (int j = 0; j < p+q; ++j)
        {
            const int column = j < p ? j : j-p;
            const RealArray& source = j < p ? slice.bar : slice.far;
            RealArray& dest = j < p ? zbar : distant;
            const double* grad_col = source.data()+size_t(column)*slice.count;
            double* dst_col = dest.data()+slice.first+size_t(column)*n;
            std::copy_n(grad_col,slice.count,dst_col);
        }
    domain_q.slices.clear();
    target.z.load(zbar);
    far.z.load(distant);
    const cublasStatus_t status = cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_T,n,p,q,&one,far.z.ptr,n,
                                              proj_work.ptr,p,&one,target.z.ptr,n);
    check_blas(status);
    distributed::download(zbar.data(),target.z.ptr,zbar.size());
}

template<>
void ShellGreen<Cuda>::download_forces(RealArray& gradient)
{
    distributed::download(gradient.data(),forces.ptr,gradient.size());
    reset_proj();
}

template<>
void ShellGreen<Cuda>::deposit(const ChargePanel<Cuda>& panel)
{
    DomainCharges<Cuda>& domain_q = fine[panel.atom];
    const int m = panel.count;
    const size_t fine_elems = size_t(m)*domain_q.points;
    const size_t far_elems = size_t(m)*far.points;
    domain_q.slices.push_back({panel.first,m,RealArray(fine_elems),RealArray(far_elems)});
    DomainCharges<Cuda>::ChargeSlice& slice = domain_q.slices.back();
    distributed::download(slice.bar.data(),panel.bar.ptr,slice.bar.size());
    distributed::download(slice.far.data(),panel.distant.ptr,slice.far.size());
}

template<>
void ShellGreen<Cuda>::begin_pair(int d, bool distant, const std::vector<int>& slots)
{
    if (distant)
    {
        far.rows = fine[d].rows;
        far.z.load(fine[d].equivalent);
    }
    else if (cached != d)
    {
        const DomainCharges<Cuda>& domain_q = fine[d];
        target.rows = domain_q.rows;
        target.points = domain_q.points;
        const size_t count = size_t(domain_q.rows)*domain_q.points;
        target.z.reserve(count);
        distributed::upload(target.z.ptr,domain_q.z,count);
        cached = d;
    }
    right = distant ? &far : &target;
    const int n = height;
    const int q = right->points;
    const int t = right->rows;
    columns.load(slots);
    const size_t tile_elems = size_t(n)*t;
    const size_t pot_elems = size_t(n)*q;
    block.reserve(tile_elems);
    if (!reverse)
    {
        potential.zero(pot_elems);
        return;
    }
    const double one = 1.;
    const double zero = 0.;
    const int nblocks = launch_blocks(tile_elems);
    inject_rows<gather_rows><<<nblocks,block_size>>>(tile_elems,n,columns.ptr,packed.ptr,block.ptr);
    potential.reserve(pot_elems);
    const cublasStatus_t status = cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,n,q,t,&one,block.ptr,n,
                                              right->z.ptr,t,&zero,potential.ptr,n);
    check_blas(status);
}

/// One projected tile supplies both endpoint derivatives and the image virial.
template<>
void ShellGreen<Cuda>::interact(const ChargePanel<Cuda>& left, int d, bool distant, const std::vector<Separation>& shifts)
{
    const int m = left.count;
    const int n = height;
    const int p = distant ? far.points : fine[left.atom].points;
    const int q = right->points;
    const int count = dimension(shifts.size());
    const double one = 1.;
    const double zero = 0.;
    constexpr int min_cols = 1;
    constexpr int no_virial = 0;
    const int max_cols = tile_capacity/p;
    const int tile = std::max(min_cols,max_cols);
    const int virial = stress ? 3*nat : 0;
    upload_records(images,shifts);
    const Separation* image = reinterpret_cast<const Separation*>(images.ptr);
    const DeviceRecords<ShellNode>& first = distant ? far.offsets : fine[left.atom].offsets;
    const DeviceRecords<ShellNode>& second = distant ? right->offsets : fine[d].offsets;
    const ShellNode* source = first.ptr;
    for (int j = 0; j < q; j += tile)
    {
        const int cols_left = q-j;
        const int w = std::min(tile,cols_left);
        const size_t tile_elems = size_t(m)*w;
        const size_t kernel_elems = size_t(p)*w;
        const int nblocks = launch_blocks(tile_elems);
        kernel.reserve(kernel_elems);
        partial.reserve(tile_elems);
        const ShellNode* target = second.ptr+j;
        constexpr int warps = block_size/warp_width;
        const dim3 threads(warp_width,warps);
        const int panels_x = (p+threads.x-1)/threads.x;
        const int panels_y = (w+threads.y-1)/threads.y;
        const dim3 panels(panels_x,panels_y);
        shell_detail::green_pair<calc_field><<<panels,threads>>>(radial_green,radial.ptr,source,target,p,w,count,image,
                                                                  distant,kernel.ptr,nullptr,left.atom,d,no_virial);
        const double* z = distant ? left.equivalent.ptr : left.z.ptr;
        double* pot_col = potential.ptr+size_t(n)*j;
        if (!reverse)
        {
            const cublasStatus_t status = cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,m,w,p,&one,z,m,
                                                      kernel.ptr,p,&zero,partial.ptr,m);
            check_blas(status);
            move_rows<scatter_rows><<<nblocks,block_size>>>(tile_elems,m,n,left.rows.ptr,pot_col,partial.ptr);
            continue;
        }
        move_rows<gather_rows><<<nblocks,block_size>>>(tile_elems,m,n,left.rows.ptr,pot_col,partial.ptr);
        double* dz = distant ? left.distant.ptr : left.bar.ptr;
        // The transpose orientation supplies the identical second endpoint.
        // Count it twice for dZ, once per directed image for the virial.
        const double two = 2.;
        const cublasStatus_t dz_status = cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_T,m,p,w,&two,partial.ptr,m,
                                                     kernel.ptr,p,&one,dz,m);
        check_blas(dz_status);
        const cublasStatus_t dk_status = cublasDgemm(handle,CUBLAS_OP_T,CUBLAS_OP_N,p,w,m,&one,z,m,
                                                     partial.ptr,m,&zero,kernel.ptr,p);
        check_blas(dk_status);
        shell_detail::green_pair<calc_deriv><<<panels,threads>>>(radial_green,radial.ptr,source,target,p,w,count,image,
                                                           distant,kernel.ptr,forces.ptr,left.atom,d,virial);
    }
}

template<>
void ShellGreen<Cuda>::finish(const std::vector<int>& slots)
{
    const int n = height;
    const int t = dimension(slots.size());
    const int q = right->points;
    const double one = 1.;
    const double zero = 0.;
    if (reverse) return;
    const cublasStatus_t status = cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_T,n,t,q,&one,potential.ptr,n,
                                              right->z.ptr,t,&zero,block.ptr,n);
    check_blas(status);
    const size_t tile_elems = size_t(n)*t;
    const int nblocks = launch_blocks(tile_elems);
    inject_rows<scatter_rows><<<nblocks,block_size>>>(tile_elems,n,columns.ptr,packed.ptr,block.ptr);
}

template<>
RealArray ShellGreen<Cuda>::read()
{
    RealArray out(size_t(height)*width);
    distributed::download(out.data(),packed.ptr,out.size());
    return out;
}
}
}
