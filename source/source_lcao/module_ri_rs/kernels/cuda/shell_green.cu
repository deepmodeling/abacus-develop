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

void check(cublasStatus_t status)
{
    if (status != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("HSE shell GEMM failed");
}

int blocks(size_t n)
{
    return (n+block_size-1)/block_size;
}

/// A gather supports masked columns, while scatter adds to overlapping injections.
template<bool gather>
__global__ void inject(size_t words, int rows, const int* slots, double* packed, double* block)
{
    const size_t k = size_t(blockIdx.x)*blockDim.x + threadIdx.x;
    if (k >= words) return;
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
__global__ void transfer(size_t words, int m, int n, const int* rows, double* from, double* to)
{
    const size_t k = size_t(blockIdx.x)*blockDim.x + threadIdx.x;
    if (k >= words) return;
    const size_t index = rows[k%m]+(k/m)*n;
    if (gather) to[k] = from[index];
    else from[index] += to[k];
}
}

template<>
void ShellGreen<Cuda>::load(int atom, int n, const double* z, const std::vector<ShellNode>& points,
                      const Row& transform, const std::vector<ShellNode>& equivalent)
{
    const int p = dimension(points.size());
    const int q = dimension(equivalent.size());
    if (!z || transform.size() != size_t(p)*q || !p || !q)
        throw std::invalid_argument("Invalid HSE charge dimensions");
    DomainCharges<Cuda>& a = fine[atom];
    a.rows = n;
    a.points = p;
    far.points = q;
    a.offsets.load(points);
    if (!far.offsets.data) far.offsets.load(equivalent);
    a.z = z;
    cached = -1;
    target.z.reserve(size_t(n)*p);
    distributed::upload(target.z.data,z,size_t(n)*p);
    far.z.reserve(size_t(n)*q);
    workspace.load(transform);
    const double one = 1.;
    const double zero = 0.;
    check(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,n,q,p,&one,target.z.data,n,
                      workspace.data,p,&zero,far.z.data,n));
    a.equivalent.resize(size_t(n)*q);
    distributed::download(a.equivalent.data(),far.z.data,a.equivalent.size());
}

template<>
void ShellGreen<Cuda>::pullback(int atom, const Row& transform, Row& zbar)
{
    DomainCharges<Cuda>& a = fine[atom];
    const int n = a.rows;
    const int p = a.points;
    const int q = far.points;
    workspace.load(transform);
    const double one = 1.;
    zbar.assign(size_t(n)*p,0.);
    Row distant(size_t(n)*q);
    for (const DomainCharges<Cuda>::Slice& slice : a.slices)
        for (int j = 0; j < p+q; ++j)
        {
            const int column = j < p ? j : j-p;
            const Row& source = j < p ? slice.bar : slice.far;
            Row& dest = j < p ? zbar : distant;
            const double* src = source.data()+size_t(column)*slice.count;
            std::copy(src,src+slice.count,dest.data()+slice.first+size_t(column)*n);
        }
    a.slices.clear();
    target.z.load(zbar);
    far.z.load(distant);
    check(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_T,n,p,q,&one,far.z.data,n,
                      workspace.data,p,&one,target.z.data,n));
    distributed::download(zbar.data(),target.z.data,zbar.size());
}

template<>
void ShellGreen<Cuda>::download_forces(Row& gradient)
{
    distributed::download(gradient.data(),forces.data,gradient.size());
    clear_projection();
}

template<>
void ShellGreen<Cuda>::deposit(const Panel<Cuda>& panel)
{
    DomainCharges<Cuda>& a = fine[panel.atom];
    const int m = panel.count;
    a.slices.push_back({panel.first,m,Row(size_t(m)*a.points),Row(size_t(m)*far.points)});
    DomainCharges<Cuda>::Slice& slice = a.slices.back();
    distributed::download(slice.bar.data(),panel.bar.data,slice.bar.size());
    distributed::download(slice.far.data(),panel.distant.data,slice.far.size());
}

template<>
void ShellGreen<Cuda>::start(int d, bool distant, const std::vector<int>& slots)
{
    if (distant)
    {
        far.rows = fine[d].rows;
        far.z.load(fine[d].equivalent);
    }
    else if (cached != d)
    {
        const DomainCharges<Cuda>& a = fine[d];
        target.rows = a.rows;
        target.points = a.points;
        const size_t count = size_t(a.rows)*a.points;
        target.z.reserve(count);
        distributed::upload(target.z.data,a.z,count);
        cached = d;
    }
    right = distant ? &far : &target;
    const int n = height;
    const int q = right->points;
    const int t = right->rows;
    columns.load(slots);
    const size_t words = size_t(n)*t;
    block.reserve(words);
    if (!reverse)
    {
        potential.zero(size_t(n)*q);
        return;
    }
    const double one = 1.;
    const double zero = 0.;
    inject<true><<<blocks(words),block_size>>>(words,n,columns.data,packed.data,block.data);
    potential.reserve(size_t(n)*q);
    check(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,n,q,t,&one,block.data,n,right->z.data,t,
                      &zero,potential.data,n));
}

/// One projected tile supplies both endpoint derivatives and the image virial.
template<>
void ShellGreen<Cuda>::interact(const Panel<Cuda>& left, int d, bool distant, const std::vector<Separation>& shifts)
{
    const int m = left.count;
    const int n = height;
    const int p = distant ? far.points : fine[left.atom].points;
    const int q = right->points;
    const int count = dimension(shifts.size());
    const double one = 1.;
    const double zero = 0.;
    const int tile = std::max(1,tile_capacity/p);
    const int virial = stress ? 3*nat : 0;
    upload_records(images,shifts);
    const Separation* image = reinterpret_cast<const Separation*>(images.data);
    const DeviceRecords<ShellNode>& first = distant ? far.offsets : fine[left.atom].offsets;
    const DeviceRecords<ShellNode>& second = distant ? right->offsets : fine[d].offsets;
    const ShellNode* source = first.data;
    for (int j = 0; j < q; j += tile)
    {
        const int w = std::min(tile,q-j);
        const size_t words = size_t(m)*w;
        kernel.reserve(size_t(p)*w);
        partial.reserve(words);
        const ShellNode* target = second.data+j;
        const dim3 threads(warp_width,block_size/warp_width);
        const dim3 panels((p+threads.x-1)/threads.x,(w+threads.y-1)/threads.y);
        shell_detail::green_pair<false><<<panels,threads>>>(grid,radial.data,source,target,p,w,count,image,
                                                            distant,kernel.data,nullptr,left.atom,d,0);
        const double* z = distant ? left.equivalent.data : left.z.data;
        if (!reverse)
        {
            check(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,m,w,p,&one,z,m,kernel.data,p,
                              &zero,partial.data,m));
            double* dest = potential.data+size_t(n)*j;
            transfer<false><<<blocks(words),block_size>>>(words,m,n,left.rows.data,dest,partial.data);
            continue;
        }
        double* src = potential.data+size_t(n)*j;
        transfer<true><<<blocks(words),block_size>>>(words,m,n,left.rows.data,src,partial.data);
        double* dz = distant ? left.distant.data : left.bar.data;
        // The transpose orientation supplies the identical second endpoint.
        // Count it twice for dZ, once per directed image for the virial.
        const double two = 2.;
        check(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_T,m,p,w,&two,partial.data,m,
                          kernel.data,p,&one,dz,m));
        check(cublasDgemm(handle,CUBLAS_OP_T,CUBLAS_OP_N,p,w,m,&one,z,m,partial.data,m,
                          &zero,kernel.data,p));
        shell_detail::green_pair<true><<<panels,threads>>>(grid,radial.data,source,target,p,w,count,image,
                                                           distant,kernel.data,forces.data,left.atom,d,virial);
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
    check(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_T,n,t,q,&one,potential.data,n,
                      right->z.data,t,&zero,block.data,n));
    const size_t words = size_t(n)*t;
    inject<false><<<blocks(words),block_size>>>(words,n,columns.data,packed.data,block.data);
}

template<>
Row ShellGreen<Cuda>::read()
{
    Row out(size_t(height)*width);
    distributed::download(out.data(),packed.data,out.size());
    return out;
}
}
}
