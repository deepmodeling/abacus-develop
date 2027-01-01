#include "../../orbital_grid.h"
#include "rirs_cuda_backend.h"
#include "source_base/kernels/cuda/sph_harm_gpu.cuh"

namespace rirs
{
namespace sparse
{
namespace
{
constexpr int threads = 128;
constexpr int no_stress = 0;

__device__ double length(double x, double y, double z)
{
    const double r2 = x*x+y*y+z*z;
    return sqrt(r2);
}

__global__ void mark_ao_images(int n, const QuadPoint* points, const NaoImage* centers, int* hit)
{
    const NaoImage image = centers[blockIdx.x];
    for (int j = threadIdx.x; j < n; j += blockDim.x)
    {
        const QuadPoint quad_pt = points[j];
        const double dx = quad_pt.x-image.x;
        const double dy = quad_pt.y-image.y;
        const double dz = quad_pt.z-image.z;
        if (length(dx,dy,dz) < image.radius)
        {
            constexpr int overlaps = 1;
            int* image_hit = hit+blockIdx.x;
            atomicExch(image_hit,overlaps);
            break;
        }
    }
}

/// Hermite interpolation and the angular derivative tangent to the unit sphere.
template<bool reverse>
__device__ void eval_nao_shell(const RadialNao* shells, const double* table,
                                        const NaoImage& image, const QuadPoint& quad_pt, int stride,
                                        double* phi, double* grad)
{
    const double x = quad_pt.x-image.x;
    const double y = quad_pt.y-image.y;
    const double z = quad_pt.z-image.z;
    const double r = length(x,y,z);
    if (r >= image.radius) return;
    const double inv = r >= grad_origin_tol ? 1./r : 0.;
    const int lmax = shells[image.end-1].l;
    const double u[] = {x*inv,y*inv,z*inv};
    double ylm[max_nao_ylm];
    double dy[max_grad_ylm];
    if (reverse) ModuleBase::grad_rl_sph_harm(lmax,u[0],u[1],u[2],ylm,dy);
    else ModuleBase::sph_harm(lmax,x,y,z,ylm);
    int col = image.column;
    for (int i = image.begin; i < image.end; ++i)
    {
        const RadialNao ao = shells[i];
        const int l = ao.l;
        const int count = 2*l+1;
        if (r < ao.cutoff)
        {
            const double h = ao.step;
            const double radial_pos = r/h;
            const int j = int(radial_pos);
            const double t = radial_pos-j;
            const double v = 1.-t;
            const double* psi_knots = table+ao.radial_offset+2*j;
            const double f = v*v*((1.+2.*t)*psi_knots[0]+h*t*psi_knots[1])+t*t*((3.-2.*t)*psi_knots[2]-h*v*psi_knots[3]);
            const double df = 6.*t*v*(psi_knots[2]-psi_knots[0])/h+v*(1.-3.*t)*psi_knots[1]+t*(3.*t-2.)*psi_knots[3];
            for (int m = 0; m < count; ++m)
            {
                const int k = l*l+m;
                double* value = phi+size_t(col+m)*stride;
                if (!reverse)
                {
                    const double orbital = f*ylm[k];
                    atomicAdd(value,orbital);
                }
                else
                {
                    const double radial = (df-l*f*inv)*ylm[k];
                    for (int d = 0; d < 3; ++d)
                        grad[d] += *value*(f*inv*dy[3*k+d]+radial*u[d]);
                }
            }
        }
        col += count;
    }
}

__device__ double warp_sum(double v)
{
    constexpr unsigned full_mask = 0xffffffffu;
    for (int d = warpSize/2; d; d /= 2) v += __shfl_down_sync(full_mask,v,d);
    return v;
}

/// Each warp sums one image's Pulay force before scattering it to both
/// owners. The physical KS basis stays in the laboratory frame.
template<bool reverse>
__global__ void sample_nao(int n, const QuadPoint* points, const NaoImage* centers, NaoImage host,
                         const RadialNao* shells, const double* table, double* phi, double* force,
                         int stress, bool rotate_grid)
{
    const int j = blockIdx.x*blockDim.x+threadIdx.x;
    const NaoImage image = centers[blockIdx.y];
    double grad[3] = {};
    QuadPoint quad_pt{};
    if (j < n)
    {
        quad_pt = points[j];
        double* phi_row = phi+j;
        eval_nao_shell<reverse>(shells,table,image,quad_pt,n,phi_row,grad);
    }
    if (!reverse) return;
    const double arm[] = {image.x-host.x,image.y-host.y,image.z-host.z};
    const double offset[] = {quad_pt.x-host.x,quad_pt.y-host.y,quad_pt.z-host.z};
    const bool first = threadIdx.x%warpSize == 0;
    for (int i = 0; i < 3; ++i)
    {
        const double sum = warp_sum(grad[i]);
        const bool atom_pair = image.atom != host.atom && sum;
        if (first && atom_pair)
        {
            double* image_force = force+3*image.atom+i;
            double* host_force = force+3*host.atom+i;
            const double reaction = -sum;
            atomicAdd(image_force,sum);
            atomicAdd(host_force,reaction);
        }
        if (!stress) continue;
        for (int k = 0; k < 3; ++k)
        {
            const double virial = sum*arm[k];
            const double torque = grad[i]*offset[k];
            const double moment = rotate_grid ? virial : warp_sum(torque);
            if (!first) continue;
            double* strain_grad = force+stress+3*i+k;
            double* rot_grad = strain_grad+rot_components;
            const double rot_term = -moment;
            if (virial) atomicAdd(strain_grad,virial);
            if (moment) atomicAdd(rot_grad,rot_term);
        }
    }
}

/// Addition theorem for a Lebedev shell, including the output angular measure.
__global__ void ylm_map(int n, int count, const QuadPoint* points, NaoImage center,
                            const ShellNode* offsets, const double* angles, double* map)
{
    const int id = blockIdx.x*blockDim.x+threadIdx.x;
    if (id >= n*count) return;
    const QuadPoint quad_pt = points[id%n];
    const ShellNode u = offsets[id/n];
    const double r2 = u.x*u.x+u.y*u.y+u.z*u.z;
    const double x = ((quad_pt.x-center.x)*u.x+(quad_pt.y-center.y)*u.y+(quad_pt.z-center.z)*u.z)/r2;
    double last = 0.;
    double value = 1.;
    double sum = 1.;
    for (int l = 1; l <= u.order; ++l)
    {
        const double next = ((2*l-1)*x*value-(l-1)*last)/l;
        sum += (2*l+1)*next;
        last = value;
        value = next;
    }
    map[id] = angles[id/n]*sum;
}

__global__ void weight_overlap(const QuadPoint* points, int n, double* overlap, const double* seed, double* weights)
{
    const int j = blockIdx.x;
    double dw = 0.;
    const double w = points[j].quad_weight;
    for (int i = threadIdx.x; i < n; i += blockDim.x)
    {
        const int pos = i+n*j;
        const double v = overlap[pos];
        if (seed)
        {
            dw += seed[pos]*v*v;
            overlap[pos] = 2.*seed[pos]*v*w;
        }
        else overlap[pos] = v*v*w;
    }
    if (!seed) return;
    const double sum = warp_sum(dw);
    double* dw_point = weights+j;
    const double weighted = w*sum;
    if (threadIdx.x%warpSize == 0) atomicAdd(dw_point,weighted);
}

void panel_gemm(cublasHandle_t handle, int m, int n, int k, const double* a, const double* b,
              double* c, bool transpose_a, bool transpose_b, double beta)
{
    const double alpha = 1.;
    const cublasOperation_t left = transpose_a ? CUBLAS_OP_T : CUBLAS_OP_N;
    const cublasOperation_t right = transpose_b ? CUBLAS_OP_T : CUBLAS_OP_N;
    const int lda = transpose_a ? k : m;
    const int ldb = transpose_b ? n : k;
    const cublasStatus_t status = cublasDgemm(handle,left,right,m,n,k,&alpha,a,lda,b,ldb,&beta,c,m);
    distributed::check(status,"RI-RS shell projection");
}

void sum_nao_forces(const Buffer& nao_forces, RealArray& gradient, RealArray& rotation, int stress)
{
    distributed::download(gradient.data(),nao_forces.ptr,gradient.size());
    if (stress)
    {
        const double* rot_grad = nao_forces.ptr+gradient.size();
        distributed::download(rotation.data(),rot_grad,rot_components);
    }
}

int load_nao_force(Buffer& force, const RealArray& gradient, const RealArray& rotation, int nat)
{
    const size_t ngrad = gradient.size()+rot_components;
    force.reserve(ngrad);
    distributed::upload(force.ptr,gradient.data(),gradient.size());
    double* rot_grad = force.ptr+gradient.size();
    distributed::upload(rot_grad,rotation.data(),rot_components);
    return gradient.size() > size_t(3*nat) ? 3*nat : 0;
}
}

template<>
std::vector<int> NaoGrid<Cuda>::find_ao_images(const std::vector<NaoImage>& candidates)
{
    const int count = dimension(candidates.size());
    quad_pts.load(points);
    centers.load(candidates);
    CudaBuffer<int> mask;
    mask.zero(count);
    mark_ao_images<<<count,threads>>>(npts,quad_pts.ptr,centers.ptr,mask.ptr);
    std::vector<int> hit(count);
    distributed::download(hit.data(),mask.ptr,count);
    return hit;
}

template<>
RealArray NaoGrid<Cuda>::nao_values() const
{
    RealArray host(npts*columns.size());
    Buffer phi;
    phi.zero(host.size());
    const int point_groups = (npts+threads-1)/threads;
    const dim3 launch_grid(point_groups,images);
    const QuadPoint* quad_pt = quad_pts.ptr;
    const NaoImage* sites = centers.ptr;
    const RadialNao* shells = basis.shells.ptr;
    sample_nao<false><<<launch_grid,threads>>>(npts,quad_pt,sites,origin,shells,basis.radial.ptr,phi.ptr,nullptr,no_stress,fixed_grid);
    distributed::download(host.data(),phi.ptr,host.size());
    return host;
}

template<>
void NaoGrid<Cuda>::nao_forces(const RealArray& bar, RealArray& gradient, RealArray& rotation, int nat, bool rotate_grid) const
{
    Buffer phi;
    Buffer force;
    phi.load(bar);
    const int stress = load_nao_force(force,gradient,rotation,nat);
    const int point_groups = (npts+threads-1)/threads;
    const dim3 launch_grid(point_groups,images);
    const QuadPoint* quad_pt = quad_pts.ptr;
    const NaoImage* sites = centers.ptr;
    const RadialNao* shells = basis.shells.ptr;
    sample_nao<true><<<launch_grid,threads>>>(npts,quad_pt,sites,origin,shells,basis.radial.ptr,phi.ptr,force.ptr,stress,rotate_grid);
    sum_nao_forces(force,gradient,rotation,stress);
}

template<>
RealArray NaoGrid<Cuda>::project_nao(const RealArray& xb, int n, const std::vector<ShellNode>& offsets, const RealArray& angles,
                         const RealArray* seed, RealArray& gradient, RealArray& rotation, double* weights, int nat) const
{
    BlasHandle blas;
    Buffer phi;
    Buffer overlap;
    Buffer harmonics;
    Buffer map;
    Buffer response;
    Buffer xw_buf;
    Buffer bar;
    Buffer force;
    Buffer nodes;
    Buffer angle;
    const QuadPoint* quad_pt = quad_pts.ptr;
    const NaoImage* sites = centers.ptr;
    const RadialNao* shells = basis.shells.ptr;
    const ShellNode* reduced = upload_records(nodes,offsets);
    angle.load(angles);
    xw_buf.load(xb);
    const int m = dimension(columns.size());
    const int stress = seed ? load_nao_force(force,gradient,rotation,nat) : 0;
    if (seed) bar.zero(xb.size());
    const size_t nproj = seed ? xb.size() : n*offsets.size();
    RealArray out(nproj);
    constexpr bool trans = true;
    constexpr bool direct = false;
    constexpr double overwrite = 0.;
    constexpr double accumulate = 1.;
    size_t first_node = 0;
    for (int first = 0; first < npts;)
    {
        const int shell = points[first].shell;
        int end = first+1;
        while (end < npts && points[end].shell == shell) ++end;
        const int width = end-first;
        size_t last = first_node;
        while (last < offsets.size() && offsets[last].shell == shell) ++last;
        const size_t node_span = last-first_node;
        const int count = dimension(node_span);
        const int point_groups = (width+threads-1)/threads;
        const dim3 launch_grid(point_groups,images);
        const size_t nphi = size_t(m)*width;
        const size_t noverlap = size_t(n)*width;
        const size_t nmap = size_t(width)*count;
        const size_t nharm = size_t(n)*count;
        phi.zero(nphi);
        overlap.reserve(noverlap);
        map.reserve(nmap);
        harmonics.reserve(nharm);
        const QuadPoint* quad_band = quad_pt+first;
        const ShellNode* shell_nodes = reduced+first_node;
        const double* node_angles = angle.ptr+first_node;
        const int map_groups = (width*count+threads-1)/threads;
        sample_nao<false><<<launch_grid,threads>>>(width,quad_band,sites,origin,shells,basis.radial.ptr,
                                             phi.ptr,nullptr,no_stress,fixed_grid);
        panel_gemm(blas.handle,n,width,m,xw_buf.ptr,phi.ptr,overlap.ptr,direct,trans,overwrite);
        ylm_map<<<map_groups,threads>>>(width,count,quad_band,origin,shell_nodes,node_angles,map.ptr);
        if (seed)
        {
            const double* seed_col = seed->data()+n*first_node;
            distributed::upload(harmonics.ptr,seed_col,nharm);
            response.reserve(noverlap);
            panel_gemm(blas.handle,n,width,count,harmonics.ptr,map.ptr,response.ptr,direct,trans,overwrite);
            double* weight_band = weights+first;
            weight_overlap<<<width,threads>>>(quad_band,n,overlap.ptr,response.ptr,weight_band);
            panel_gemm(blas.handle,n,m,width,overlap.ptr,phi.ptr,bar.ptr,direct,direct,accumulate);
            panel_gemm(blas.handle,width,m,n,overlap.ptr,xw_buf.ptr,phi.ptr,trans,direct,overwrite);
            sample_nao<true><<<launch_grid,threads>>>(width,quad_band,sites,origin,shells,basis.radial.ptr,phi.ptr,
                                               force.ptr,stress,rotating_grid);
        }
        else
        {
            weight_overlap<<<width,threads>>>(quad_band,n,overlap.ptr,nullptr,nullptr);
            panel_gemm(blas.handle,n,count,width,overlap.ptr,map.ptr,harmonics.ptr,direct,direct,overwrite);
            double* proj_col = out.data()+n*first_node;
            distributed::download(proj_col,harmonics.ptr,nharm);
        }
        first = end;
        first_node = last;
    }
    if (seed)
    {
        distributed::download(out.data(),bar.ptr,out.size());
        sum_nao_forces(force,gradient,rotation,stress);
    }
    return out;
}
}
}
