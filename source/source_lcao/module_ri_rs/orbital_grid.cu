#include "orbital_grid.h"
#include "source_base/kernels/cuda/sph_harm_gpu.cuh"
#include <map>

namespace rirs
{
namespace sparse
{
namespace
{
constexpr int threads = 128;

__device__ double length(double x, double y, double z)
{
    return sqrt(x*x+y*y+z*z);
}

__global__ void intersect(int n, const ShellPoint* points, const OrbitalImage* centers, int* hit)
{
    const OrbitalImage s = centers[blockIdx.x];
    for (int j = threadIdx.x; j < n; j += blockDim.x)
    {
        const ShellPoint p = points[j];
        if (length(p.x-s.x,p.y-s.y,p.z-s.z) < s.radius)
        {
            atomicExch(hit+blockIdx.x,1);
            break;
        }
    }
}

/// Hermite interpolation and the angular derivative tangent to the unit sphere.
template<bool reverse>
__device__ void orbitals(const RadialOrbital* shells, const double* table, const OrbitalImage& s,
                         const ShellPoint& p, int stride, double* phi, double* grad)
{
    const double x = p.x-s.x;
    const double y = p.y-s.y;
    const double z = p.z-s.z;
    const double r = length(x,y,z);
    if (r >= s.radius) return;
    const double inv = r >= 1.e-9 ? 1./r : 0.;
    const int lmax = shells[s.end-1].l;
    const double u[] = {x*inv,y*inv,z*inv};
    double ylm[36];
    double dy[108];
    if (reverse) ModuleBase::grad_rl_sph_harm(lmax,u[0],u[1],u[2],ylm,dy);
    else ModuleBase::sph_harm(lmax,x,y,z,ylm);
    int col = s.column;
    for (int i = s.begin; i < s.end; ++i)
    {
        const RadialOrbital ao = shells[i];
        const int l = ao.l;
        const int count = 2*l+1;
        if (r < ao.cutoff)
        {
            const double h = ao.step;
            const int j = int(r/h);
            const double t = r/h-j;
            const double v = 1.-t;
            const double* a = table+ao.start+2*j;
            const double f = v*v*((1.+2.*t)*a[0]+h*t*a[1])+t*t*((3.-2.*t)*a[2]-h*v*a[3]);
            const double df = 6.*t*v*(a[2]-a[0])/h+v*(1.-3.*t)*a[1]+t*(3.*t-2.)*a[3];
            for (int m = 0; m < count; ++m)
            {
                const int k = l*l+m;
                double* value = phi+size_t(col+m)*stride;
                if (!reverse) atomicAdd(value,f*ylm[k]);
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
    for (int d = warpSize/2; d; d /= 2) v += __shfl_down_sync(0xffffffffu,v,d);
    return v;
}

/// Each warp sums one image's Pulay force before scattering it to both
/// owners. The physical KS basis stays in the laboratory frame.
template<bool reverse>
__global__ void evaluate(int n, const ShellPoint* points, const OrbitalImage* centers, OrbitalImage host,
                         const RadialOrbital* shells, const double* table, double* phi, double* force,
                         int stress, bool rotate)
{
    const int j = blockIdx.x*blockDim.x+threadIdx.x;
    const OrbitalImage s = centers[blockIdx.y];
    double grad[3] = {};
    ShellPoint p{};
    if (j < n)
    {
        p = points[j];
        orbitals<reverse>(shells,table,s,p,n,phi+j,grad);
    }
    if (!reverse) return;
    const double arm[] = {s.x-host.x,s.y-host.y,s.z-host.z};
    const double offset[] = {p.x-host.x,p.y-host.y,p.z-host.z};
    const bool first = threadIdx.x%warpSize == 0;
    for (int i = 0; i < 3; ++i)
    {
        const double sum = warp_sum(grad[i]);
        if (first && s.atom != host.atom && sum)
        {
            atomicAdd(force+3*s.atom+i,sum);
            atomicAdd(force+3*host.atom+i,-sum);
        }
        if (!stress) continue;
        for (int k = 0; k < 3; ++k)
        {
            const double virial = sum*arm[k];
            const double moment = rotate ? virial : warp_sum(grad[i]*offset[k]);
            if (first && virial) atomicAdd(force+stress+3*i+k,virial);
            if (first && moment) atomicAdd(force+stress+9+3*i+k,-moment);
        }
    }
}

/// Addition theorem for a Lebedev shell, including the output angular measure.
__global__ void angular_map(int n, int count, const ShellPoint* points, OrbitalImage center,
                            const ShellNode* offsets, const double* angles, double* map)
{
    const int id = blockIdx.x*blockDim.x+threadIdx.x;
    if (id >= n*count) return;
    const ShellPoint p = points[id%n];
    const ShellNode u = offsets[id/n];
    const double r2 = u.x*u.x+u.y*u.y+u.z*u.z;
    const double x = ((p.x-center.x)*u.x+(p.y-center.y)*u.y+(p.z-center.z)*u.z)/r2;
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

__global__ void moment(const ShellPoint* points, int n, double* overlap, const double* seed, double* weights)
{
    const int j = blockIdx.x;
    double dw = 0.;
    const double w = points[j].measure;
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
    if (threadIdx.x%warpSize == 0) atomicAdd(weights+j,w*sum);
}

void multiply(cublasHandle_t handle, int m, int n, int k, const double* a, const double* b,
              double* c, bool transpose_a, bool transpose_b, double beta)
{
    const double alpha = 1.;
    const cublasOperation_t left = transpose_a ? CUBLAS_OP_T : CUBLAS_OP_N;
    const cublasOperation_t right = transpose_b ? CUBLAS_OP_T : CUBLAS_OP_N;
    const int lda = transpose_a ? k : m;
    const int ldb = transpose_b ? n : k;
    distributed::check(cublasDgemm(handle,left,right,m,n,k,&alpha,a,lda,b,ldb,&beta,c,m),"RI-RS shell projection");
}

void collect(const Buffer& forces, Row& gradient, Row& rotation, int stress)
{
    distributed::download(gradient.data(),forces.data,gradient.size());
    if (stress) distributed::download(rotation.data(),forces.data+gradient.size(),9);
}

int prepare(Buffer& force, const Row& gradient, const Row& rotation, int nat)
{
    force.reserve(gradient.size()+9);
    distributed::upload(force.data,gradient.data(),gradient.size());
    distributed::upload(force.data+gradient.size(),rotation.data(),9);
    return gradient.size() > size_t(3*nat) ? 3*nat : 0;
}
}

OrbitalGrid::OrbitalGrid(const OrbitalBasis& orbitals, const FinePoints& samples, const Geometry& g,
                         const Mesh& mesh, const ImageCells& bins, int owner)
    : basis(orbitals), points(samples)
{
    rows = dimension(points.size());
    const ShellPoint* coordinates = upload_records(cloud,points);
    const Point center = g.centers[g.origins[owner]];
    origin = {center.x,center.y,center.z,0.,owner,0,0,0};
    std::vector<OrbitalImage> candidates;
    const double reach = 2.*g.grid_radius;
    for (size_t j : bins.within(g.centers,center,reach))
    {
        const int b = g.images[j].first;
        const int t = g.type[b];
        const int cell = mesh.index(g.images[j].second);
        const int label = cell*g.ao.back()+g.ao[b];
        const Point s = g.centers[j];
        candidates.push_back({s.x,s.y,s.z,g.ao_radius[t],b,label,basis.start[t],basis.start[t+1]});
    }
    const int count = dimension(candidates.size());
    const OrbitalImage* device = upload_records(centers,candidates);
    DeviceBuffer<int> mask;
    mask.zero(count);
    intersect<<<count,threads>>>(rows,coordinates,device,mask.data);
    std::vector<int> hit(count);
    distributed::download(hit.data(),mask.data,count);
    std::map<int,int> widths;
    std::vector<OrbitalImage> selected;
    for (int i = 0; i < count; ++i)
        if (hit[i])
        {
            selected.push_back(candidates[i]);
            widths[candidates[i].column] = g.width(candidates[i].atom);
        }
    for (std::map<int,int>::value_type& block : widths)
    {
        const int width = block.second;
        block.second = dimension(columns.size());
        for (int i = 0; i < width; ++i) columns.push_back(block.first+i);
    }
    for (OrbitalImage& s : selected) s.column = widths.at(s.column);
    images = dimension(selected.size());
    upload_records(centers,selected);
}

Row OrbitalGrid::values() const
{
    Row host(rows*columns.size());
    Buffer phi;
    phi.zero(host.size());
    const dim3 blocks((rows+threads-1)/threads,images);
    const ShellPoint* p = reinterpret_cast<const ShellPoint*>(cloud.data);
    const OrbitalImage* sites = reinterpret_cast<const OrbitalImage*>(centers.data);
    const RadialOrbital* shells = reinterpret_cast<const RadialOrbital*>(basis.shells.data);
    evaluate<false><<<blocks,threads>>>(rows,p,sites,origin,shells,basis.radial.data,phi.data,nullptr,0,false);
    distributed::download(host.data(),phi.data,host.size());
    return host;
}

void OrbitalGrid::forces(const Row& bar, Row& gradient, Row& rotation, int nat, bool rotate) const
{
    Buffer phi;
    Buffer force;
    phi.load(bar);
    const int stress = prepare(force,gradient,rotation,nat);
    const dim3 blocks((rows+threads-1)/threads,images);
    const ShellPoint* p = reinterpret_cast<const ShellPoint*>(cloud.data);
    const OrbitalImage* sites = reinterpret_cast<const OrbitalImage*>(centers.data);
    const RadialOrbital* shells = reinterpret_cast<const RadialOrbital*>(basis.shells.data);
    evaluate<true><<<blocks,threads>>>(rows,p,sites,origin,shells,basis.radial.data,phi.data,force.data,stress,rotate);
    collect(force,gradient,rotation,stress);
}

Row OrbitalGrid::project(const Row& xb, int n, const std::vector<ShellNode>& offsets, const Row& angles,
                         const Row* seed, Row& gradient, Row& rotation, double* weights, int nat) const
{
    BlasHandle blas;
    Buffer phi;
    Buffer overlap;
    Buffer harmonics;
    Buffer map;
    Buffer response;
    Buffer metric;
    Buffer bar;
    Buffer force;
    Buffer nodes;
    Buffer angle;
    const ShellPoint* p = reinterpret_cast<const ShellPoint*>(cloud.data);
    const OrbitalImage* sites = reinterpret_cast<const OrbitalImage*>(centers.data);
    const RadialOrbital* shells = reinterpret_cast<const RadialOrbital*>(basis.shells.data);
    const ShellNode* reduced = upload_records(nodes,offsets);
    angle.load(angles);
    metric.load(xb);
    const int m = dimension(columns.size());
    const int stress = seed ? prepare(force,gradient,rotation,nat) : 0;
    if (seed) bar.zero(xb.size());
    Row out(seed ? xb.size() : n*offsets.size());
    size_t start = 0;
    for (int first = 0; first < rows;)
    {
        const int shell = points[first].shell;
        int end = first+1;
        while (end < rows && points[end].shell == shell) ++end;
        const int width = end-first;
        size_t last = start;
        while (last < offsets.size() && offsets[last].shell == shell) ++last;
        const int count = dimension(last-start);
        const dim3 blocks((width+threads-1)/threads,images);
        phi.zero(size_t(m)*width);
        overlap.reserve(size_t(n)*width);
        map.reserve(size_t(width)*count);
        harmonics.reserve(size_t(n)*count);
        evaluate<false><<<blocks,threads>>>(width,p+first,sites,origin,shells,basis.radial.data,phi.data,nullptr,0,false);
        multiply(blas.handle,n,width,m,metric.data,phi.data,overlap.data,false,true,0.);
        angular_map<<<(width*count+threads-1)/threads,threads>>>(width,count,p+first,origin,reduced+start,
                                                                angle.data+start,map.data);
        if (seed)
        {
            distributed::upload(harmonics.data,seed->data()+n*start,size_t(n)*count);
            response.reserve(size_t(n)*width);
            multiply(blas.handle,n,width,count,harmonics.data,map.data,response.data,false,true,0.);
            moment<<<width,threads>>>(p+first,n,overlap.data,response.data,weights+first);
            multiply(blas.handle,n,m,width,overlap.data,phi.data,bar.data,false,false,1.);
            multiply(blas.handle,width,m,n,overlap.data,metric.data,phi.data,true,false,0.);
            evaluate<true><<<blocks,threads>>>(width,p+first,sites,origin,shells,basis.radial.data,phi.data,
                                               force.data,stress,true);
        }
        else
        {
            moment<<<width,threads>>>(p+first,n,overlap.data,nullptr,nullptr);
            multiply(blas.handle,n,count,width,overlap.data,map.data,harmonics.data,false,false,0.);
            distributed::download(out.data()+n*start,harmonics.data,size_t(n)*count);
        }
        first = end;
        start = last;
    }
    if (seed)
    {
        distributed::download(out.data(),bar.data,out.size());
        collect(force,gradient,rotation,stress);
    }
    return out;
}
}
}
