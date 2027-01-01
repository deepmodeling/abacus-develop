#include "rirs_cpu_backend.h"
#include "orbital_grid.h"
#include "source_base/ylm.h"

namespace rirs
{
namespace sparse
{
namespace
{
double radius(const QuadPoint& quad_pt, const NaoImage& image)
{
    const double x = quad_pt.x-image.x;
    const double y = quad_pt.y-image.y;
    const double z = quad_pt.z-image.z;
    const double r2 = x*x+y*y+z*z;
    return std::sqrt(r2);
}

template<bool reverse>
void eval_nao_shell(const NaoTable<CPU>& basis, const NaoImage& image,
                             const QuadPoint& quad_pt, double r, int stride, double* phi,
                             double* grad, RealArray& ylm)
{
    const RadialNao* shells = basis.shells.ptr;
    const double* table = basis.radial.ptr;
    const double inv = r >= grad_origin_tol ? 1./r : 0.;
    const int lmax = shells[image.end-1].l;
    constexpr double ylm_origin_tol = 1.e-10; // bohr
    const double scale = reverse ? inv : (r < ylm_origin_tol ? 0. : 1./r);
    const double u[] = {(quad_pt.x-image.x)*scale,(quad_pt.y-image.y)*scale,(quad_pt.z-image.z)*scale};
    double dy[max_grad_ylm];
    if (reverse)
    {
        ylm.resize(max_nao_ylm);
        ModuleBase::Ylm::grad_rl_sph_harm(lmax,u[0],u[1],u[2],ylm.data(),dy);
    }
    else
    {
        const double z = r < ylm_origin_tol ? 1. : u[2];
        ModuleBase::Ylm::sph_harm(lmax,u[0],u[1],z,ylm);
    }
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
                if (!reverse) *value += f*ylm[k];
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

struct NaoGrad
{
    RealArray force;
    RealArray rotation;
    int stress;
    NaoGrad(size_t n, int nat) : force(n), rotation(rot_components)
    {
        stress = n > size_t(3*nat) ? 3*nat : 0;
    }
    void sum_nao_forces(RealArray& gradient, RealArray& moment) const
    {
        for (size_t i = 0; i < force.size(); ++i) gradient[i] += force[i];
        if (stress)
            for (int i = 0; i < rot_components; ++i) moment[i] += rotation[i];
    }
};

template<bool reverse>
void sample_nao(const NaoTable<CPU>& basis, const std::vector<NaoImage>& sites,
              const NaoImage& origin, const QuadPoint* points, int width, int stride, double* phi,
              NaoGrad* bar, bool rotate_grid)
{
    RealArray ylm;
    for (const NaoImage& image : sites)
    {
        const double arm[] = {image.x-origin.x,image.y-origin.y,image.z-origin.z};
        for (int j = 0; j < width; ++j)
        {
            const QuadPoint& point = points[j];
            const double r = radius(point,image);
            if (r >= image.radius) continue;
            double grad[3] = {};
            double* nao_values = phi+j;
            eval_nao_shell<reverse>(basis,image,point,r,stride,nao_values,grad,ylm);
            if (!reverse) continue;
            const double offset[] = {point.x-origin.x,point.y-origin.y,point.z-origin.z};
            for (int i = 0; i < 3; ++i)
            {
                if (image.atom != origin.atom)
                {
                    bar->force[3*image.atom+i] += grad[i];
                    bar->force[3*origin.atom+i] -= grad[i];
                }
                if (!bar->stress) continue;
                for (int k = 0; k < 3; ++k)
                {
                    bar->force[bar->stress+3*i+k] += grad[i]*arm[k];
                    bar->rotation[3*i+k] -= grad[i]*(rotate_grid ? arm[k] : offset[k]);
                }
            }
        }
    }
}

int grid_workers(int npts)
{
    const int threads = cpu::threads();
    return std::min(npts,threads);
}

// Periodic images may share AO columns. Give each worker its own points
// and visit images in their original order within every column.
template<bool reverse>
void sample_grid(const NaoTable<CPU>& basis, const std::vector<NaoImage>& sites, const NaoImage& origin,
                 const QuadPoints& points, int npts, RealArray& phi, int workers, NaoGrad* grad_blocks, bool rotate_grid)
{
    if (!workers || phi.empty()) return;
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
    for (int i = 0; i < workers; ++i)
    {
        const size_t first = size_t(npts)*i/workers;
        const int count = size_t(npts)*(i+1)/workers-first;
        const QuadPoint* start = points.data()+first;
        double* values = phi.data()+first;
        NaoGrad* bar = reverse ? grad_blocks+i : nullptr;
        sample_nao<reverse>(basis,sites,origin,start,count,npts,values,bar,rotate_grid);
    }
}

double ylm_sum(const QuadPoint& quad_pt, const NaoImage& center, const ShellNode& u)
{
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
    return sum;
}

struct ShellBand
{
    int first;
    int width;
    int first_node;
    int count;
    size_t map_start;
};

struct PointBlock
{
    int shell;
    int offset;
    int width;
};
}

template<>
std::vector<int> NaoGrid<CPU>::find_ao_images(const std::vector<NaoImage>& candidates)
{
    const int count = dimension(candidates.size());
    std::vector<int> hit(count);
    constexpr int image_chunk = 8;
#pragma omp parallel for schedule(dynamic,image_chunk)
    for (int i = 0; i < count; ++i)
        for (const QuadPoint& quad_pt : points)
            if (radius(quad_pt,candidates[i]) < candidates[i].radius)
            {
                hit[i] = 1;
                break;
            }
    return hit;
}

template<>
RealArray NaoGrid<CPU>::nao_values() const
{
    const size_t nphi = npts*columns.size();
    RealArray phi(nphi);
    const int workers = grid_workers(npts);
    sample_grid<false>(basis,centers.storage,origin,points,npts,phi,workers,nullptr,fixed_grid);
    return phi;
}

template<>
void NaoGrid<CPU>::nao_forces(const RealArray& bar, RealArray& gradient, RealArray& rotation, int nat, bool rotate_grid) const
{
    RealArray phi = bar;
    const int workers = grid_workers(npts);
    const size_t dofs = gradient.size();
    const NaoGrad zero(dofs,nat);
    std::vector<NaoGrad> local(workers,zero);
    NaoGrad* grad_blocks = local.data();
    sample_grid<true>(basis,centers.storage,origin,points,npts,phi,workers,grad_blocks,rotate_grid);
    for (const NaoGrad& grad : local) grad.sum_nao_forces(gradient,rotation);
}

template<>
RealArray NaoGrid<CPU>::project_nao(const RealArray& xb, int n, const std::vector<ShellNode>& offsets, const RealArray& angles,
                              const RealArray* seed, RealArray& gradient, RealArray& rotation, double* weights, int nat) const
{
    const int m = dimension(columns.size());
    std::vector<ShellBand> slices;
    std::vector<PointBlock> blocks;
    constexpr int block_size = 128;
    size_t map_size = 0;
    int first_node = 0;
    for (int first = 0; first < npts;)
    {
        const int shell = points[first].shell;
        int end = first+1;
        while (end < npts && points[end].shell == shell) ++end;
        int last = first_node;
        while (last < int(offsets.size()) && offsets[last].shell == shell) ++last;
        const ShellBand band{first, end-first, first_node, last-first_node,map_size};
        const size_t slice_count = slices.size();
        const int index = dimension(slice_count);
        for (int i = 0; i < band.width; i += block_size)
        {
            const int rest = band.width-i;
            const int width = std::min(block_size,rest);
            blocks.push_back({index,i,width});
        }
        map_size += size_t(band.width)*band.count;
        slices.push_back(band);
        first = end;
        first_node = last;
    }
    const size_t slice_count = slices.size();
    const size_t block_count = blocks.size();
    const int shells = dimension(slice_count);
    const int tasks = dimension(block_count);
    const int threads = cpu::threads();
    const int workers = std::min(threads,tasks);
    const size_t nproj = seed ? xb.size() : n*offsets.size();
    RealArray out(nproj);
    if (!workers) return out;
    std::vector<NaoGrad> local;
    std::vector<RealArray> bars;
    if (seed)
    {
        const size_t dofs = gradient.size();
        const NaoGrad zero_grad(dofs,nat);
        local.assign(workers,zero_grad);
        bars.resize(workers);
        for (RealArray& bar : bars) bar.resize(nproj);
    }
    // Assemble complete shells before the forward quadrature so point
    // scheduling never changes the summation order of the fitted charges.
    const size_t map_elems = seed ? 0 : map_size;
    const size_t rho_elems = seed ? 0 : size_t(n)*npts;
    RealArray harmonics(map_elems);
    RealArray density(rho_elems);
#pragma omp parallel num_threads(workers) if (workers > 1)
    {
        const int worker = cpu::thread();
        RealArray phi;
        RealArray ylm_map;
        RealArray overlap;
        RealArray response;
        constexpr double unit_scale = 1.;
        constexpr double overwrite = 0.;
        constexpr double accumulate = 1.;
        constexpr char trans = 'T';
        constexpr char direct = 'N';
#pragma omp for schedule(dynamic)
        for (int l = 0; l < tasks; ++l)
        {
            const PointBlock& part = blocks[l];
            const ShellBand& shell = slices[part.shell];
            const int first = shell.first+part.offset;
            const int w = part.width;
            const int count = shell.count;
            const QuadPoint* quad_pt = points.data()+first;
            const size_t nphi = size_t(m)*w;
            const size_t nmap = size_t(w)*count;
            const size_t noverlap = size_t(n)*w;
            phi.assign(nphi,overwrite);
            if (seed)
            {
                ylm_map.resize(nmap);
                overlap.resize(noverlap);
            }
            const int stride = seed ? w : shell.width;
            double* map = seed ? ylm_map.data() : harmonics.data()+shell.map_start+part.offset;
            double* rho = seed ? overlap.data() : density.data()+size_t(n)*first;
            double* orbitals = phi.data();
            const double* coeffs = xb.data();
            sample_nao<false>(basis,centers.storage,origin,quad_pt,w,w,orbitals,nullptr,fixed_grid);
            BlasConnector::gemm(trans,direct,w,n,m,unit_scale,orbitals,w,coeffs,n,overwrite,rho,n);
            for (int j = 0; j < count; ++j)
            {
                const int k = shell.first_node+j;
                for (int i = 0; i < w; ++i) map[i+stride*j] = angles[k]*ylm_sum(quad_pt[i],origin,offsets[k]);
            }
            if (seed)
            {
                response.resize(noverlap);
                const double* dh = seed->data()+size_t(n)*shell.first_node;
                double* drho = response.data();
                BlasConnector::gemm(trans,direct,w,n,count,unit_scale,map,w,dh,n,overwrite,drho,n);
            }
            for (int j = 0; j < w; ++j)
            {
                double dw = 0.;
                for (int i = 0; i < n; ++i)
                {
                    const int pos = i+n*j;
                    double& v = rho[pos];
                    if (seed)
                    {
                        dw += response[pos]*v*v;
                        v = 2.*response[pos]*v*quad_pt[j].quad_weight;
                    }
                    else v = v*v*quad_pt[j].quad_weight;
                }
                if (seed) weights[first+j] = dw*quad_pt[j].quad_weight;
            }
            if (!seed) continue;
            double* bar = bars[worker].data();
            BlasConnector::gemm(direct,direct,m,n,w,unit_scale,orbitals,w,rho,n,accumulate,bar,n);
            BlasConnector::gemm(direct,trans,m,w,n,unit_scale,coeffs,n,rho,n,overwrite,orbitals,w);
            sample_nao<true>(basis,centers.storage,origin,quad_pt,w,w,orbitals,&local[worker],rotating_grid);
        }
        if (!seed)
        {
#pragma omp for schedule(dynamic)
            for (int i = 0; i < shells; ++i)
            {
                const ShellBand& shell = slices[i];
                const int w = shell.width;
                const double* map = harmonics.data()+shell.map_start;
                const double* rho = density.data()+size_t(n)*shell.first;
                double* h = out.data()+size_t(n)*shell.first_node;
                BlasConnector::gemm(direct,direct,shell.count,n,w,unit_scale,map,w,rho,n,overwrite,h,n);
            }
        }
        else
        {
#pragma omp for schedule(static)
            for (size_t j = 0; j < nproj; ++j)
                for (const RealArray& bar : bars)
                    out[j] += bar[j];
        }
    }
    if (seed)
        for (const NaoGrad& grad : local) grad.sum_nao_forces(gradient,rotation);
    return out;
}
}
}
