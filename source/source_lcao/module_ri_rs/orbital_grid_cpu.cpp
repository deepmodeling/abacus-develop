#include "rirs_cpu_backend.h"
#include "orbital_grid.h"
#include "source_base/ylm.h"

namespace rirs
{
namespace sparse
{
namespace
{
double radius(const ShellPoint& p, const OrbitalImage& s)
{
    const double x = p.x-s.x;
    const double y = p.y-s.y;
    const double z = p.z-s.z;
    return std::sqrt(x*x+y*y+z*z);
}

template<bool reverse>
void eval_nao_shell_orbitals(const OrbitalBasis<CPU>& basis, const OrbitalImage& s,
                             const ShellPoint& p, double r, int stride, double* phi,
                             double* grad, Row& ylm)
{
    const RadialOrbital* shells = basis.shells.data;
    const double* table = basis.radial.data;
    const double inv = r >= 1.e-9 ? 1./r : 0.;
    const int lmax = shells[s.end-1].l;
    const double scale = reverse ? inv : (r < 1.e-10 ? 0. : 1./r);
    const double u[] = {(p.x-s.x)*scale,(p.y-s.y)*scale,(p.z-s.z)*scale};
    double dy[108];
    if (reverse)
    {
        ylm.resize(36);
        ModuleBase::Ylm::grad_rl_sph_harm(lmax,u[0],u[1],u[2],ylm.data(),dy);
    }
    else
    {
        const double z = r < 1.e-10 ? 1. : u[2];
        ModuleBase::Ylm::sph_harm(lmax,u[0],u[1],z,ylm);
    }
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

struct Pullback
{
    Row force;
    Row rotation;
    int stress;
    Pullback(size_t n, int nat) : force(n), rotation(9)
    {
        stress = n > size_t(3*nat) ? 3*nat : 0;
    }
    void collect(Row& gradient, Row& moment) const
    {
        for (size_t i = 0; i < force.size(); ++i) gradient[i] += force[i];
        if (stress)
            for (int i = 0; i < 9; ++i) moment[i] += rotation[i];
    }
};

template<bool reverse>
void evaluate(const OrbitalBasis<CPU>& basis, const std::vector<OrbitalImage>& sites,
              const OrbitalImage& origin, const ShellPoint* points, int width, double* phi,
              Pullback* bar, bool rotate)
{
    Row ylm;
    for (const OrbitalImage& s : sites)
    {
        const double arm[] = {s.x-origin.x,s.y-origin.y,s.z-origin.z};
        for (int j = 0; j < width; ++j)
        {
            const ShellPoint& point = points[j];
            const double r = radius(point,s);
            if (r >= s.radius) continue;
            double grad[3] = {};
            double* values = phi+j;
            eval_nao_shell_orbitals<reverse>(basis,s,point,r,width,values,grad,ylm);
            if (!reverse) continue;
            const double offset[] = {point.x-origin.x,point.y-origin.y,point.z-origin.z};
            for (int i = 0; i < 3; ++i)
            {
                if (s.atom != origin.atom)
                {
                    bar->force[3*s.atom+i] += grad[i];
                    bar->force[3*origin.atom+i] -= grad[i];
                }
                if (!bar->stress) continue;
                for (int k = 0; k < 3; ++k)
                {
                    bar->force[bar->stress+3*i+k] += grad[i]*arm[k];
                    bar->rotation[3*i+k] -= grad[i]*(rotate ? arm[k] : offset[k]);
                }
            }
        }
    }
}

double angular(const ShellPoint& p, const OrbitalImage& center, const ShellNode& u)
{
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
    return sum;
}

struct Slice
{
    int first;
    int width;
    int start;
    int count;
};
}

template<>
std::vector<int> OrbitalGrid<CPU>::intersecting(const std::vector<OrbitalImage>& candidates)
{
    const int count = dimension(candidates.size());
    std::vector<int> hit(count);
#pragma omp parallel for schedule(dynamic,8)
    for (int i = 0; i < count; ++i)
        for (const ShellPoint& p : points)
            if (radius(p,candidates[i]) < candidates[i].radius)
            {
                hit[i] = 1;
                break;
            }
    return hit;
}

template<>
Row OrbitalGrid<CPU>::values() const
{
    Row phi(rows*columns.size());
    evaluate<false>(basis,centers.storage,origin,points.data(),rows,phi.data(),nullptr,false);
    return phi;
}

template<>
void OrbitalGrid<CPU>::forces(const Row& bar, Row& gradient, Row& rotation, int nat, bool rotate) const
{
    Row phi = bar;
    Pullback local(gradient.size(),nat);
    evaluate<true>(basis,centers.storage,origin,points.data(),rows,phi.data(),&local,rotate);
    local.collect(gradient,rotation);
}

template<>
Row OrbitalGrid<CPU>::project(const Row& xb, int n, const std::vector<ShellNode>& offsets, const Row& angles,
                              const Row* seed, Row& gradient, Row& rotation, double* weights, int nat) const
{
    const int m = dimension(columns.size());
    std::vector<Slice> slices;
    int start = 0;
    for (int first = 0; first < rows;)
    {
        const int shell = points[first].shell;
        int end = first+1;
        while (end < rows && points[end].shell == shell) ++end;
        int last = start;
        while (last < int(offsets.size()) && offsets[last].shell == shell) ++last;
        slices.push_back({first,end-first,start,last-start});
        first = end;
        start = last;
    }
    const int shells = dimension(slices.size());
    const int workers = cpu::threads();
    std::vector<Pullback> local(workers,Pullback(gradient.size(),nat));
    std::vector<Row> bars(workers);
    if (seed)
        for (Row& bar : bars) bar.resize(xb.size());
    Row out(seed ? xb.size() : n*offsets.size());
#pragma omp parallel
    {
        const int worker = cpu::thread();
        Row phi;
        Row map;
        Row overlap;
        Row response;
#pragma omp for schedule(static,1)
        for (int l = 0; l < shells; ++l)
        {
            const Slice& shell = slices[l];
            const int w = shell.width;
            const int count = shell.count;
            const ShellPoint* p = points.data()+shell.first;
            phi.assign(size_t(m)*w,0.);
            map.resize(size_t(w)*count);
            overlap.resize(size_t(n)*w);
            evaluate<false>(basis,centers.storage,origin,p,w,phi.data(),nullptr,false);
            BlasConnector::gemm('T','N',w,n,m,1.,phi.data(),w,xb.data(),n,0.,overlap.data(),n);
            for (int j = 0; j < count; ++j)
            {
                const int k = shell.start+j;
                for (int i = 0; i < w; ++i) map[i+w*j] = angles[k]*angular(p[i],origin,offsets[k]);
            }
            if (seed)
            {
                response.resize(overlap.size());
                const double* dh = seed->data()+size_t(n)*shell.start;
                BlasConnector::gemm('T','N',w,n,count,1.,map.data(),w,dh,n,0.,response.data(),n);
            }
            for (int j = 0; j < w; ++j)
            {
                double dw = 0.;
                for (int i = 0; i < n; ++i)
                {
                    const int pos = i+n*j;
                    double& v = overlap[pos];
                    if (seed)
                    {
                        dw += response[pos]*v*v;
                        v = 2.*response[pos]*v*p[j].measure;
                    }
                    else v = v*v*p[j].measure;
                }
                if (seed) weights[shell.first+j] = dw*p[j].measure;
            }
            if (!seed)
            {
                double* h = out.data()+size_t(n)*shell.start;
                BlasConnector::gemm('N','N',count,n,w,1.,map.data(),w,overlap.data(),n,0.,h,n);
                continue;
            }
            double* bar = bars[worker].data();
            BlasConnector::gemm('N','N',m,n,w,1.,phi.data(),w,overlap.data(),n,1.,bar,n);
            BlasConnector::gemm('N','T',m,w,n,1.,xb.data(),n,overlap.data(),n,0.,phi.data(),w);
            evaluate<true>(basis,centers.storage,origin,p,w,phi.data(),&local[worker],true);
        }
    }
    if (seed)
        for (int i = 0; i < workers; ++i)
        {
            local[i].collect(gradient,rotation);
            for (size_t j = 0; j < out.size(); ++j) out[j] += bars[i][j];
        }
    return out;
}
}
}
