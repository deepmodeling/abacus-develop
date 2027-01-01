#include "rirs_cpu_backend.h"
#include "shell_green.h"
#include "shell_kernel.h"
#include <array>

namespace rirs
{
namespace sparse
{
using namespace shell_detail;

template<>
void ShellGreen<CPU>::load(int atom, int n, const double* z, const std::vector<ShellNode>& points,
                           const Row& transform, const std::vector<ShellNode>& equivalent)
{
    const int p = dimension(points.size());
    const int q = dimension(equivalent.size());
    if (!z || transform.size() != size_t(p)*q || !p || !q)
        throw std::invalid_argument("Invalid HSE charge dimensions");
    DomainCharges<CPU>& a = fine[atom];
    a.rows = n;
    a.points = p;
    far.points = q;
    a.offsets.load(points);
    if (!far.offsets.data) far.offsets.load(equivalent);
    a.z = z;
    a.equivalent.resize(size_t(n)*q);
    cpu::gemm('N','N',n,q,p,1.,z,transform.data(),0.,a.equivalent.data());
}

template<>
void ShellGreen<CPU>::pullback(int atom, const Row& transform, Row& zbar)
{
    DomainCharges<CPU>& a = fine[atom];
    const int n = a.rows;
    const int p = a.points;
    const int q = far.points;
    zbar.assign(size_t(n)*p,0.);
    Row distant(size_t(n)*q);
    for (const DomainCharges<CPU>::Slice& slice : a.slices)
        for (int j = 0; j < p+q; ++j)
        {
            const int column = j < p ? j : j-p;
            const Row& source = j < p ? slice.bar : slice.far;
            Row& dest = j < p ? zbar : distant;
            const double* src = source.data()+size_t(column)*slice.count;
            std::copy(src,src+slice.count,dest.data()+slice.first+size_t(column)*n);
        }
    a.slices.clear();
    cpu::gemm('N','T',n,p,q,1.,distant.data(),transform.data(),1.,zbar.data());
}

template<>
void ShellGreen<CPU>::download_forces(Row& gradient)
{
    std::copy_n(forces.data,gradient.size(),gradient.data());
    clear_projection();
}

template<>
void ShellGreen<CPU>::deposit(const Panel<CPU>& panel)
{
    fine[panel.atom].slices.push_back({panel.first,panel.count,panel.bar.storage,panel.distant.storage});
}

template<>
void ShellGreen<CPU>::start(int d, bool distant, const std::vector<int>& slots)
{
    const DomainCharges<CPU>& a = fine[d];
    right = distant ? &far : &target;
    right->rows = a.rows;
    if (!distant) target.points = a.points;
    const double* z = distant ? a.equivalent.data() : a.z;
    const int n = height;
    const int q = right->points;
    const int t = right->rows;
    columns.load(slots);
    block.zero(size_t(n)*t);
    potential.zero(size_t(n)*q);
    if (reverse)
    {
        for (int j = 0; j < t; ++j)
            if (slots[j] >= 0) std::copy_n(packed.data+size_t(slots[j])*n,n,block.data+size_t(j)*n);
        cpu::gemm('N','N',n,q,t,1.,block.data,z,0.,potential.data);
    }
    source_z = z;
}

namespace
{
using Derivative = std::array<double,12>;
constexpr int band = 96;

// The radius and spline are common to a whole shell. Evaluate its Legendre
// recurrence across angles, preserving the scalar summation order in l.
void project_shell(const RadialGreen& grid, const double* radial, const ShellNode* s, int count,
                   double x, double y, double z, double* values)
{
    const RadialSpline spline = radial_spline(grid,radial,*s,x,y,z);
    double mu[band];
    double prev[band];
    double p[band];
    for (int i = 0; i < count; ++i)
    {
        mu[i] = (x*s[i].x+y*s[i].y+z*s[i].z)*spline.inv/spline.rho;
        prev[i] = 0.;
        p[i] = 1.;
        values[i] = 0.;
    }
    for (int l = 0; l <= s->order; ++l)
    {
        const double coefficient = spline.value(l);
        const double reciprocal = 1./(l+1.);
#pragma omp simd
        for (int i = 0; i < count; ++i)
        {
            values[i] += p[i]*coefficient;
            const double next = ((2*l+1)*mu[i]*p[i]-l*prev[i])*reciprocal;
            prev[i] = p[i];
            p[i] = next;
        }
    }
}

int shell_span(const ShellNode* nodes, int remaining)
{
    int n = 1;
    while (n < remaining && n < band && nodes[n].shell == nodes->shell && nodes[n].order == nodes->order) ++n;
    return n;
}

void near_kernel(const RadialGreen& grid, const double* radial, const ShellNode* source,
                 const ShellNode* target, const std::vector<Separation>& shifts, int p, int q, double* kernel)
{
    double forward[band][band];
    double backward[band];
    std::fill_n(kernel,size_t(p)*q,0.);
    for (const Separation& h : shifts)
        for (int j = 0; j < q;)
        {
            const ShellNode* t = target+j;
            const int cols = shell_span(t,q-j);
            for (int i = 0; i < p;)
            {
                const ShellNode* s = source+i;
                const int rows = shell_span(s,p-i);
                for (int b = 0; b < cols; ++b)
                {
                    const double x = h.x+t[b].x;
                    const double y = h.y+t[b].y;
                    const double z = h.z+t[b].z;
                    project_shell(grid,radial,s,rows,x,y,z,forward[b]);
                }
                for (int a = 0; a < rows; ++a)
                {
                    const double x = s[a].x-h.x;
                    const double y = s[a].y-h.y;
                    const double z = s[a].z-h.z;
                    project_shell(grid,radial,t,cols,x,y,z,backward);
                    for (int b = 0; b < cols; ++b)
                    {
                        const double smooth = smooth_field<false>(grid,s[a],t[b],h,false).value;
                        kernel[size_t(j+b)*p+i+a] += h.scale*(smooth+.5*(forward[b][a]+backward[b]));
                    }
                }
                i += rows;
            }
            j += cols;
        }
}

// Project one band of source rows against all targets. Each band owns
// disjoint charge derivatives. The pair force and virial are thread-local.
void contract_band(const RadialGreen& grid, const double* radial, const ShellNode* source,
                   const ShellNode* target, const std::vector<Separation>& shifts, bool distant,
                   int m, int p, int q, const double* z, double* potential, double* dz,
                   double* kernel, Derivative& gradient, bool stress)
{
    if (!distant)
    {
        near_kernel(grid,radial,source,target,shifts,p,q,kernel);
    }
    else
    {
        for (int j = 0; j < q; ++j)
            for (int i = 0; i < p; ++i)
            {
                double sum = 0.;
                for (const Separation& h : shifts)
                {
                    const Field f = smooth_field<false>(grid,source[i],target[j],h,true);
                    sum += h.scale*f.value;
                }
                kernel[size_t(j)*p+i] = sum;
            }
    }
    if (!dz)
    {
        BlasConnector::gemm('N','N',q,m,p,1.,kernel,p,z,m,1.,potential,m);
        return;
    }
    BlasConnector::gemm('T','N',p,m,q,2.,kernel,p,potential,m,1.,dz,m);
    BlasConnector::gemm('N','T',q,p,m,1.,potential,m,z,m,0.,kernel,p);
    for (const Separation& h : shifts)
    {
        const double delta[] = {h.x,h.y,h.z};
        double force[3] = {};
        for (int j = 0; j < q; ++j)
            for (int i = 0; i < p; ++i)
            {
                const Field f = screened_field<true>(grid,radial,source[i],target[j],h,distant);
                const double seed = -kernel[size_t(j)*p+i];
                const double v[] = {f.x,f.y,f.z};
                for (int k = 0; k < 3; ++k) force[k] += seed*(h.scale*v[k]+f.value*h.slope*delta[k]);
            }
        for (int k = 0; k < 3; ++k)
        {
            gradient[k] += force[k];
            if (stress)
                for (int l = 0; l < 3; ++l) gradient[3+3*k+l] += force[k]*delta[l];
        }
    }
}
}

template<>
void ShellGreen<CPU>::interact(const Panel<CPU>& left, int d, bool distant,
                               const std::vector<Separation>& shifts)
{
    const int m = left.count;
    const int n = height;
    const int p = distant ? far.points : fine[left.atom].points;
    const int q = right->points;
    const ShellNode* source = distant ? far.offsets.data : fine[left.atom].offsets.data;
    const ShellNode* dest = distant ? far.offsets.data : fine[d].offsets.data;
    const double* z = distant ? left.equivalent.data : left.z.data;
    double* dz = distant ? left.distant.data : left.bar.data;
    const int workers = std::min(cpu::threads(),std::max(1,p/16));
    const int tile = std::min(q,256);
    const size_t stride = size_t(m)*tile;
    std::vector<Derivative> gradients(workers);
    kernel.storage.resize(size_t(band)*tile*workers);
    partial.storage.resize(stride*workers);
    for (int j = 0; j < q; j += tile)
    {
        const int w = std::min(tile,q-j);
        double* v = potential.data+size_t(j)*n;
        if (reverse)
            for (int col = 0; col < w; ++col)
                for (int i = 0; i < m; ++i)
                    partial.storage[size_t(col)*m+i] = v[size_t(col)*n+left.rows.data[i]];
        if (!reverse) std::fill(partial.storage.begin(),partial.storage.end(),0.);
        const int step = std::min(band,(p+workers-1)/workers);
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
        for (int begin = 0; begin < p; begin += step)
        {
            const int thread = cpu::thread();
            const int rows = std::min(step,p-begin);
            const ShellNode* s = source+begin;
            const ShellNode* t = dest+j;
            const double* coefficients = z+size_t(m)*begin;
            double* bar = reverse ? dz+size_t(m)*begin : nullptr;
            double* buffer = partial.storage.data()+(reverse ? 0 : stride*thread);
            double* k = kernel.storage.data()+size_t(band)*tile*thread;
            contract_band(grid,radial.data,s,t,shifts,distant,m,rows,w,coefficients,buffer,bar,
                          k,gradients[thread],stress);
        }
        if (!reverse)
            for (int worker = 0; worker < workers; ++worker)
                for (int col = 0; col < w; ++col)
                    for (int i = 0; i < m; ++i)
                        v[size_t(col)*n+left.rows.data[i]] += partial.storage[stride*worker+size_t(col)*m+i];
    }
    if (reverse)
        for (const Derivative& g : gradients)
        {
            if (left.atom != d)
                for (int k = 0; k < 3; ++k)
                {
                    forces.data[3*d+k] += g[k];
                    forces.data[3*left.atom+k] -= g[k];
                }
            if (stress)
                for (int k = 0; k < 9; ++k) forces.data[3*nat+k] += g[3+k];
        }
}

template<>
void ShellGreen<CPU>::finish(const std::vector<int>& slots)
{
    if (reverse) return;
    const int t = dimension(slots.size());
    cpu::gemm('N','T',height,t,right->points,1.,potential.data,source_z,0.,block.data);
    for (int j = 0; j < t; ++j)
        if (slots[j] >= 0)
            for (int i = 0; i < height; ++i)
                packed.data[size_t(slots[j])*height+i] += block.data[size_t(j)*height+i];
}

template<>
Row ShellGreen<CPU>::read()
{
    return packed.storage;
}
}
}
