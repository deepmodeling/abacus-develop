#include "rirs_cpu_backend.h"
#include "shell_green.h"
#include "shell_kernel.h"
#include <array>

namespace rirs
{
namespace sparse
{
using namespace shell_detail;
namespace
{
constexpr double unit_scale = 1.;
constexpr double overwrite = 0.;
constexpr double add_to_tile = 1.;
constexpr double both_ends = 2.;
constexpr bool near_field = false;
constexpr bool far_field = true;
}

template<>
void ShellGreen<CPU>::load(int atom, int n, const double* z, const std::vector<ShellNode>& points,
                           const RealArray& transform, const std::vector<ShellNode>& equivalent)
{
    const int p = dimension(points.size());
    const int q = dimension(equivalent.size());
    const bool empty_shell = !p || !q;
    const bool bad_shape = transform.size() != size_t(p)*q;
    if (!z || bad_shape || empty_shell)
        throw std::invalid_argument("Invalid HSE charge dimensions");
    DomainCharges<CPU>& domain_q = fine[atom];
    domain_q.rows = n;
    domain_q.points = p;
    far.points = q;
    domain_q.offsets.load(points);
    if (!far.offsets.ptr) far.offsets.load(equivalent);
    domain_q.z = z;
    const size_t far_elems = size_t(n)*q;
    domain_q.equivalent.resize(far_elems);
    cpu::gemm('N','N',n,q,p,unit_scale,z,transform.data(),overwrite,domain_q.equivalent.data());
}

template<>
void ShellGreen<CPU>::pullback(int atom, const RealArray& transform, RealArray& zbar)
{
    DomainCharges<CPU>& domain_q = fine[atom];
    const int n = domain_q.rows;
    const int p = domain_q.points;
    const int q = far.points;
    zbar.assign(size_t(n)*p,0.);
    RealArray distant(size_t(n)*q);
    for (const DomainCharges<CPU>::ChargeSlice& slice : domain_q.slices)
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
    cpu::gemm('N','T',n,p,q,unit_scale,distant.data(),transform.data(),add_to_tile,zbar.data());
}

template<>
void ShellGreen<CPU>::download_forces(RealArray& gradient)
{
    std::copy_n(forces.ptr,gradient.size(),gradient.data());
    reset_proj();
}

template<>
void ShellGreen<CPU>::deposit(const ChargePanel<CPU>& panel)
{
    fine[panel.atom].slices.push_back({panel.first,panel.count,panel.bar.storage,panel.distant.storage});
}

template<>
void ShellGreen<CPU>::begin_pair(int d, bool distant, const std::vector<int>& slots)
{
    const DomainCharges<CPU>& domain_q = fine[d];
    right = distant ? &far : &target;
    right->rows = domain_q.rows;
    if (!distant) target.points = domain_q.points;
    const double* z = distant ? domain_q.equivalent.data() : domain_q.z;
    const int n = height;
    const int q = right->points;
    const int t = right->rows;
    columns.load(slots);
    const size_t tile_elems = size_t(n)*t;
    const size_t pot_elems = size_t(n)*q;
    block.zero(tile_elems);
    potential.zero(pot_elems);
    if (reverse)
    {
        for (int j = 0; j < t; ++j)
        {
            if (slots[j] < 0) continue;
            const double* src_col = packed.ptr+size_t(slots[j])*n;
            double* dst_col = block.ptr+size_t(j)*n;
            std::copy_n(src_col,n,dst_col);
        }
        cpu::gemm('N','N',n,q,t,unit_scale,block.ptr,z,overwrite,potential.ptr);
    }
    source_z = z;
}

namespace
{
using PairDeriv = std::array<double,12>;
constexpr int band = 96;

// The radius and spline are common to a whole shell. Evaluate its Legendre
// recurrence across angles, preserving the scalar summation order in l.
void project_shell(const RadialGreen& radial_green, const double* radial, const ShellNode* s, int count,
                   double x, double y, double z, double* values)
{
    const RadialSpline spline = radial_spline(radial_green,radial,*s,x,y,z);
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
    const int limit = std::min(remaining,band);
    while (n < limit)
    {
        if (nodes[n].shell != nodes->shell) break;
        if (nodes[n].order != nodes->order) break;
        ++n;
    }
    return n;
}

void near_kernel(const RadialGreen& radial_green, const double* radial, const ShellNode* source,
                 const ShellNode* target, const std::vector<Separation>& shifts, int p, int q, double* kernel)
{
    double forward[band][band];
    double backward[band];
    const size_t kernel_elems = size_t(p)*q;
    std::fill_n(kernel,kernel_elems,0.);
    for (const Separation& h : shifts)
        for (int j = 0; j < q;)
        {
            const ShellNode* t = target+j;
            const int cols_left = q-j;
            const int cols = shell_span(t,cols_left);
            for (int i = 0; i < p;)
            {
                const ShellNode* s = source+i;
                const int rows_left = p-i;
                const int rows = shell_span(s,rows_left);
                for (int itarget = 0; itarget < cols; ++itarget)
                {
                    const double x = h.x+t[itarget].x;
                    const double y = h.y+t[itarget].y;
                    const double z = h.z+t[itarget].z;
                    project_shell(radial_green,radial,s,rows,x,y,z,forward[itarget]);
                }
                for (int isrc = 0; isrc < rows; ++isrc)
                {
                    const double x = s[isrc].x-h.x;
                    const double y = s[isrc].y-h.y;
                    const double z = s[isrc].z-h.z;
                    project_shell(radial_green,radial,t,cols,x,y,z,backward);
                    for (int itarget = 0; itarget < cols; ++itarget)
                    {
                        const double smooth = smooth_field<false>(radial_green,s[isrc],t[itarget],h,near_field).value;
                        kernel[size_t(j+itarget)*p+i+isrc] += h.scale*(smooth+.5*(forward[itarget][isrc]+backward[itarget]));
                    }
                }
                i += rows;
            }
            j += cols;
        }
}

// Project one band of source rows against all targets. Each band owns
// disjoint charge derivatives. The pair force and virial are thread-local.
void contract_band(const RadialGreen& radial_green, const double* radial, const ShellNode* source,
                   const ShellNode* target, const std::vector<Separation>& shifts, bool distant,
                   int m, int p, int q, const double* z, double* potential, double* dz,
                   double* kernel, PairDeriv& gradient, bool stress)
{
    if (!distant)
    {
        near_kernel(radial_green,radial,source,target,shifts,p,q,kernel);
    }
    else
    {
        for (int j = 0; j < q; ++j)
            for (int i = 0; i < p; ++i)
            {
                double sum = 0.;
                for (const Separation& h : shifts)
                {
                    const PairField f = smooth_field<false>(radial_green,source[i],target[j],h,far_field);
                    sum += h.scale*f.value;
                }
                kernel[size_t(j)*p+i] = sum;
            }
    }
    if (!dz)
    {
        BlasConnector::gemm('N','N',q,m,p,unit_scale,kernel,p,z,m,add_to_tile,potential,m);
        return;
    }
    BlasConnector::gemm('T','N',p,m,q,both_ends,kernel,p,potential,m,add_to_tile,dz,m);
    BlasConnector::gemm('N','T',q,p,m,unit_scale,potential,m,z,m,overwrite,kernel,p);
    for (const Separation& h : shifts)
    {
        const double delta[] = {h.x,h.y,h.z};
        double force[3] = {};
        for (int j = 0; j < q; ++j)
            for (int i = 0; i < p; ++i)
            {
                const PairField f = screened_field<true>(radial_green,radial,source[i],target[j],h,distant);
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
void ShellGreen<CPU>::interact(const ChargePanel<CPU>& left, int d, bool distant,
                               const std::vector<Separation>& shifts)
{
    const int m = left.count;
    const int n = height;
    const int p = distant ? far.points : fine[left.atom].points;
    const int q = right->points;
    const ShellNode* source = distant ? far.offsets.ptr : fine[left.atom].offsets.ptr;
    const ShellNode* dest = distant ? far.offsets.ptr : fine[d].offsets.ptr;
    const double* z = distant ? left.equivalent.ptr : left.z.ptr;
    double* dz = distant ? left.distant.ptr : left.bar.ptr;
    constexpr int rows_per_task = 16;
    constexpr int max_tile_cols = 256;
    constexpr int one_worker = 1;
    const int row_tasks = p/rows_per_task;
    const int tasks = std::max(one_worker,row_tasks);
    const int nthreads = cpu::threads();
    const int workers = std::min(nthreads,tasks);
    const int tile = std::min(q,max_tile_cols);
    const size_t stride = size_t(m)*tile;
    std::vector<PairDeriv> gradients(workers);
    const size_t kernel_elems = size_t(band)*tile*workers;
    const size_t local_elems = stride*workers;
    kernel.storage.resize(kernel_elems);
    partial.storage.resize(local_elems);
    const int rows_per_thread = (p+workers-1)/workers;
    const int step = std::min(band,rows_per_thread);
    for (int j = 0; j < q; j += tile)
    {
        const int cols_left = q-j;
        const int w = std::min(tile,cols_left);
        double* v = potential.ptr+size_t(j)*n;
        if (reverse)
            for (int col = 0; col < w; ++col)
                for (int i = 0; i < m; ++i)
                    partial.storage[size_t(col)*m+i] = v[size_t(col)*n+left.rows.ptr[i]];
        if (!reverse) std::fill(partial.storage.begin(),partial.storage.end(),0.);
#pragma omp parallel for schedule(static) num_threads(workers) if (workers > 1)
        for (int begin = 0; begin < p; begin += step)
        {
            const int thread = cpu::thread();
            const int rows_left = p-begin;
            const int rows = std::min(step,rows_left);
            const ShellNode* s = source+begin;
            const ShellNode* t = dest+j;
            const double* coefficients = z+size_t(m)*begin;
            double* bar = reverse ? dz+size_t(m)*begin : nullptr;
            double* buffer = partial.storage.data()+(reverse ? 0 : stride*thread);
            double* k = kernel.storage.data()+size_t(band)*tile*thread;
            contract_band(radial_green,radial.ptr,s,t,shifts,distant,m,rows,w,coefficients,buffer,bar,
                          k,gradients[thread],stress);
        }
        if (!reverse)
            for (int worker = 0; worker < workers; ++worker)
                for (int col = 0; col < w; ++col)
                    for (int i = 0; i < m; ++i)
                        v[size_t(col)*n+left.rows.ptr[i]] += partial.storage[stride*worker+size_t(col)*m+i];
    }
    if (reverse)
        for (const PairDeriv& pair_deriv : gradients)
        {
            if (left.atom != d)
                for (int k = 0; k < 3; ++k)
                {
                    forces.ptr[3*d+k] += pair_deriv[k];
                    forces.ptr[3*left.atom+k] -= pair_deriv[k];
                }
            if (stress)
                for (int k = 0; k < 9; ++k) forces.ptr[3*nat+k] += pair_deriv[3+k];
        }
}

template<>
void ShellGreen<CPU>::finish(const std::vector<int>& slots)
{
    if (reverse) return;
    const int t = dimension(slots.size());
    cpu::gemm('N','T',height,t,right->points,unit_scale,potential.ptr,source_z,overwrite,block.ptr);
    for (int j = 0; j < t; ++j)
        if (slots[j] >= 0)
            for (int i = 0; i < height; ++i)
                packed.ptr[size_t(slots[j])*height+i] += block.ptr[size_t(j)*height+i];
}

template<>
RealArray ShellGreen<CPU>::read()
{
    return packed.storage;
}
}
}
