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

// View of one angular column in the thread's projection workspace.
template<bool deriv>
struct AngularField
{
    static constexpr int width = deriv ? 4*band : band;
    double* value;
    double* dx() const { return value+band; }
    double* dy() const { return value+2*band; }
    double* dz() const { return value+3*band; }
    AngularField column(int j) const { return {value+j*width}; }
};

// All directions of a shell share one Hermite spline. Differentiate the
// Legendre recurrence in the same order as the scalar radial field.
template<bool deriv>
void project_shell(const RadialGreen& green, const double* radial, const ShellNode* s, int count,
                   double x, double y, double z, AngularField<deriv> field)
{
    const RadialSpline spline = radial_spline(green,radial,*s,x,y,z);
    double mu[band];
    double prev[band];
    double p[band];
    double dprev[band];
    double dp[band];
    double dr[band];
    double angle[band];
#pragma omp simd
    for (int i = 0; i < count; ++i)
    {
        mu[i] = (x*s[i].x+y*s[i].y+z*s[i].z)*spline.inv/spline.rho;
        prev[i] = 0.;
        p[i] = 1.;
        field.value[i] = 0.;
        if (deriv)
        {
            dprev[i] = 0.;
            dp[i] = 0.;
            dr[i] = 0.;
            angle[i] = 0.;
        }
    }
    for (int l = 0; l <= s->order; ++l)
    {
        const double coefficient = spline.value(l);
        const double slope = deriv ? spline.slope(l) : 0.;
        const double reciprocal = 1./(l+1.);
#pragma omp simd
        for (int i = 0; i < count; ++i)
        {
            field.value[i] += p[i]*coefficient;
            if (deriv)
            {
                dr[i] += p[i]*slope;
                angle[i] += dp[i]*coefficient;
                const double dnext = ((2*l+1)*(p[i]+mu[i]*dp[i])-l*dprev[i])*reciprocal;
                dprev[i] = dp[i];
                dp[i] = dnext;
            }
            const double next = ((2*l+1)*mu[i]*p[i]-l*prev[i])*reciprocal;
            prev[i] = p[i];
            p[i] = next;
        }
    }
    if (!deriv) return;
    const double inv = spline.inv;
    const double rho = spline.rho;
#pragma omp simd
    for (int i = 0; i < count; ++i)
    {
        const double along = (dr[i]/green.spacing-angle[i]*mu[i]*inv)*inv;
        const double angular = spline.r > 0. ? angle[i]*inv/rho : spline.dipole_slope()/(rho*green.spacing);
        field.dx()[i] = along*x+angular*s[i].x;
        field.dy()[i] = along*y+angular*s[i].y;
        field.dz()[i] = along*z+angular*s[i].z;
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

struct ShellTiles
{
    int groups;
    int step;
    int chunk;
    int rows;
    bool reverse;

    // Reverse workers own disjoint rows. Forward sums must retain the
    // original order of whole bands, including the shorter last band.
    int boundary(int group) const
    {
        if (group == groups) return rows;
        if (reverse) return size_t(rows)*group/groups;
        const int bands = 1+(rows-1)/step;
        const int extra = bands%groups;
        const int first = group*(bands/groups)+std::min(group,extra);
        return first*step;
    }
};

ShellTiles shell_tiles(int rows, int tile, int threads, bool distant, bool reverse)
{
    if (reverse)
    {
        const int groups = std::min(threads,rows);
        const int rows_per_group = 1+(rows-1)/groups;
        const int step = std::min(band,rows_per_group);
        return {groups,step,tile,rows,reverse};
    }
    constexpr int min_rows = 16;
    constexpr int min_groups = 1;
    constexpr int near_cols = 64;
    constexpr int far_cols = 8;
    const int row_groups = rows/min_rows;
    const int sums = std::max(min_groups,row_groups);
    const int partitions = std::min(threads,sums);
    const int rows_per_group = 1+(rows-1)/partitions;
    const int step = std::min(band,rows_per_group);
    const int bands = 1+(rows-1)/step;
    const int groups = std::min(partitions,bands);
    const int width = distant ? far_cols : near_cols;
    const int chunk = std::min(width,tile);
    return {groups,step,chunk,rows,reverse};
}

struct ShellPair
{
    const RadialGreen& green;
    const double* radial;
    const std::vector<Separation>& shifts;
    bool distant;
    bool stress;
    double* angles;

    // The potential and its rigid-translation derivative use the same
    // screened field. Evaluate both before advancing to the next image.
    template<bool deriv>
    void evaluate(const ShellNode* source, const ShellNode* target, int p, int q,
                  double* kernel, const double* seed, PairDeriv& gradient) const
    {
        const AngularField<deriv> fields{angles};
        const AngularField<deriv> backward = distant ? fields : fields.column(band);
        for (const Separation& h : shifts)
        {
            const double delta[] = {h.x,h.y,h.z};
            double force[3] = {};
            for (int j = 0; j < q;)
            {
                const ShellNode* t = target+j;
                const int rest = q-j;
                const int cols = distant ? rest : shell_span(t,rest);
                for (int i = 0; i < p;)
                {
                    const ShellNode* s = source+i;
                    const int left = p-i;
                    const int rows = distant ? left : shell_span(s,left);
                    if (!distant)
                        for (int b = 0; b < cols; ++b)
                        {
                            const double x = h.x+t[b].x;
                            const double y = h.y+t[b].y;
                            const double z = h.z+t[b].z;
                            const AngularField<deriv> forward = fields.column(b);
                            project_shell(green,radial,s,rows,x,y,z,forward);
                        }
                    for (int a = 0; a < rows; ++a)
                    {
                        if (!distant)
                        {
                            const double x = s[a].x-h.x;
                            const double y = s[a].y-h.y;
                            const double z = s[a].z-h.z;
                            project_shell(green,radial,t,cols,x,y,z,backward);
                        }
                        for (int b = 0; b < cols; ++b)
                        {
                            PairField f = smooth_field<deriv>(green,s[a],t[b],h,distant);
                            if (!distant)
                            {
                                const AngularField<deriv> forward = fields.column(b);
                                f.value += .5*(forward.value[a]+backward.value[b]);
                                if (deriv)
                                {
                                    f.x += .5*(forward.dx()[a]-backward.dx()[b]);
                                    f.y += .5*(forward.dy()[a]-backward.dy()[b]);
                                    f.z += .5*(forward.dz()[a]-backward.dz()[b]);
                                }
                            }
                            const int pos = (j+b)*p+i+a;
                            const double term = h.scale*f.value;
                            if (&h == &shifts.front()) kernel[pos] = term;
                            else kernel[pos] += term;
                            if (!deriv) continue;
                            const double field[] = {f.x,f.y,f.z};
                            for (int k = 0; k < 3; ++k)
                                force[k] -= seed[pos]*(h.scale*field[k]+f.value*h.slope*delta[k]);
                        }
                    }
                    i += rows;
                }
                j += cols;
            }
            if (!deriv) continue;
            for (int k = 0; k < 3; ++k)
            {
                gradient[k] += force[k];
                if (stress)
                    for (int l = 0; l < 3; ++l) gradient[3+3*k+l] += force[k]*delta[l];
            }
        }
    }

    void contract_band(const ShellNode* source, const ShellNode* target, int m, int p, int q,
                       const double* z, double* potential, double* dz, double* kernel,
                       PairDeriv& gradient, double beta) const
    {
        constexpr bool values = false;
        constexpr bool deriv = true;
        if (!dz)
        {
            evaluate<values>(source,target,p,q,kernel,nullptr,gradient);
            BlasConnector::gemm('N','N',q,m,p,unit_scale,kernel,p,z,m,beta,potential,m);
            return;
        }
        double* seed = kernel+p*q;
        BlasConnector::gemm('N','T',q,p,m,unit_scale,potential,m,z,m,overwrite,seed,p);
        evaluate<deriv>(source,target,p,q,kernel,seed,gradient);
        BlasConnector::gemm('T','N',p,m,q,both_ends,kernel,p,potential,m,add_to_tile,dz,m);
    }
};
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
    if (shifts.empty()) return;
    constexpr int tile_cols = 256;
    const int nthreads = cpu::threads();
    const int tile = std::min(q,tile_cols);
    const ShellTiles plan = shell_tiles(p,tile,nthreads,distant,reverse);
    const int col_blocks = 1+(tile-1)/plan.chunk;
    const int tasks = plan.groups*col_blocks;
    const int workers = std::min(nthreads,tasks);
    const size_t stride = size_t(m)*tile;
    const size_t fields = reverse ? 2 : 1;
    const size_t scratch = size_t(plan.step)*plan.chunk*fields;
    const size_t kernel_elems = scratch*workers;
    const size_t local_elems = reverse ? stride : stride*plan.groups;
    const size_t field_width = reverse ? AngularField<true>::width : AngularField<false>::width;
    const size_t angle_stride = distant ? 0 : (band+1)*field_width;
    const size_t angle_elems = workers*angle_stride;
    if (kernel.storage.size() < kernel_elems) kernel.storage.resize(kernel_elems);
    if (partial.storage.size() < local_elems) partial.storage.resize(local_elems);
    if (proj_work.storage.size() < angle_elems) proj_work.storage.resize(angle_elems);
    std::vector<PairDeriv> gradients;
    if (reverse) gradients.resize(workers);
#pragma omp parallel num_threads(workers) if (workers > 1)
    {
        const int thread = cpu::thread();
        PairDeriv gradient{};
        double* kern_buf = kernel.storage.data()+scratch*thread;
        double* angles = distant ? nullptr : proj_work.storage.data()+angle_stride*thread;
        const ShellPair pair{radial_green,radial.ptr,shifts,distant,stress,angles};
        for (int j = 0; j < q; j += tile)
        {
            const int cols_left = q-j;
            const int w = std::min(tile,cols_left);
            double* pot_col = potential.ptr+size_t(j)*n;
            if (reverse)
            {
#pragma omp for schedule(static)
                for (int col = 0; col < w; ++col)
                    for (int i = 0; i < m; ++i)
                        partial.storage[size_t(col)*m+i] = pot_col[size_t(col)*n+left.rows.ptr[i]];
            }
#pragma omp for collapse(2) schedule(dynamic)
            for (int group = 0; group < plan.groups; ++group)
                for (int col = 0; col < w; col += plan.chunk)
                {
                    const int rest = w-col;
                    const int cols = std::min(plan.chunk,rest);
                    const ShellNode* t = dest+j+col;
                    const int next = group+1;
                    const int start = plan.boundary(group);
                    const int end = plan.boundary(next);
                    const size_t offset = reverse ? 0 : stride*group+size_t(col)*m;
                    double* buffer = partial.storage.data()+offset;
                    for (int begin = start; begin < end; begin += plan.step)
                    {
                        const int rows_left = end-begin;
                        const int rows = std::min(plan.step,rows_left);
                        const ShellNode* s = source+begin;
                        const double* coefficients = z+size_t(m)*begin;
                        double* bar = reverse ? dz+size_t(m)*begin : nullptr;
                        const double beta = begin == start ? overwrite : add_to_tile;
                        pair.contract_band(s,t,m,rows,cols,coefficients,buffer,bar,kern_buf,gradient,beta);
                    }
                }
            if (!reverse)
            {
#pragma omp for schedule(static)
                for (int col = 0; col < w; ++col)
                    for (int group = 0; group < plan.groups; ++group)
                    {
                        const double* sum = partial.storage.data()+stride*group+size_t(col)*m;
                        for (int i = 0; i < m; ++i) pot_col[size_t(col)*n+left.rows.ptr[i]] += sum[i];
                    }
            }
        }
        if (reverse) gradients[thread] = gradient;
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
