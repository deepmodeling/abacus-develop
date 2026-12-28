#ifndef ABACUS_RIRS_BLOCH_H
#define ABACUS_RIRS_BLOCH_H

#include "distribution.h"
#include "sampling_points.h"
#include "source_lcao/module_ri/ri_util_bvk.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <cstddef>
#include <cstdlib>
#include <string>
#include <vector>

namespace rirs
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
using CellIndex = std::array<int,3>;

inline CellIndex explicit_period(const Points& points,int nk,int total)
{
    // Direct/Cartesian lists have no nmp. Accept complete rectangular
    // meshes and validate the coordinates and star weights below.
    if (nk <= 0 || total <= 0 || size_t(nk) > points.size())
        throw std::invalid_argument("RI-RS requires a nonempty explicit k list");
    CellIndex period={1,1,1};
    for (int axis=0; axis<3; ++axis)
    {
        Row fractions;
        for (int i=0; i<nk; ++i)
        {
            const double f=points[i][axis];
            if (!std::isfinite(f)) throw std::invalid_argument("nonfinite RI-RS k coordinate");
            const double frac=f-std::floor(f+1.e-10);
            fractions.push_back(frac);
        }
        std::sort(fractions.begin(),fractions.end());
        for (size_t i=1; i<fractions.size(); ++i)
            if (fractions[i]-fractions[i-1]>1.e-9) ++period[axis];
    }
    const size_t count=checked_product(size_t(period[0])*period[1],period[2]);
    if (count!=total) throw std::invalid_argument("RI-RS requires a complete rectangular k mesh");
    return period;
}

inline CellIndex exchange_period(const K_Vectors& kv)
{
    if (kv.get_is_mp()) return RI_Util::get_Born_vonKarmen_period(kv);
    const int nk=kv.get_nks();
    const int total=kv.get_nkstot_nospin();
    return explicit_period(kv.kvec_d,nk,total);
}

inline bool gamma_real(const CellIndex& period,const Point& first,bool real)
{
    const CellIndex one={1,1,1};
    return real && period==one && first.norm2()==0.;
}

inline bool direct_exchange(const CellIndex& dims,const Point& first,bool real)
{
    if (!real) return true;
    for (int i=0; i<3; ++i)
    {
        const int period=dims[i];
        const double turns=period*first[i];
        if (std::abs(turns-std::round(turns))>1.e-10) return true;
    }
    return false;
}

inline bool direct_exchange(const K_Vectors& kv,bool real)
{
    const CellIndex dims=exchange_period(kv);
    const Point& first=kv.kvec_d.front();
    return direct_exchange(dims,first,real);
}

// A block indexed by R has its row in cell 0 and its column in cell R.
// Multiplication is ordinary cyclic convolution after the gauge change
// M'(R) = exp(+i k0.R) M(R), including for a shifted Monkhorst-Pack mesh.
struct Mesh
{
    CellIndex period;
    std::vector<CellIndex> cells;
    Points transfers;
    Point origin;
    int count;
    Matrix phases;

    Mesh(const CellIndex& dimensions, const Point& first) : period(dimensions), origin(first)
    {
        for (int j=0; j<3; ++j)
        {
            if (period[j]<1) throw std::invalid_argument("RI-RS needs a positive mesh period");
            origin[j]=std::remainder(first[j]*period[j],1.)/period[j];
            if (std::abs(origin[j])<1.e-12) origin[j]=0;
        }
        const size_t plane=size_t(period[0])*period[1];
        const size_t total=checked_product(plane,period[2]);
        count=dimension(total);
        cells=RI_Util::get_Born_von_Karmen_cells(period);
        for (const CellIndex& c:cells)
        {
            Point q;
            for (int j=0; j<3; ++j) q[j]=double(c[j])/period[j];
            transfers.push_back(q);
            for (const CellIndex& r:cells) phases.push_back(phase(q,r));
        }
    }

    static Complex phase(const Point& k, const CellIndex& r)
    {
        const double turns=k.x*r[0]+k.y*r[1]+k.z*r[2];
        const double quadrants=4*turns;
        if (quadrants==std::round(quadrants))
        {
            const Complex roots[]={{1,0},{0,1},{-1,0},{0,-1}};
            return roots[(int(quadrants)%4+4)%4];
        }
        const double angle=2*M_PI*turns;
        return std::polar(1.,angle);
    }

    int index(CellIndex r) const
    {
        int i=0;
        // RI_Util appends the last coordinate in the innermost loop.
        for (int j=0; j<3; ++j)
        {
            const int v=(r[j]%period[j]+period[j])%period[j];
            i=i*period[j]+v;
        }
        return i;
    }

    int difference(const CellIndex& a, const CellIndex& b) const
    {
        CellIndex r;
        for (int i=0; i<3; ++i) r[i]=a[i]-b[i];
        return index(r);
    }

    int opposite(int r) const { return difference(cells[0],cells[r]); }

    int momentum(const Point& k) const
    {
        CellIndex id;
        for (int j=0; j<3; ++j)
        {
            const double v=(k[j]-origin[j])*period[j];
            id[j]=std::lround(v);
            if (std::abs(v-id[j])>1.e-8) throw std::invalid_argument("k point outside the RI-RS mesh");
        }
        return index(id);
    }

    // A pair contributes Re(exp(-i q.R) F_q) twice. A self-inverse
    // transfer contributes once, including Nyquist planes and corners.
    int multiplicity(int q, bool paired) const
    {
        const int partner = opposite(q);
        if (!paired || q == partner) return 1;
        return q < partner ? 2 : 0;
    }

    Complex inverse_weight(int q, int r, bool paired) const
    {
        const double weight = double(multiplicity(q, paired)) / count;
        return weight * std::conj(phases[size_t(q) * count + r]);
    }

    // Native split_m2D_ktoR expands a double-weight star as (P + P*)/2.
    // Verify coverage separately for every spin before any conversion to real.
    void check_stars(const Points& k,const Row& weights,const std::vector<int>& spins,int nk,int nspin) const
    {
        std::vector<int> seen(size_t(nspin)*count);
        const double factor=nspin==1?0.5:1.;
        for (int i=0; i<nk; ++i)
        {
            const int s=nspin==1?0:spins.at(i);
            const double multiplicity=weights.at(i)*factor*count;
            const int star=std::lround(multiplicity);
            if (s<0 || s>=nspin || star<1 || star>2 || std::abs(multiplicity-star)>1.e-7)
                throw std::invalid_argument("RI-RS requires uniform mesh weights or time-reversal pairs");
            const int q=momentum(k.at(i));
            ++seen[size_t(s)*count+q];
            if (star==2)
            {
                const Point minus=-1.*k[i];
                const int neg=momentum(minus);
                ++seen[size_t(s)*count+neg];
            }
        }
        for (int entries:seen)
            if (entries!=1) throw std::invalid_argument("incomplete or repeated RI-RS spin mesh");
    }

    // A cyclic convolution of real input blocks is real in the untwisted
    // gauge. Shifted meshes retain both components even for a real density.
    int components(bool real_density) const
    {
        return real_density && origin.norm2()==0. ? 1 : 2;
    }

    bool real_boundary() const
    {
        for (int j=0; j<3; ++j)
        {
            const double shift=2.*period[j]*origin[j];
            if (std::abs(shift-std::round(shift))>1.e-10) return false;
        }
        return true;
    }
};

// Only atomic forces are periodic. The grid has already contracted the
// nine cell derivatives with individual image separations before folding.
inline void fold_image_response(const Row& response,size_t image_dofs,int nat,Row& forces)
{
    const size_t nf=size_t(3)*nat;
    for (size_t i=0; i<image_dofs; ++i) forces[i%nf]+=response[i];
    for (size_t j=nf; j<forces.size(); ++j) forces[j]+=response[image_dofs+j-nf];
}


// Per-pass sample storage is capped at 512 MiB of doubles. Keep at
// least one point so the allocator can diagnose an oversized single row.
inline int transfer_points(size_t columns)
{
    constexpr size_t words = (size_t(512) << 20) / sizeof(double);
    constexpr size_t max_points = 16384;
    if (!columns) throw std::invalid_argument("RI-RS empty orbital and auxiliary basis");
    const size_t count = words / columns;
    const size_t bounded = std::min(max_points, count);
    return std::max<size_t>(1, bounded);
}

/// Keep l if any active AO image J can sample a nonzero XD(J-l).
inline std::vector<int> supported_shifts(const Mesh& mesh, const std::vector<CellIndex>& images,
                                         const std::vector<int>& occupied)
{
    std::vector<int> order;
    for (int l = 0; l < mesh.count; ++l)
    {
        for (const CellIndex& image : images)
        {
            const int index = mesh.difference(image, mesh.cells[l]);
            if (!occupied[index]) continue;
            order.push_back(l);
            break;
        }
    }
    return order;
}

/// Bound the size of the simultaneous real-density phase transforms.
inline bool compact_transfers(int rows, int aux, int cells, int components)
{
    constexpr int max_cells = 64;
    constexpr int max_dimension = 1024;
    return components == 1 && cells <= max_cells && rows <= max_dimension && aux <= max_dimension;
}

/// Budget the q panels after XD, its adjoint and optional Gram slabs are resident.
inline int transfer_batch_size(int rows, int ao, int aux, size_t images, bool ionic, size_t free_bytes,
                               int tasks, int cells, int components)
{
    constexpr int wave_components = 2 * 1024; // Real and imaginary parts of one potential tile.
    constexpr int streamed_limit = 4;
    constexpr size_t streamed_margin = size_t(2) << 30;
    constexpr size_t compact_margin = size_t(4) << 30;
    constexpr size_t streamed_per_q = size_t(256) << 20;
    constexpr size_t compact_per_q = size_t(128) << 20;
    const bool compact = compact_transfers(rows, aux, cells, components);
    const size_t columns = (size_t(ao) + aux) * images;
    const double points = transfer_points(columns);
    const double p = aux;
    const double n = rows;
    const double common = (points * columns + n * ao * images) * sizeof(double);
    const double complex_columns = 2 * p;
    const double rhs = n * complex_columns;
    constexpr int sample_buffers = 2;
    constexpr int complex_pair_buffers = 2;
    const double scratch = points * ((sample_buffers + 2 * complex_pair_buffers) * n + complex_columns);
    const double potential = wave_components * (points + complex_columns + ionic * std::max(points, complex_columns));
    const double extra = (rhs + scratch + potential) * sizeof(double)
                         + (compact ? compact_per_q : streamed_per_q);
    // The compact margin covers shared sampling. Both transform buffers
    // have at most one column per BvK cell on a real mesh.
    const double transforms = sizeof(double) * points * n * 2 * cells;
    const double reserve = compact ? compact_margin + transforms : streamed_margin + common;
    const double available = free_bytes - reserve;
    const int limit = compact ? tasks : std::min(streamed_limit, tasks);
    int count = 1;
    while (count < limit && (count + 1) * extra < available) ++count;
    return count;
}

// All q use the same sample slab. Size it for the largest scalar type
// actually present, including shifted meshes with complex XD but real q.
struct TransferMemory
{
    int samples;
    int ao;
    int aux;
    int cells;
    int images;
    int components;
    int parts;
    bool ionic;
    bool mp;
    size_t cache;

    double bytes(int ranks) const
    {
        const distributed::ProcessGrid shape(0, ranks, samples, aux);
        const int block = shape.block;
        const int nr = mp ? shape.nr : 1;
        const int nc = mp ? shape.nc : 1;
        const double rows = shape.prefix(samples, shape.sample_block, 0, ranks);
        const double n = shape.prefix(samples, block, 0, nr);
        const double p = shape.prefix(aux, block, 0, nr);
        const double cols = shape.prefix(samples, block, 0, nc);
        const double right = shape.prefix(aux, block, 0, nc);
        const double gram = n * cols;
        const double projection = n * right;
        const double metric = p * right;
        // G, A, Z, L during forward projection. The response keeps dV
        // alongside A, Z and L and later holds three auxiliary squares.
        const double forward = 2 * gram + 2 * projection;
        const double whiten = 2 * projection + metric;
        const double reverse = gram + 2 * projection + ionic * metric;
        const double response = (ionic ? 3 : 2) * metric;
        const double fit = std::max({forward, whiten, reverse, response}) * parts;
        const double overlap = rows * samples * (components + parts);
        const size_t columns = size_t(images) * (size_t(ao) + aux);
        const double batch = transfer_points(columns);
        const double rhs = double(aux) * parts;
        const double scratch = rows * (2 + 2 * parts) + rhs + double(ionic) * ao * images;
        const double grid = batch * (columns + scratch) + rows * (rhs + double(ao) * images);
        const double density = 2 * rows * ao * cells * components;
        const double peak = density + std::max({fit, overlap, grid});
        // cuSOLVER panels, sparse orbitals, projection workspaces and handles.
        const size_t reserve = size_t(ranks > 1 && mp ? 2048 : 1280) << 20;
        return peak * sizeof(double) + reserve + cache;
    }

    int width(int ranks, double available, const std::string& request) const
    {
        if (ranks < 1) throw std::invalid_argument("RI-RS requires a nonempty transfer communicator");
        if (request == "all") return ranks;
        if (request != "auto")
        {
            const bool digits = request.find_first_not_of("0123456789") == std::string::npos;
            const long value = digits ? std::strtol(request.c_str(), nullptr, 10) : 0;
            if (value < 1 || value > ranks || ranks % value)
            {
                throw std::invalid_argument("RI-RS q group size must be auto, all or a positive divisor of ranks");
            }
            return static_cast<int>(value);
        }
        for (int size = 1; size < ranks; ++size)
            if (ranks % size == 0 && bytes(size) <= available) return size;
        // The estimate includes a reserve. Let the existing full-grid
        // workspace queries make the final decision for marginal cases.
        return ranks;
    }
};

template<class Mesh>
std::vector<int> group_transfers(const Mesh& mesh, int group, int groups)
{
    if (group < 0 || group >= groups) throw std::invalid_argument("RI-RS invalid transfer group");
    const bool paired = mesh.real_boundary();
    std::vector<int> transfers;
    int index = 0;
    for (int q = 0; q < mesh.count; ++q)
    {
        if (!mesh.multiplicity(q, paired)) continue;
        if (index % groups == group) transfers.push_back(q);
        ++index;
    }
    return transfers;
}
} // namespace rirs
#endif
