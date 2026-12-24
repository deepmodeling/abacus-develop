#ifndef ABACUS_RIRS_BLOCH_H
#define ABACUS_RIRS_BLOCH_H

#include "matrix_extent.h"
#include "grid.h"
#include "source_lcao/module_ri/ri_util_bvk.h"
#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace rirs
{
using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
using CellIndex = std::array<int,3>;

inline CellIndex explicit_period(const Points& points,int nk,int total)
{
    // Direct/Cartesian lists have no nmp. Accept complete rectangular
    // meshes and validate the coordinates and star weights below.
    CellIndex period={1,1,1};
    if (total==1) return period;
    for (int axis=0; axis<3; ++axis)
    {
        Row fractions;
        for (int i=0; i<nk; ++i)
        {
            const double f=points[i][axis];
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

// Real representation of a complex linear map, sharing the Gamma GPU
// Cholesky, eigensolver and contractions. Each trace counts twice.
inline Row real_map(const Complex* a, int rows, int cols)
{
    Row b(size_t(4)*rows*cols);
    for (int j=0; j<cols; ++j)
        for (int i=0; i<rows; ++i)
        {
            const Complex z=a[i+size_t(rows)*j];
            const size_t k=i+size_t(2)*rows*j;
            const size_t offset=size_t(2)*rows*cols;
            b[k]=z.real();
            b[k+rows]=z.imag();
            b[k+offset]=-z.imag();
            b[k+offset+rows]=z.real();
        }
    return b;
}

inline void complex_map(const Row& a, int rows, int cols, Complex* b)
{
    for (int j=0; j<cols; ++j)
        for (int i=0; i<rows; ++i)
        {
            const size_t k=i+size_t(2)*rows*j;
            const size_t offset=size_t(2)*rows*cols;
            const double re=(a[k]+a[k+rows+offset])*0.5;
            const double im=(a[k+rows]-a[k+offset])*0.5;
            b[i+size_t(rows)*j]=Complex(re,im);
        }
}
}
#endif
