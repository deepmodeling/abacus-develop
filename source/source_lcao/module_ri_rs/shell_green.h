#ifndef ABACUS_RIRS_SHELL_GREEN_H
#define ABACUS_RIRS_SHELL_GREEN_H
#include "radial_green.h"
#include <deque>

namespace rirs
{
namespace sparse
{
/// A shared support, its equivalent charges and their two pullbacks.
template<class Device>
struct ChargeCloud
{
    using Buffer = typename Device::Buffer;
    int rows;
    int points;
    typename Device::template Records<ShellNode> offsets;
    Buffer z;
};

/// Only one right-hand domain needs to be on the device at a time.
template<class Device>
struct DomainCharges
{
    using Buffer = typename Device::Buffer;
    int rows;
    int points;
    typename Device::template Records<ShellNode> offsets;
    const double* z;
    RealArray equivalent;
    struct ChargeSlice
    {
        int first;
        int count;
        RealArray bar;
        RealArray far;
    };
    std::vector<ChargeSlice> slices;
};

/// One sharing centre, with its row injection into the left owner.
template<class Device>
struct ChargePanel
{
    using Buffer = typename Device::Buffer;
    int atom;
    int shift;
    int first;
    int count;
    typename Device::Index rows;
    Buffer z;
    Buffer equivalent;
    Buffer bar;
    Buffer distant;
};

/// A domain's disjoint row ranges go straight into the two column-major pullback matrices.
inline const double* unpack_rows(const double* src, size_t first, size_t count, size_t rows, RealArray& matrix)
{
    for (size_t i = first; i < matrix.size(); i += rows)
    {
        double* column = matrix.data()+i;
        std::copy_n(src,count,column);
        src += count;
    }
    return src;
}

/// Stream screened products, keeping only the two charge representations.
template<class Device>
class ShellGreen : private Device::Blas
{
    using Buffer = typename Device::Buffer;
    Buffer radial;
    RadialGreen radial_green{};
    Buffer images;
    typename Device::Index columns;
    Buffer packed;
    Buffer block;
    Buffer kernel;
    Buffer partial;
    Buffer potential;
    Buffer proj_work;
    Buffer forces;
    int nat;
    bool stress = false;
    bool reverse;
    int width;
    int height;
    ChargeCloud<Device>* right;
    const double* source_z = nullptr;
    std::deque<DomainCharges<Device>> fine;
    ChargeCloud<Device> far;
    ChargeCloud<Device> target;
    int cached = -1;

  public:
    /// Load the radial harmonic coefficients and allocate the species-independent workspaces.
    void prepare(const RadialGreen& parameters, const RealArray& coefficients, int atoms);
    /// Projection of a charge distribution onto a few equivalent Lebedev shells.
    void load(int atom, int n, const double* z, const std::vector<ShellNode>& points,
              const RealArray& transform, const std::vector<ShellNode>& equivalent);
    void reset_proj();
    /// Free the shell panels before the reverse domain solves.
    void release();
    void seed_forces(bool strain);
    size_t bar_columns(int atom) const { return fine[atom].points + size_t(far.points); }
    void pack_bars(int atom, RealArray& packet);
    int local_bars(int atom, RealArray& zbar, RealArray& distant);
    void pullback(int atom, const RealArray& transform, const RealArray& distant, RealArray& zbar);
    void download_forces(RealArray& gradient);
    void begin(int n, int total, const RealArray* seed);
    void stage(ChargePanel<Device>& panel);
    void deposit(const ChargePanel<Device>& panel);
    void begin_pair(int d, bool distant, const std::vector<int>& slots);
    void interact(const ChargePanel<Device>& left, int d, bool distant, const std::vector<Separation>& shifts);
    void finish(const std::vector<int>& slots);
    RealArray read();
};

template<class Device>
void ShellGreen<Device>::pack_bars(int atom, RealArray& packet)
{
    for (const typename DomainCharges<Device>::ChargeSlice& slice : fine[atom].slices)
    {
        for (const RealArray* field : {&slice.bar,&slice.far})
        {
            const RealArray::const_iterator first = field->begin();
            const RealArray::const_iterator last = field->end();
            const RealArray::iterator tail = packet.end();
            packet.insert(tail,first,last);
        }
    }
    fine[atom].slices.clear();
}

template<class Device>
int ShellGreen<Device>::local_bars(int atom, RealArray& zbar, RealArray& distant)
{
    DomainCharges<Device>& domain = fine[atom];
    const size_t rows = domain.rows;
    const size_t near_size = rows*domain.points;
    const size_t far_size = rows*far.points;
    zbar.resize(near_size);
    distant.resize(far_size);
    for (const typename DomainCharges<Device>::ChargeSlice& slice : domain.slices)
    {
        const double* near_bar = slice.bar.data();
        const double* far_bar = slice.far.data();
        unpack_rows(near_bar,slice.first,slice.count,rows,zbar);
        unpack_rows(far_bar,slice.first,slice.count,rows,distant);
    }
    domain.slices.clear();
    return domain.rows;
}

template<class Device>
void ShellGreen<Device>::prepare(const RadialGreen& parameters, const RealArray& coefficients, int atoms)
{
    nat = atoms;
    radial_green = parameters;
    radial.load(coefficients);
    fine.resize(nat);
}

template<class Device>
void ShellGreen<Device>::reset_proj()
{
    cached = -1;
    target.z.clear();
    far.z.clear();
    kernel.clear();
    packed.clear();
    partial.clear();
    proj_work.clear();
    potential.clear();
    block.clear();
}

template<class Device>
void ShellGreen<Device>::release()
{
    reset_proj();
    fine.clear();
    far.offsets.clear();
    radial.clear();
}

template<class Device>
void ShellGreen<Device>::seed_forces(bool strain)
{
    cached = -1;
    stress = strain;
    const size_t nderiv = 3*nat+9;
    forces.zero(nderiv);
    for (DomainCharges<Device>& domain_q : fine) domain_q.slices.clear();
}

template<class Device>
void ShellGreen<Device>::begin(int n, int total, const RealArray* seed)
{
    height = n;
    width = total;
    const size_t tile_elems = size_t(n)*total;
    reverse = seed != nullptr;
    if (reverse)
    {
        if (seed->size() != tile_elems) throw std::invalid_argument("Invalid paired HSE seed");
        packed.load(*seed);
    }
    else packed.zero(tile_elems);
}

template<class Device>
void ShellGreen<Device>::stage(ChargePanel<Device>& panel)
{
    const DomainCharges<Device>& domain_q = fine[panel.atom];
    const int m = panel.count;
    for (bool distant : {false,true})
    {
        const int count = distant ? far.points : domain_q.points;
        const double* charge_cols = distant ? domain_q.equivalent.data() : domain_q.z;
        Buffer& coefficients = distant ? panel.equivalent : panel.z;
        RealArray z(size_t(m)*count);
        for (int i = 0; i < count; ++i)
        {
            const double* col_begin = charge_cols+panel.first+size_t(domain_q.rows)*i;
            double* charge_col = z.data()+size_t(m)*i;
            std::copy_n(col_begin,m,charge_col);
        }
        coefficients.load(z);
    }
    if (reverse)
    {
        const size_t fine_elems = size_t(m)*domain_q.points;
        const size_t far_elems = size_t(m)*far.points;
        panel.bar.zero(fine_elems);
        panel.distant.zero(far_elems);
    }
}

}
}
#endif
