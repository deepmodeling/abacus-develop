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
    Row equivalent;
    struct Slice
    {
        int first;
        int count;
        Row bar;
        Row far;
    };
    std::vector<Slice> slices;
};

/// One sharing centre, with its row injection into the left owner.
template<class Device>
struct Panel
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

/// Stream screened products, keeping only the two charge representations.
template<class Device>
class ShellGreen : private Device::Blas
{
    using Buffer = typename Device::Buffer;
    Buffer radial;
    RadialGreen grid{};
    Buffer images;
    typename Device::Index columns;
    Buffer packed;
    Buffer block;
    Buffer kernel;
    Buffer partial;
    Buffer potential;
    Buffer workspace;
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
    void prepare(const RadialGreen& parameters, const Row& coefficients, int atoms);
    /// Projection of a charge distribution onto a few equivalent Lebedev shells.
    void load(int atom, int n, const double* z, const std::vector<ShellNode>& points,
              const Row& transform, const std::vector<ShellNode>& equivalent);
    void clear_projection();
    /// Free the shell panels before the reverse domain solves.
    void release();
    void seed_forces(bool strain);
    void pullback(int a, const Row& transform, Row& zbar);
    void download_forces(Row& gradient);
    void begin(int n, int total, const Row* seed);
    void stage(Panel<Device>& panel);
    void deposit(const Panel<Device>& panel);
    void start(int d, bool distant, const std::vector<int>& slots);
    void interact(const Panel<Device>& left, int d, bool distant, const std::vector<Separation>& shifts);
    void finish(const std::vector<int>& slots);
    Row read();
};

template<class Device>
void ShellGreen<Device>::prepare(const RadialGreen& parameters, const Row& coefficients, int atoms)
{
    nat = atoms;
    grid = parameters;
    radial.load(coefficients);
    fine.resize(nat);
}

template<class Device>
void ShellGreen<Device>::clear_projection()
{
    cached = -1;
    target.z.clear();
    far.z.clear();
    kernel.clear();
    packed.clear();
    partial.clear();
    workspace.clear();
    potential.clear();
    block.clear();
}

template<class Device>
void ShellGreen<Device>::release()
{
    clear_projection();
    fine.clear();
    far.offsets.clear();
    radial.clear();
}

template<class Device>
void ShellGreen<Device>::seed_forces(bool strain)
{
    cached = -1;
    stress = strain;
    forces.zero(3*nat+9);
    for (DomainCharges<Device>& a : fine) a.slices.clear();
}

template<class Device>
void ShellGreen<Device>::begin(int n, int total, const Row* seed)
{
    height = n;
    width = total;
    reverse = seed != nullptr;
    if (reverse)
    {
        if (seed->size() != size_t(n)*total) throw std::invalid_argument("Invalid paired HSE seed");
        packed.load(*seed);
    }
    else packed.zero(size_t(n)*total);
}

template<class Device>
void ShellGreen<Device>::stage(Panel<Device>& panel)
{
    const DomainCharges<Device>& a = fine[panel.atom];
    const int m = panel.count;
    for (bool distant : {false,true})
    {
        const int count = distant ? far.points : a.points;
        const double* src = distant ? a.equivalent.data() : a.z;
        Buffer& coefficients = distant ? panel.equivalent : panel.z;
        Row z(size_t(m)*count);
        for (int i = 0; i < count; ++i)
        {
            const double* start = src+panel.first+size_t(a.rows)*i;
            std::copy(start,start+m,z.data()+size_t(m)*i);
        }
        coefficients.load(z);
    }
    if (reverse)
    {
        panel.bar.zero(size_t(m)*a.points);
        panel.distant.zero(size_t(m)*far.points);
    }
}

}
}
#endif
