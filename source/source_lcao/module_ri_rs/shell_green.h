#ifndef ABACUS_RIRS_SHELL_GREEN_H
#define ABACUS_RIRS_SHELL_GREEN_H
#include "gpu.h"
#include "radial_green.h"
#include <deque>

namespace rirs
{
namespace sparse
{
/// A shared support, its equivalent charges and their two pullbacks.
struct ChargeCloud
{
    int rows;
    int points;
    Buffer offsets;
    Buffer z;
};

/// Only one right-hand domain needs to be on the device at a time.
struct DomainCharges
{
    int rows;
    int points;
    Buffer offsets;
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
struct Panel
{
    int atom;
    int shift;
    int first;
    int count;
    DeviceBuffer<int> rows;
    Buffer z;
    Buffer equivalent;
    Buffer bar;
    Buffer distant;
};

/// Stream screened products, keeping only the two charge representations.
class ShellGreen : private BlasHandle
{
    Buffer radial;
    RadialGreen grid{};
    Buffer images;
    DeviceBuffer<int> columns;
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
    ChargeCloud* right;
    std::deque<DomainCharges> fine;
    ChargeCloud far;
    ChargeCloud target;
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
    void stage(Panel& panel);
    void deposit(const Panel& panel);
    void start(int d, bool distant, const std::vector<int>& slots);
    void interact(const Panel& left, int d, bool distant, const std::vector<Separation>& shifts);
    void finish(const std::vector<int>& slots);
    Row read();
};
}
}
#endif
