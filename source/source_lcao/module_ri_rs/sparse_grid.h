#ifndef ABACUS_RIRS_SPARSE_GRID_H
#define ABACUS_RIRS_SPARSE_GRID_H

#include "gpu.h"
#include "sparse_ao.h"
#include <deque>
#include <map>
#include <memory>

namespace rirs
{
namespace sparse
{
/// Column labels are orbital + orbitals_per_cell * cyclic_cell.
struct Samples
{
    int rows = 0;
    std::vector<int> columns;
    Row phi;
};

/// Unique neighbour and its shortest periodic distance.
struct Pair
{
    int atom;
    int cell;
    double distance;
};

/// A batch of contractions sharing matrix dimensions.
struct Strip
{
    int n;
    int k;
    int count;
    int tile;
    size_t first;
    std::vector<size_t> order;
    DeviceBuffer<int> slots;
    DeviceBuffer<int> atoms;
};

/// An owned atomic centre and all its directed interaction blocks.
struct Star
{
    int atom;
    int leading;
    DeviceBuffer<int> left;
    DeviceBuffer<int> right;
    DeviceBuffer<int> blocks;
    std::deque<Strip> strips;
    Buffer interaction;
    Row host_interaction;
    int width;
};

/// GPU workspace for exchange and the reverse sweep at the last density.
class SparseGrid : private BlasHandle
{
    std::vector<Samples> samples;
    std::deque<Star> stars;
    Buffer orbitals;
    std::vector<int> first;
    DeviceBuffer<int> offsets;
    Buffer ao[2];
    Buffer h;
    Buffer scratch;
    Buffer partial;
    Buffer adjoint;
    Buffer panel;
    Buffer pairs;
    Buffer neighbor;
    Buffer interaction_tile;
    size_t resident_words;
    size_t cached_words = 0;

  public:
    Graph graph;
    SparseGrid(const Shells& shells, std::vector<Samples>& basis, size_t cache_mb);
    /// Number of interaction bytes retained across SCF iterations.
    size_t cache_bytes() const { return cached_words * sizeof(double); }
    const Samples& site(int a) const { return samples.at(a); }
    /// Pack the interactions in the same order as the neighbour list.
    void store(int a, const std::vector<Pair>& neighbors, const Row& v);
    /// Replace symbolic graph indices with exchanged buffer offsets.
    void bind(const std::vector<int>& positions);
    /// Contract packed density blocks into the corresponding exchange slots.
    void exchange(const double* density, double* projected, size_t count, int spin);
    void exchange_star(const Star& star, double* density, Row* xbar, std::vector<Row>* vbar, Row* dot);
    /// Recompute one star and return sample, kernel and window derivatives.
    void reverse_star(int a, Row& xbar, std::vector<Row>& vbar, Row& dot);
};

/// Solve the regularized normal equations of one point domain, in place on the GPU.
Row solve_cached(Row kernel, Row moment, const Row& scale, int p, double ridge, Row& factor);
/// Reuse the cached factor for the transposed domain solve.
Row solve_reverse(const Row& factor, Row zbar, const Row& scale, int p);

// On each surviving row, (G + lambda D_s^-2) Z = Y. Differentiating
// only the diagonal avoids cancellation between the two Gram terms.
inline double scale_adjoint(const Row& z, const Row& dy, int i, int n, double s, double ridge)
{
    double product = 0.;
    for (size_t j = i; j < dy.size(); j += n) product += dy[j]*z[j];
    return 2.*ridge*product/(s*s*s);
}
}
}
#endif
