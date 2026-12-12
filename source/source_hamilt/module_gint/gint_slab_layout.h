#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_SLAB_LAYOUT_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_SLAB_LAYOUT_H

#include "source_base/module_parallel/para_world.h"
#include "source_base/vector3.h"
#include "source_cell/unitcell.h"
#include <vector>

namespace ModuleGint
{

// The FFT mesh and its c slabs contain whole Gint blocks. startz and numz
// count mesh planes per pool rank and are borrowed only during setup.
struct FFTGridView
{
    ModuleBase::Vector3<int> mesh;
    ModuleBase::Vector3<int> blocks;
    const int *startz;
    const int *numz;
    Parallel::ParaWorld pool;

    int block_width(int d) const { return mesh[d] / blocks[d]; }
    int local_z_blocks() const { return numz[pool.rank()] / block_width(2); }
};

enum class SlabAxis
{
    a,
    b,
    c
};

// Ownership of whole integration blocks and transfers to/from the FFT's c slabs.
class GintSlabLayout
{
  public:
    GintSlabLayout(const FFTGridView &grid, SlabAxis axis);
    // Collective on the grid's pool. Call before constructing a layout for grid integration.
    static SlabAxis select_axis(const FFTGridView &grid, const UnitCell &cell);

    const ModuleBase::Vector3<int> &block_start() const { return block_start_; }
    const ModuleBase::Vector3<int> &block_count() const { return block_count_; }
    bool needs_transfer() const { return !gint_.counts.empty(); }

    // In the FFT layout return the original field, leaving scratch unused.
    const double *from_fft(const double *field, std::vector<double> &scratch) const;
    template <typename T>
    void copy_to_fft(const T *local, T *field) const;
    int fft_size() const { return fft_size_; }
    void add_to_fft(const double *contribution, double *field) const;

  private:
    // A peer owns equally spaced contiguous runs within the local field.
    struct StridedRows
    {
        int first;
        int number;
        int stride;
        int length;
    };
    struct SlabExchangePlan
    {
        void append(StridedRows runs);
        std::vector<StridedRows> rows;
        std::vector<int> counts;
        std::vector<int> offsets;
        int size = 0;
        bool contiguous = true;
    };

    template <typename T>
    void redistribute_field(
        const T *src,
        const SlabExchangePlan &send,
        T *dst,
        const SlabExchangePlan &recv,
        bool add) const;
    Parallel::ParaWorld pool_;
    int fft_size_;
    ModuleBase::Vector3<int> block_start_;
    ModuleBase::Vector3<int> block_count_;
    SlabExchangePlan fft_;
    SlabExchangePlan gint_;
};

} // namespace ModuleGint
#endif
