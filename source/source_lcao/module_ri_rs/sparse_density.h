#ifndef ABACUS_RIRS_SPARSE_DENSITY_H
#define ABACUS_RIRS_SPARSE_DENSITY_H

#include "static_domain.h"
#include "sparse_route.h"
#include "source_base/parallel_blkcyc.h"
#include "source_cell/unitcell.h"
#include "source_cell/klist.h"
#include "source_base/constants.h"
#include "source_base/tool_quit.h"
#include <functional>
#include <utility>

namespace rirs
{
namespace sparse
{
using DmReader = std::function<void(const std::vector<AOPair>&, const std::vector<int>&, RealArray&)>;

// A single channel averages all spin populations for the static density metric.
// With two channels, exchange includes only the matching k points.
struct SpinChannel
{
    std::vector<int> kpoints;
    double weight;

    SpinChannel(const std::vector<int>& isk, int nk, int channels, int spin)
    {
        weight = .5*channels;
        for (int ik = 0; ik < nk; ++ik)
            if (channels == 1 || isk[ik] == spin) kpoints.push_back(ik);
    }
};

inline double exchange_scale(double fraction, int nspin)
{
    constexpr double ry_per_ha = 2.;
    return -ry_per_ha*fraction/nspin;
}

/// Use the same cartesian phase and spin factor as split_m2D_ktoR_k.
/// A time-reversal pair has Re[(P + conj(P))/2] = Re(P).
template<class T>
struct KToRealDM
{
    const AoTiling& shells;
    const BvkMesh& mesh;
    const UnitCell& cell;
    const K_Vectors& kv;
    const Parallel_Blkcyclic& pv;
    const std::vector<std::vector<T>>& dmk;
    const SpinChannel& channel;

    void operator()(const std::vector<AOPair>& pairs, const std::vector<int>& dm_offsets, RealArray& density) const
    {
        // Retain one phase row per thread. No k-by-R phase table.
        int bad_owner = 0;
#pragma omp parallel reduction(|:bad_owner)
        {
            const int nk = kv.get_nks();
            std::vector<Complex> phases(nk);
            int previous = -1;
#pragma omp for schedule(static)
            for (size_t n = 0; n < pairs.size(); ++n)
            {
                const AOPair& ao_pair = pairs[n];
                const AoTile& bra_tile = shells.ao_tiles[ao_pair.i];
                const AoTile& ket_tile = shells.ao_tiles[ao_pair.j];
                const int row = pv.irloc(bra_tile.begin);
                const int col = pv.icloc(ket_tile.begin);
                if (row < 0 || col < 0)
                {
                    bad_owner = 1;
                    continue;
                }
                const int ld = pv.nrloc();
                double* dm_r = density.data()+dm_offsets[n];
                if (previous != ao_pair.cell)
                {
                    previous = ao_pair.cell;
                    const CellIndex& shift = mesh.cells[ao_pair.cell];
                    const Vec3d image(shift[0],shift[1],shift[2]);
                    const Vec3d t = image * cell.latvec;
                    for (int ik : channel.kpoints)
                    {
                        const Complex phase = -ModuleBase::TWO_PI * ModuleBase::IMAG_UNIT * (kv.kvec_c[ik]*t);
                        phases[ik] = channel.weight*std::exp(phase);
                    }
                }
                const int tile_elems = bra_tile.width*ket_tile.width;
                std::fill_n(dm_r,tile_elems,0.);
                for (int ik : channel.kpoints)
                {
                    const T* dm_k = dmk[ik].data()+row+size_t(ld)*col;
                    const Complex phase_k = phases[ik];
                    for (int j = 0; j < ket_tile.width; ++j)
                        for (int i = 0; i < bra_tile.width; ++i)
                        {
                            const Complex dm_phase = dm_k[i+ld*j]*phase_k;
                            dm_r[i+bra_tile.width*j] += std::real(dm_phase);
                        }
                }
            }
        }
        // All ranks must finish the read before the following density exchange.
        double failures = bad_owner;
        constexpr int one_flag = 1;
        const MPI_Comm comm = pv.comm();
        sum_matrix(&failures, one_flag, comm);
        if (failures)
        {
            ModuleBase::WARNING_QUIT("RI-RS", "AO owner does not match KS distribution.");
        }
    }
};

/// Capture each requested block once at its KS owner, independent of fit order.
class FrozenDM
{
    AoGraph ao_graph;
    std::vector<size_t> offsets;
    RealArray coefficients;

  public:
    explicit FrozenDM(const AoTiling& shells) : ao_graph(shells) {}

    void freeze_dm(const std::vector<AOPair>& pairs, const std::vector<int>& dm_offsets, const RealArray& density)
    {
        for (size_t j = 0; j < pairs.size(); ++j)
        {
            const AOPair& ao_pair = pairs[j];
            const int id = ao_graph.insert(ao_pair);
            if (id < int(offsets.size())) continue;
            offsets.push_back(coefficients.size());
            const double* dm_src = density.data()+dm_offsets[j];
            const double* dm_end = dm_src+ao_graph.shells.tile_elems(ao_pair);
            coefficients.insert(coefficients.end(),dm_src,dm_end);
        }
    }

    void operator()(const std::vector<AOPair>& pairs, const std::vector<int>& dm_offsets, RealArray& density) const
    {
        for (size_t j = 0; j < pairs.size(); ++j)
        {
            const AOPair& ao_pair = pairs[j];
            const size_t key = ao_pair.j + ao_graph.shells.ao_tiles.size()*ao_pair.cell;
            const int id = ao_graph.neighbors.at(ao_pair.i).at(key);
            const int n = ao_graph.shells.tile_elems(ao_pair);
            const double* dm_src = coefficients.data()+offsets[id];
            double* dm_dst = density.data()+dm_offsets[j];
            std::copy_n(dm_src,n,dm_dst);
        }
    }
};

/// A rectangular density metric between interpolation and quadrature supports.
/// Only the forward orientation is available on the frozen KS owners.
struct FitMetric
{
    int rows;
    int cols;
    RealArray coefficients;

    template<class Matrices>
    RealArray project(const AoSamples& s, Matrices& matrices) const
    {
        return matrices.multiply(s.rows,cols,rows,s.phi,coefficients);
    }

    template<class Matrices>
    RealArray adjoint(int n, const RealArray& bar, Matrices& matrices) const
    {
        constexpr bool trans_right = true;
        return matrices.multiply(n,rows,cols,bar,coefficients,trans_right);
    }
};

/// At setup each rank requests only its current Gram and right-hand-side
/// supports. Idle ranks still participate in the final, partial batch.
struct DmWeights
{
    const AoTiling& shells;
    const DmReader& read_dm;
    MPI_Comm comm;
    double dm_shift;
    size_t peak = 0;

    DmWeights(const AoTiling& s, const DmReader& dm_src, MPI_Comm world, double eta)
        : shells(s), read_dm(dm_src), comm(world), dm_shift(eta) {}

    FitMetric dm_metric(const AoSamples& s, const std::vector<int>& columns)
    {
        AoGraph ao_graph(shells);
        const AoSupport left(shells,s.columns);
        const AoSupport right(shells,columns);
        const std::vector<int> ids = ao_graph.connect(left,right);
        DmRequests weights(ao_graph,comm);
        weights.gather(read_dm);
        const size_t dm_elems = 2*weights.packed.size();
        peak = std::max(peak,dm_elems);
        const double* dm_values = values(weights.packed);
        const int k = dimension(s.columns.size());
        const int width = dimension(columns.size());
        RealArray w(size_t(k)*width);
#pragma omp parallel for schedule(static)
        for (int j = 0; j < width; ++j)
        {
            const int col = right.orbitals[3*j];
            const int v = right.orbitals[3*j+1];
            for (int i = 0; i < k; ++i)
            {
                const int row = left.orbitals[3*i];
                const int id = ids[row+left.ids.size()*col];
                const int pos = weights.route.position[id]+left.orbitals[3*i+1]+v*left.orbitals[3*i+2];
                const double diagonal = s.columns[i] == columns[j] ? dm_shift : 0.;
                w[size_t(j)*k+i] = dm_values[pos]+diagonal;
            }
        }
        return {k,width,std::move(w)};
    }

    template<class Matrices>
    RealArray weighted(const AoSamples& s, const std::vector<int>& columns, Matrices& matrices)
    {
        const FitMetric weights = dm_metric(s,columns);
        return weights.project(s,matrices);
    }

    /// Participate in both collectives when this rank has no local domain.
    void idle()
    {
        const AoSamples empty;
        dm_metric(empty,empty.columns);
        dm_metric(empty,empty.columns);
    }
};
}
}
#endif
