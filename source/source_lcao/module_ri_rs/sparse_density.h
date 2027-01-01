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
using Source = std::function<void(const std::vector<AOPair>&, const std::vector<int>&, Row&)>;

// A single channel averages all spin populations for the static metric.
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
    return -2.*fraction/nspin;
}

/// Use the same cartesian phase and spin factor as split_m2D_ktoR_k.
/// A time-reversal pair has Re[(P + conj(P))/2] = Re(P).
template<class T>
struct KDensity
{
    const Shells& shells;
    const Mesh& mesh;
    const UnitCell& cell;
    const K_Vectors& kv;
    const Parallel_Blkcyclic& pv;
    const std::vector<std::vector<T>>& dmk;
    const SpinChannel& channel;

    void operator()(const std::vector<AOPair>& pairs, const std::vector<int>& start, Row& density) const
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
                const AOPair& p = pairs[n];
                const Shell& a = shells.pieces[p.i];
                const Shell& b = shells.pieces[p.j];
                const int row = pv.irloc(a.begin);
                const int col = pv.icloc(b.begin);
                if (row < 0 || col < 0)
                {
                    bad_owner = 1;
                    continue;
                }
                const int ld = pv.nrloc();
                double* dst = density.data()+start[n];
                if (previous != p.cell)
                {
                    previous = p.cell;
                    const CellIndex& shift = mesh.cells[p.cell];
                    const Point image(shift[0],shift[1],shift[2]);
                    const Point t = image * cell.latvec;
                    for (int ik : channel.kpoints)
                    {
                        const Complex phase = -ModuleBase::TWO_PI * ModuleBase::IMAG_UNIT * (kv.kvec_c[ik]*t);
                        phases[ik] = channel.weight*std::exp(phase);
                    }
                }
                std::fill_n(dst,a.width*b.width,0.);
                for (int ik : channel.kpoints)
                {
                    const T* src = dmk[ik].data()+row+size_t(ld)*col;
                    const Complex f = phases[ik];
                    for (int j = 0; j < b.width; ++j)
                        for (int i = 0; i < a.width; ++i)
                            dst[i+a.width*j] += std::real(src[i+ld*j]*f);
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
class FrozenBlocks
{
    Graph graph;
    std::vector<size_t> offsets;
    Row coefficients;

  public:
    explicit FrozenBlocks(const Shells& shells) : graph(shells) {}

    void capture(const std::vector<AOPair>& pairs, const std::vector<int>& start, const Row& density)
    {
        for (size_t j = 0; j < pairs.size(); ++j)
        {
            const AOPair& p = pairs[j];
            const int id = graph.insert(p);
            if (id < int(offsets.size())) continue;
            offsets.push_back(coefficients.size());
            const double* src = density.data()+start[j];
            coefficients.insert(coefficients.end(),src,src+graph.shells.words(p));
        }
    }

    void operator()(const std::vector<AOPair>& pairs, const std::vector<int>& start, Row& density) const
    {
        for (size_t j = 0; j < pairs.size(); ++j)
        {
            const AOPair& p = pairs[j];
            const size_t key = p.j + graph.shells.pieces.size()*p.cell;
            const int id = graph.neighbors.at(p.i).at(key);
            const int n = graph.shells.words(p);
            std::copy_n(coefficients.data()+offsets[id],n,density.data()+start[j]);
        }
    }
};

/// A rectangular density metric between interpolation and quadrature supports.
/// Only the forward orientation is available on the frozen KS owners.
struct FitMetric
{
    int rows;
    int cols;
    Row coefficients;

    template<class Matrices>
    Row project(const Samples& s, Matrices& matrices) const
    {
        return matrices.multiply(s.rows,cols,rows,s.phi,coefficients);
    }

    template<class Matrices>
    Row adjoint(int n, const Row& bar, Matrices& matrices) const
    {
        return matrices.multiply(n,rows,cols,bar,coefficients,true);
    }
};

/// At setup each rank requests only its current Gram and right-hand-side
/// supports. Idle ranks still participate in the final, partial batch.
struct Weights
{
    const Shells& shells;
    const Source& source;
    MPI_Comm comm;
    double floor;
    size_t peak = 0;

    Weights(const Shells& s, const Source& src, MPI_Comm world, double eta)
        : shells(s), source(src), comm(world), floor(eta) {}

    FitMetric metric(const Samples& s, const std::vector<int>& columns)
    {
        Graph graph(shells);
        const Support left(shells,s.columns);
        const Support right(shells,columns);
        const std::vector<int> ids = graph.connect(left,right);
        Requests weights(graph,comm);
        weights.gather(source);
        const size_t words = 2*weights.packed.size();
        peak = std::max(peak,words);
        const double* data = values(weights.packed);
        const int k = dimension(s.columns.size());
        const int width = dimension(columns.size());
        Row w(size_t(k)*width);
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
                const double diagonal = s.columns[i] == columns[j] ? floor : 0.;
                w[size_t(j)*k+i] = data[pos]+diagonal;
            }
        }
        return {k,width,std::move(w)};
    }

    template<class Matrices>
    Row weighted(const Samples& s, const std::vector<int>& columns, Matrices& matrices)
    {
        return metric(s,columns).project(s,matrices);
    }

    /// Participate in both collectives when this rank has no local domain.
    void idle()
    {
        const Samples empty;
        metric(empty,empty.columns);
        metric(empty,empty.columns);
    }
};
}
}
#endif
