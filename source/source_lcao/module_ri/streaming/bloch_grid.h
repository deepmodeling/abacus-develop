#ifndef ABACUS_RIRS_BLOCH_GRID_H
#define ABACUS_RIRS_BLOCH_GRID_H
#include "fine.h"
#include "bloch.h"

namespace rirs
{
// Sample one primitive cell. Only images in the same BvK class *and*
// carrying the same twist can share a real orbital column in fine_batch.
struct ImageGrid
{
    Geometry orbitals;
    std::vector<CellIndex> shifts;
    Matrix twist;
    std::vector<Row> points;
    Samples samples;
    Points centers;
    int components;

    ImageGrid(const Geometry& g,const Mesh& mesh,bool real_density) : orbitals(g)
    {
        components=mesh.components(real_density);
        const int nat=g.type.size();
        points.resize(nat);
        shifts.push_back({0,0,0});
        twist.push_back(1.);
        centers.resize(nat);
        for (size_t j=0; j<g.images.size(); ++j)
            if (g.images[j].second==shifts.front()) centers[g.images[j].first]=g.centers[j];
        orbitals.images.clear();
        orbitals.centers.clear();
        for (size_t j=0; j<g.images.size(); ++j)
        {
            double distance=std::numeric_limits<double>::max();
            for (const Point& center:centers)
            {
                const double d=(center-g.centers[j]).norm();
                distance=std::min(distance,d);
            }
            const CellIndex& t=g.images[j].second;
            const int type=g.type[g.images[j].first];
            const double reach=g.grid_radius+g.aux_radius[type];
            if (distance>=g.partition_radius && distance>=reach) continue;
            const Complex phase=Mesh::phase(mesh.origin,t);
            size_t block=0;
            while (block<shifts.size() && (mesh.index(t)!=mesh.index(shifts[block])
                   || std::abs(phase-twist[block])>1.e-10)) ++block;
            if (block==shifts.size())
            {
                shifts.push_back(t);
                twist.push_back(phase);
                for (int a=0; a<nat; ++a)
                {
                    orbitals.type.push_back(g.type[a]);
                    const int end=dimension(size_t(orbitals.ao.back())+g.width(a));
                    const int aux_end=dimension(size_t(orbitals.aux.back())+g.naux(a));
                    orbitals.ao.push_back(end);
                    orbitals.aux.push_back(aux_end);
                }
            }
            const int atom=dimension(block*nat+g.images[j].first);
            orbitals.images.push_back({atom,t});
            orbitals.centers.push_back(g.centers[j]);
        }
    }

    // The columns of the auxiliary projection carry q, while only the
    // orbital samples carry the origin of a shifted Monkhorst-Pack grid.
    Row translation_table(const Mesh& mesh, int q) const
    {
        Row table;
        for (size_t j=0; j<shifts.size(); ++j)
        {
            const Complex phase=mesh.phases[size_t(q)*mesh.count+mesh.index(shifts[j])];
            table.insert(table.end(),{phase.real(),phase.imag(),twist[j].real(),twist[j].imag()});
            for (const CellIndex& l:mesh.cells)
            {
                const int r=mesh.difference(shifts[j],l);
                table.push_back(r);
            }
        }
        for (int l=0; l<mesh.count; ++l)
        {
            const Complex phase=mesh.phases[size_t(q)*mesh.count+l];
            table.insert(table.end(),{phase.real(),phase.imag()});
        }
        return table;
    }

    static void unpack(const Row& values, Row& out) { out=values; }
    static void unpack(const Row& values, Matrix& out)
    {
        const size_t count=out.size();
        for (size_t i=0; i<count; ++i) out[i]=Complex(values[i],values[i+count]);
    }
    static void pack(const Row& input, Row& values) { values=input; }
    static void pack(const Matrix& input, Row& values)
    {
        const size_t count=input.size();
        for (size_t i=0; i<count; ++i)
        {
            values[i]=input[i].real();
            values[i+count]=input[i].imag();
        }
    }

    template<class Basis>
    void integrate(const Basis& basis,const Basis& aux,const Mesh& mesh,const Geometry& g,
                   std::vector<TransferPanel>& panels,int n,const Buffer& density,Buffer* back,
                   Row* forces,int group,int rank)
    {
        if (!n) return;
        const bool reverse=back!=nullptr;
        const int p=g.aux.back();
        const int m=g.ao.back();
        const int images=dimension(shifts.size());
        const int nat=g.type.size();
        const size_t image_dofs=3*orbitals.type.size();
        const size_t strain=forces ? forces->size()-size_t(3)*nat : 0;
        Row response(image_dofs+strain);
        Row* gradient=forces ? &response : nullptr;
        GridWorkspace& work=samples.workspace;
        work.prepare();
        TransferTile tile(panels);
        tile.integrate=reinterpret_cast<IntegrateTransfers>(dlsym(work.lib.get(),"transfer_batch_v3"));
        if (!tile.integrate) throw std::runtime_error("Bloch exchange requires transfer_batch_v3 in RIRS_LIB");
        double* adjoint=back ? back->data : nullptr;
        std::vector<Buffer> phases(panels.size());
        std::vector<Buffer> projection(panels.size());
        for (size_t k=0;k<panels.size();++k)
        {
            TransferPanel& panel=panels[k];
            const Row table=translation_table(mesh,panel.q);
            phases[k].load(table);
            if (!reverse) panel.integral.resize(size_t(n)*p*panel.parts);
            projection[k].load(panel.integral);
            const double factor=reverse && !forces ? 2.*panel.weight : panel.weight;
            tile.transfers.push_back({mesh.count,images,m,p,components,panel.parts,factor,phases[k].data,
                                      density.data,projection[k].data,adjoint,nullptr});
        }
        const TransferPanel& first=panels.front();
        const GridPass pass={samples,tile.transfers.front(),tile,g,mesh.transfers[first.q]};
        Row unused;
        fine_rhs<true>(basis,aux,orbitals,unused,n,0,1,unused,&points,reverse,gradient,&pass,first.field);
        for (size_t k=0;!reverse && k<panels.size();++k)
        {
            Row& values=panels[k].integral;
            const size_t bytes=sizeof(double)*values.size();
            if (cudaMemcpy(values.data(),projection[k].data,bytes,cudaMemcpyDeviceToHost)!=cudaSuccess)
                throw std::runtime_error("Bloch transfer download failed");
        }
        if (forces) fold_image_response(response,image_dofs,nat,*forces);
        if (!rank)
        {
            const TransferProfile& t=tile.counters;
            const size_t shared=t.blocks*(panels.size()-1);
            std::printf("RIRS_BATCH,group=%d,q=%d,nq=%zu,reverse=%d,ionic=%d,blocks=%zu,cached=%zu,"
                        "shared=%zu,profile=%d,becke=%.9g,phi=%.9g,psi_sr=%.9g,fourier=%.9g,"
                        "ao_gemm=%.9g,projection=%.9g,ionic_sample=%.9g\n",
                        group,first.q,panels.size(),int(reverse),int(forces!=nullptr),t.blocks,t.cached,
                        shared,int(tile.profile!=nullptr),t.becke,t.phi,t.psi,t.fourier,t.contraction,
                        t.projection,t.derivative);
        }
        release_workspace();
    }
    void release_workspace()
    {
        GridWorkspace& work=samples.workspace;
        work.phi.clear();
        work.psi.clear();
        work.o.clear();
        work.packed.clear();
        work.dt.clear();
        work.map.clear();
        work.di.clear();
        work.dq.clear();
        work.dr.clear();
    }
};
}
#endif
