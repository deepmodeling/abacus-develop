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
    PotentialData field;
    int components;

    ImageGrid(const Geometry& g,const Mesh& mesh,bool real_density) : orbitals(g)
    {
        components=mesh.components(real_density);
        const int nat=g.type.size();
        points.resize(nat);
        shifts.push_back({0,0,0});
        twist.push_back(1.);
        Points centers(nat);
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

    template<class Basis>
    void prepare_potential(const Mesh& mesh,const Geometry& g,const Basis& bare,
                           const ModuleBase::Matrix3& reference,GammaRadials& radial,
                           const RangeSplit& split,bool strain)
    {
        if (!split.gamma) return;
        const size_t nat=g.type.size();
        Points centers(nat);
        for (size_t i=0;i<g.images.size();++i)
            if (g.images[i].second==shifts.front()) centers[g.images[i].first]=g.centers[i];
        std::vector<bool> seen(mesh.count);
        Points positions;
        // The twist belongs to the AO only. For the potential, copies at
        // the same BvK translation with different twists share one column.
        for (const CellIndex& r : shifts) seen[mesh.index(r)]=true;
        for (const CellIndex& r : mesh.cells)
        {
            const int id=mesh.index(r);
            if (seen[id]) continue;
            seen[id]=true;
            shifts.push_back(r);
            twist.push_back(Mesh::phase(mesh.origin,r));
            for (size_t a=0;a<nat;++a)
            {
                orbitals.type.push_back(g.type[a]);
                const int ao=dimension(size_t(orbitals.ao.back())+g.width(a));
                const int aux=dimension(size_t(orbitals.aux.back())+g.naux(a));
                orbitals.ao.push_back(ao);
                orbitals.aux.push_back(aux);
            }
        }
        for (const CellIndex& r : shifts)
        {
            const Point offset=Point(r[0],r[1],r[2])*g.lattice;
            for (const Point& c:centers) positions.push_back(c+offset);
        }
        const CellIndex& dims=mesh.period;
        const ModuleBase::Matrix3 repeat(dims[0],0,0,0,dims[1],0,0,0,dims[2]);
        build_potential(field,split,orbitals,repeat,reference,positions,bare,radial,strain);
        std::fill(seen.begin(),seen.end(),false);
        for (size_t j=0;j<shifts.size();++j)
        {
            const int id=mesh.index(shifts[j]);
            if (seen[id])
                for (int col=orbitals.aux[j*nat];col<orbitals.aux[(j+1)*nat];++col)
                    field.columns[size_t(6)*col+4]=-1;
            seen[id]=true;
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

    template<class Basis,class T>
    void integrate(const Basis& basis,const Basis& aux,const Mesh& mesh,const Geometry& g,
                   int q,int n,double weight,const Buffer& density,Buffer* back,
                   std::vector<T>& integral,Row* forces)
    {
        if (!n) return;
        const bool reverse=back || forces;
        const int p=g.aux.back();
        const int m=g.ao.back();
        const int parts=sizeof(T)/sizeof(double);
        const int images=dimension(shifts.size());
        const int nat=g.type.size();
        const Row table=translation_table(mesh,q);
        Buffer phases;
        phases.load(table);
        Buffer projection;
        Row values(size_t(n)*p*parts);
        if (reverse) pack(integral,values);
        projection.load(values);
        Row().swap(values);
        const size_t image_dofs=3*orbitals.type.size();
        const size_t strain=forces ? forces->size()-size_t(3)*nat : 0;
        Row response(image_dofs+strain);
        Row* gradient=forces ? &response : nullptr;
        GridWorkspace& work=samples.workspace;
        work.prepare();
        IntegrateTransfer run=reinterpret_cast<IntegrateTransfer>(dlsym(work.lib.get(),"transfer_batch"));
        if (!run) throw std::runtime_error("Bloch exchange requires a matching RI-RS quadrature library");
        double* adjoint=back ? back->data : nullptr;
        TransferBatch transfer={mesh.count,images,m,p,components,parts,weight,
                                phases.data,density.data,projection.data,adjoint,nullptr};
        const GridPass pass={samples,transfer,run,g,mesh.transfers[q]};
        Row unused;
        // Each owner integrates the full primitive cell for its disjoint
        // sample rows. Only the final force needs a reduction across owners.
        fine_rhs<true>(basis,aux,orbitals,unused,n,0,1,unused,&points,reverse,gradient,&pass,field);
        if (!reverse)
        {
            values.resize(size_t(n)*p*parts);
            const size_t bytes=sizeof(double)*values.size();
            if (cudaMemcpy(values.data(),projection.data,bytes,cudaMemcpyDeviceToHost)!=cudaSuccess)
                throw std::runtime_error("Bloch transfer download failed");
            integral.resize(size_t(n)*p);
            unpack(values,integral);
        }
        if (forces) fold_image_response(response,image_dofs,nat,*forces);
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
