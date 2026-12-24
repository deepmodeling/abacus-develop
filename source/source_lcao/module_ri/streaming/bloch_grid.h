#ifndef ABACUS_RIRS_BLOCH_GRID_H
#define ABACUS_RIRS_BLOCH_GRID_H
#include "fine.h"
#include "bloch.h"

namespace rirs
{
// In the real periodic gauge the shift is a permutation. Upload each
// input once and accumulate translated results before downloading them.
struct RealTranslations
{
    Buffer source;
    Buffer adjoint;
    Buffer accumulated;
    size_t bytes=0;

    static void upload(const Matrix& data,Buffer& buffer)
    {
        Row values(data.size());
        for (size_t i=0; i<data.size(); ++i) values[i]=data[i].real();
        buffer.load(values);
    }

    void prepare(const Matrix& xd,const Matrix* bar,size_t output)
    {
        const size_t inputs=xd.size()+(bar?bar->size():0);
        const size_t need=checked_product(inputs+output,sizeof(double));
        size_t available=0;
        size_t total=0;
        if (cudaMemGetInfo(&available,&total)!=cudaSuccess) throw std::runtime_error("Bloch memory query failed");
        if (need>available/4) return;
        upload(xd,source);
        if (bar) upload(*bar,adjoint);
        if (output)
        {
            accumulated.reserve(output);
            if (cudaMemset(accumulated.data,0,output*sizeof(double))!=cudaSuccess)
                throw std::runtime_error("Bloch accumulator initialization failed");
        }
        bytes=need;
    }

    void gather(double* x,size_t ao,size_t aux,size_t count,size_t j,size_t r) const
    {
        if (cudaMemcpyAsync(x+ao*j,source.data+ao*r,ao*sizeof(double),cudaMemcpyDeviceToDevice)!=cudaSuccess)
            throw std::runtime_error("Bloch orbital gather failed");
        if (adjoint.data && cudaMemcpyAsync(x+ao*count+aux*j,adjoint.data+aux*r,aux*sizeof(double),
                                            cudaMemcpyDeviceToDevice)!=cudaSuccess)
            throw std::runtime_error("Bloch auxiliary gather failed");
    }

    void scatter(GridWorkspace& work,size_t width,size_t j,size_t r)
    {
        const double one=1;
        matrix_chunks(width,1,[&](size_t start,int count) {
            const double* from=work.dr.data+width*j+start;
            double* to=accumulated.data+width*r+start;
            if (cublasDaxpy(work.handle,count,&one,from,1,to,1)!=CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("Bloch grid scatter failed");
        });
    }

    void download(Matrix& out) const
    {
        Row values(out.size());
        if (cudaMemcpy(values.data(),accumulated.data,values.size()*sizeof(double),cudaMemcpyDeviceToHost)!=cudaSuccess)
            throw std::runtime_error("Bloch grid download failed");
        std::copy(values.begin(),values.end(),out.begin());
    }
};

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
        for (size_t j=0;j<shifts.size()+mesh.cells.size();++j)
        {
            const bool extra=j>=shifts.size();
            const CellIndex& r=extra ? mesh.cells[j-shifts.size()] : shifts[j];
            const int id=mesh.index(r);
            if (extra && seen[id]) continue;
            if (extra)
            {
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
            const Point offset=Point(r[0],r[1],r[2])*g.lattice;
            for (const Point& c:centers) positions.push_back(c+offset);
            seen[id]=true;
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

    // l labels the translated coarse grid. O_l = sum_J (XD)'[J-l]
    // exp(-ik0.J) phi_J, up to a common phase lost in the modulus.
    // The reverse pass scatters with the conjugate of the forward factor.
    template<class Basis,class Aux>
    Matrix integrate(const Basis& basis, const Aux& aux, const Mesh& mesh, const Geometry& g,
                     const Matrix& xd, const Matrix* bar, Row* forces, int rank, int size)
    {
        const int m=g.ao.back();
        const int p=g.aux.back();
        const int n=dimension(xd.size()/(size_t(m)*mesh.count));
        const int nat=g.type.size();
        const int mw=orbitals.ao.back();
        const int pw=orbitals.aux.back();
        const int width=bar?m:p;
        const int cols=bar?mw:pw;
        const GridPlan& plan=grid_plan();
        const double bytes=double(plan.nr)*plan.na*nat*(size_t(mw)+pw)*sizeof(double);
        int groups=std::min(size,mesh.count);
        // Distribute radial shells before duplicating large orbital tables.
        // Account for all grid points, including those dropped by the partition.
        const double per_rank=2.*1024*1024*1024;
        while (groups>1 && (bytes*groups>size*per_rank || size%groups!=0)) --groups;
        const int group=rank%groups;
        const int local_rank=rank/groups;
        const int local_size=1+(size-1-group)/groups;
        const size_t elements=forces?0:checked_product(size_t(n)*width,mesh.count);
        Matrix out(elements);
        const size_t image_dofs=3*orbitals.type.size();
        const size_t strain_dofs=forces?forces->size()-size_t(3)*nat:0;
        const size_t entries=image_dofs+strain_dofs;
        Row response(entries);
        Row* gradient=forces?&response:nullptr;
        const size_t input_width=bar?size_t(mw)+pw:mw;
        RealTranslations device;
        if (components==1 && mesh.count>groups) device.prepare(xd,bar,out.size());
        const GridPass pass={samples,device.bytes};
        const size_t input_size=size_t(n)*input_width;
        if (device.bytes) samples.workspace.dx.reserve(input_size);
        const size_t host_input=device.bytes?0:input_size;
        Row x(host_input);
        const size_t output_size=forces || device.bytes?0:size_t(n)*cols;
        Row rhs(output_size);
        for (size_t l=group; l<mesh.cells.size(); l+=groups)
        {
            for (int part=0; part<components; ++part)
            {
                double magnitude=0;
                for (size_t j=0; j<shifts.size(); ++j)
                {
                    const int r=mesh.difference(shifts[j],mesh.cells[l]);
                    if (device.bytes)
                    {
                        const size_t ao=size_t(n)*m;
                        const size_t aux_count=size_t(n)*p;
                        device.gather(samples.workspace.dx.data,ao,aux_count,shifts.size(),j,r);
                        continue;
                    }
                    const Complex phase=std::conj(twist[j]);
                    for (size_t i=0; i<size_t(n)*m; ++i)
                    {
                        const Complex value=xd[i+size_t(n)*m*r]*phase;
                        const double component=part?value.imag():value.real();
                        x[i+size_t(n)*m*j]=component;
                        const double amplitude=std::abs(component);
                        magnitude=std::max(magnitude,amplitude);
                    }
                    if (bar && !part)
                        for (size_t i=0; i<size_t(n)*p; ++i)
                            x[i+size_t(n)*(mw+p*j)]=(*bar)[i+size_t(n)*p*r].real();
                }
                if (!device.bytes && magnitude==0) continue;
                const bool reverse=bar!=nullptr;
                fine_rhs<true>(basis,aux,orbitals,x,n,local_rank,local_size,rhs,&points,reverse,gradient,&pass,field);
                if (forces) continue;
                for (size_t j=0; j<shifts.size(); ++j)
                {
                    const int r=mesh.difference(shifts[j],mesh.cells[l]);
                    if (device.bytes)
                    {
                        const size_t block_size=size_t(n)*width;
                        device.scatter(samples.workspace,block_size,j,r);
                        continue;
                    }
                    const Complex axis=part?Complex(0,1):Complex(1,0);
                    const Complex factor=bar?twist[j]*axis:Complex(1,0);
                    for (size_t i=0; i<size_t(n)*width; ++i)
                        out[i+size_t(n)*width*r]+=factor*rhs[i+size_t(n)*width*j];
                }
            }
        }
        if (!forces && device.bytes) device.download(out);
        if (forces) fold_image_response(response,image_dofs,nat,*forces);
        return out;
    }
};
}
#endif
