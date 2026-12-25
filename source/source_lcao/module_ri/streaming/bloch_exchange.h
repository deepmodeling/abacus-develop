#ifndef ABACUS_RIRS_BLOCH_EXCHANGE_H
#define ABACUS_RIRS_BLOCH_EXCHANGE_H
#include "matrix_collective.h"
#include "transfer_fit.h"
#include "gamma_kernel.h"
#include "source_lcao/module_ri/ri_2d_comm.h"
#include <RI/global/Tensor.h>

namespace rirs
{
template<class Input>
bool enabled(const Input& input,size_t kernels)
{
    const char* mode=std::getenv("ABACUS_POLARON");
    if (!mode) return false;
    const char* raw=std::getenv("RIRS_RAW");
    if (std::string(mode)!="bilateral" || !raw || std::string(raw)!="II" || !std::getenv("RIRS_ADAPT"))
        throw std::invalid_argument("RI-RS requires ABACUS_POLARON=bilateral, RIRS_RAW=II and RIRS_ADAPT");
    if (input.nspin>2 || input.symmetry=="1" || kernels!=1)
        throw std::invalid_argument("RI-RS requires collinear EXX without space-group reduction");
    // Repeated input terms may have coalesced in the EXX settings map.
    if (input.exx_fock_alpha.size()==1 && input.exx_erfc_alpha.empty() && std::getenv("RIRS_GAMMA"))
    {
        if (input.exx_singularity_correction!="massidda")
            throw std::invalid_argument("RI-RS Fock requires exx_singularity_correction massidda");
        return true;
    }
    if (!input.exx_fock_alpha.empty() || input.exx_erfc_alpha.size()!=1 || input.exx_erfc_omega.size()!=1)
        throw std::invalid_argument("RI-RS requires exactly one Erfc input term");
    return true;
}

inline bool use_gamma(const K_Vectors& kv,bool real)
{
    const CellIndex period=exchange_period(kv);
    const Point& first=kv.kvec_d.front();
    const bool gamma=gamma_real(period,first,real);
    if (!gamma && std::getenv("RIRS_MIX_OPERATOR"))
        throw std::invalid_argument("operator mixing requires real Gamma RI-RS");
    return gamma;
}

template<class Input>
Mesh exchange_mesh(const K_Vectors& kv,const Input& input,bool real)
{
    const CellIndex period=exchange_period(kv);
    const Point& first=kv.kvec_d.front();
    const Mesh mesh(period,first);
    const int nk=kv.get_nks();
    mesh.check_stars(kv.kvec_d,kv.wk,kv.isk,nk,input.nspin);
    if (real && !mesh.real_boundary())
        throw std::invalid_argument("unpaired Bloch RI-RS mesh requires exx_real_number 0");
    return mesh;
}

template<class Settings>
double screening(const Settings& settings)
{
    if (settings.size()!=1)
        throw std::invalid_argument("RI-RS needs one screened Coulomb kernel");
    return gamma_omega(settings.begin()->second.second);
}

struct BlochExchange
{
    const Kernel::Basis& screened;
    Mesh mesh;
    Geometry g;
    ImageGrid fine;
    TransferFit fit;
    Points points;
    BlochSamples samples;
    std::vector<SpinDensity> states;
    bool keep_integrals;
    int alpha;
    double cutoff;
    const UnitCell* cell;
    bool differentiated=false;

    template<class CV,class Basis,class Input>
    BlochExchange(CV& cv,const UnitCell& lattice,const Basis& basis,int lp,double radius,
                  MPI_Comm comm,const Mesh& mesh_in,const RangeSplit& split,bool real_density,const Input& input,
                  ReferenceGrid& reference,const Basis& auxiliary,double tail_width)
        : screened(auxiliary), mesh(mesh_in), g(lattice,cv,basis,auxiliary,tail_width), fine(g,mesh,real_density), fit(comm),
          samples(mesh,g,fine.components), cutoff(radius), cell(&lattice)
    {
        keep_integrals=input.cal_force || input.cal_stress;
        const long long before=writes();
        const double tic=barrier(comm);
        fit.radial.split=split;
        const double omega=split.omega;
        const char* density=std::getenv("RIRS_ALPHA");
        if (!density || std::stoi(density)<1) throw std::invalid_argument("set a positive RIRS_ALPHA");
        alpha=std::stoi(density);
        const int m=g.ao.back();
        const int n=dimension(size_t(m)*alpha);
        const int p=g.aux.back();
        points=reference.sample(g,basis,alpha,lp,cutoff,fit.rank,fit.size,comm);
        fit.radial.sphere.reference=reference.lattice;
        const typename std::decay<decltype(cv.raw_basis(false))>::type& aux=cv.raw_basis(false);
        fit.radial.sphere.radius=reciprocal_cutoff(aux,omega);
        if (!fit.rank) std::printf("RIRS_BLOCH,omega=%.12g,Gmax=%.12g\n",omega,fit.radial.sphere.radius);
        fit.divide(mesh,g,fine,n,keep_integrals);
        const distributed::ProcessGrid shape=fit.layout(n,p);
        if (!fit.transfers.empty()) samples.sample(shape,points,basis,cutoff);
        const double elapsed=barrier(comm)-tic;
        if (!fit.rank)
            std::printf("RIRS_BLOCH,N=%d,k0=%.12g %.12g %.12g,m=%d,n=%d,p=%d,images=%zu,components=%d\n",
                        mesh.count,mesh.origin.x,mesh.origin.y,mesh.origin.z,m,n,p,fine.shifts.size(),fine.components);
        report("prepare",elapsed,before);
    }

    void report(const char* name,double elapsed,long long before) const
    {
        const long long bytes=writes()-before;
        std::printf("RIRS_IO,%s,%d,%.9g,%lld\n",name,fit.rank,elapsed,bytes);
    }

    template<class T,class Basis>
    void sample_derivative(const Basis& basis,Row& forces) const
    {
        if (!samples.rows) return;
        const int nat=g.type.size();
        const size_t elements=size_t(samples.rows)*samples.m;
        std::vector<T> dx(elements);
        for (int r=0; r<mesh.count; ++r)
        {
            const double* first=samples.density.data+samples.stride*r;
            const T* source=reinterpret_cast<const T*>(first);
            distributed::download(dx.data(),source,elements);
            for (size_t j=0; j<g.images.size(); ++j)
            {
                const int b=g.images[j].first;
                const CellIndex& t=g.images[j].second;
                if (mesh.index(t)!=r) continue;
                const Complex phase=std::conj(Mesh::phase(mesh.origin,t));
                const int width=g.width(b);
                Row values(width);
                for (int a=0; a<nat; ++a)
                {
                    Point grad;
                    for (int i=alpha*g.ao[a]; i<alpha*g.ao[a+1]; ++i)
                    {
                        const int row=samples.local[i];
                        if (row<0) continue;
                        const Point delta=points[i]-g.centers[j];
                        if (delta.norm()>=cutoff) continue;
                        for (int l=0; l<width; ++l)
                        {
                            const size_t pos=row+size_t(samples.rows)*(g.ao[b]+l);
                            values[l]=std::real(dx[pos]*phase);
                        }
                        evaluate(basis[g.type[b]],delta,values.data(),1,&grad);
                    }
                    const Point center=cell->lat0*cell->atoms[g.type[a]].tau[cell->iat2ia[a]];
                    const Point separation=g.centers[j]-center;
                    add_image_force(forces,nat,a,b,separation,grad);
                }
            }
        }
    }

    template<class D>
    void collect_density(const D& ds,SpinDensity& state) const
    {
        const int m=g.ao.back();
        const size_t count=size_t(m)*m;
        state.blocks.resize(mesh.count);
        state.words=count*fine.components;
        for (int r=0; r<mesh.count; ++r)
        {
            Row block(state.words);
            for (const typename D::value_type& left:ds)
                for (const typename D::mapped_type::value_type& right:left.second)
                {
                    const CellIndex& t=right.first.second;
                    if (mesh.index(t)!=r) continue;
                    const int a=left.first;
                    const int b=right.first.first;
                    const Complex phase=Mesh::phase(mesh.origin,t);
                    for (int i=0; i<g.width(a); ++i)
                        for (int j=0; j<g.width(b); ++j)
                        {
                            const size_t pos=g.ao[a]+i+size_t(m)*(g.ao[b]+j);
                            const Complex entry=phase*right.second(i,j);
                            block[pos*fine.components]+=entry.real();
                            if (fine.components==2) block[2*pos+1]+=entry.imag();
                        }
                }
            sum_matrix(block.data(),block.size(),fit.comm);
            if (!fit.transfers.empty() && r%fit.group.nprocs_in_group==fit.group.rank_in_group)
                state.blocks[r].swap(block);
        }
    }

    static void assign(Complex& target,const Complex& value) { target=value; }
    static void assign(double& target,const Complex& value)
    {
        if (std::abs(value.imag())>1.e-8) throw std::runtime_error("complex Hexx requires exx_real_number 0");
        target=value.real();
    }

    template<class T,class D>
    void assemble(const D& ds,D& hex)
    {
        const int m=g.ao.back();
        const std::function<void(int,std::vector<T>&)> collect=[&](int r,std::vector<T>& h) {
            if (fit.transfers.empty()) h.resize(size_t(m)*m);
            else samples.hamiltonian(r,h);
            sum_matrix(h.data(),h.size(),fit.comm);
        };
        for (int r=0; r<mesh.count; ++r)
        {
            const int neg=mesh.opposite(r);
            if (neg<r) continue;
            std::vector<T> positive;
            std::vector<T> negative;
            collect(r,positive);
            if (r!=neg) collect(neg,negative);
            // split_m2D_ktoR supplies all locally owned atom pairs, including
            // zeros. Keep just these blocks for add_Hexx and add_HexxR.
            for (const typename D::value_type& left:ds)
                for (const typename D::mapped_type::value_type& right:left.second)
                {
                    const int k=mesh.index(right.first.second);
                    if (k!=r && k!=neg) continue;
                    const int a=left.first;
                    const int b=right.first.first;
                    const size_t na=g.width(a);
                    const size_t nb=g.width(b);
                    const Complex phase=std::conj(Mesh::phase(mesh.origin,mesh.cells[k]));
                    const std::vector<T>& h=k==r ? positive : negative;
                    const std::vector<T>& opposite=k==neg ? positive : negative;
                    using Tensor=typename D::mapped_type::mapped_type;
                    Tensor block({na,nb});
                    for (size_t i=0; i<na; ++i)
                        for (size_t j=0; j<nb; ++j)
                        {
                            const size_t u=g.ao[a]+i;
                            const size_t v=g.ao[b]+j;
                            const Complex element=-phase*(h[u+m*v]+std::conj(opposite[v+m*u]));
                            if (!std::isfinite(std::abs(element))) throw std::runtime_error("nonfinite Bloch Hexx");
                            assign(block(i,j),element);
                        }
                    hex[a][{b,mesh.cells[k]}]=std::move(block);
                }
        }
    }

    template<class CV,class Basis,class D,class Ex>
    void update(CV& cv,const Basis& basis,const D& ds,Ex& ex)
    {
        const double tic=barrier(fit.comm);
        const long long before=writes();
        const double spin=ds.size()==1?2.:1.;
        states.clear();
        states.resize(ds.size());
        differentiated=false;
        ex.Hexxs.clear();
        ex.Hexxs.resize(ds.size());
        ex.Eexx=0;
        for (size_t s=0; s<ds.size(); ++s)
        {
            collect_density(ds[s],states[s]);
            const double value=fit.solve(cv,*cell,basis,screened,samples,fine,states[s],nullptr);
            ex.Eexx-=spin*value;
            if (!keep_integrals) states[s].blocks.clear();
            samples.density.clear();
            if (fine.components==1) assemble<double>(ds[s],ex.Hexxs[s]);
            else assemble<Complex>(ds[s],ex.Hexxs[s]);
            samples.adjoint.clear();
        }
        sum_matrix(&ex.Eexx,1,fit.comm);
        const double elapsed=barrier(fit.comm)-tic;
        report("exchange",elapsed,before);
    }

    template<class CV,class Basis,class Ex>
    void differentiate(CV& cv,const Basis& basis,bool strain,Ex& ex)
    {
        if (differentiated) return;
        const double tic=barrier(fit.comm);
        const long long before=writes();
        const int nat=g.type.size();
        const size_t nf=size_t(3)*nat;
        const size_t entries=nf+(strain?9:0);
        Row forces(entries);
        for (const SpinDensity& state:states)
        {
            fit.solve(cv,*cell,basis,screened,samples,fine,state,&forces);
            if (fit.transfers.empty()) continue;
            const MPICommGroup& group=fit.group;
            if (fine.components==1)
            {
                samples.differentiate<double>(state,group.rank_in_group,group.nprocs_in_group,group.group_comm);
                sample_derivative<double>(basis,forces);
            }
            else
            {
                samples.differentiate<Complex>(state,group.rank_in_group,group.nprocs_in_group,group.group_comm);
                sample_derivative<Complex>(basis,forces);
            }
            samples.density.clear();
            samples.adjoint.clear();
        }
        sum_matrix(forces.data(),forces.size(),fit.comm);
        const double factor=states.size()==1?-2.:-1.;
        ex.force_exx.create(nat,3);
        for (size_t i=0; i<nf; ++i) ex.force_exx.c[i]=factor*forces[i];
        if (strain)
        {
            double* raw=forces.data()+nf;
            const double scale=factor/cell->omega;
            exchange_stress(ex,raw,scale,fit.rank);
        }
        differentiated=true;
        const double elapsed=barrier(fit.comm)-tic;
        report("force",elapsed,before);
    }
};

// Broyden charge extrapolation can have negative occupations and make the
// occupied-product Gram indefinite. Build it from the current SCF orbitals.
template<class Tdata,class T>
std::vector<std::map<int,std::map<Image,RI::Tensor<Tdata>>>>
occupied_density(const BlochExchange& ex,const UnitCell& cell,const K_Vectors& kv,
                 const std::vector<std::vector<T>>& dmk,const Parallel_Orbitals& pv,int nspin)
{
    std::vector<const std::vector<T>*> matrices;
    for (const std::vector<T>& block:dmk) matrices.push_back(&block);
    // Explicit Direct lists do not populate nmp. Only R=0 is needed on
    // a one-cell mesh, where its complex coefficient has no Fourier phase.
    const Parallel_Blkcyclic& distribution=pv.para_2d();
    if (ex.mesh.count==1)
        return RI_2D_Comm::split_m2D_ktoR_gamma<Tdata>(cell,matrices,distribution,nspin);
    if (kv.get_is_mp()) return RI_2D_Comm::split_m2D_ktoR<Tdata>(cell,kv,matrices,distribution,nspin,false);
    K_Vectors full;
    full=kv;
    for (int j=0; j<3; ++j) full.nmp[j]=ex.mesh.period[j];
    return RI_2D_Comm::split_m2D_ktoR<Tdata>(cell,full,matrices,distribution,nspin,false);
}
template<class CV,class Basis,class Input,class Settings>
std::shared_ptr<Kernel> prepare_kernel(CV& cv,const UnitCell& cell,const Basis& basis,int lp,double cutoff,
                                      MPI_Comm comm,const K_Vectors& kv,const Settings& settings,const Input& input,
                                      bool real,std::shared_ptr<Kernel>& previous)
{
    std::shared_ptr<Kernel> kernel=std::make_shared<Kernel>(input.cal_stress,cell);
    kernel->keep_density = input.cal_force || input.cal_stress;
    if (previous && previous->cell==&cell) kernel->reference=std::move(previous->reference);
    previous.reset();
    RangeSplit& split=kernel->radial.split;
    const CoulombParam& terms=settings.begin()->second.second;
    split.omega=terms.count(Conv_Coulomb_Pot_K::Coulomb_Type::Fock) ? 0. : screening(settings);
    const char* request=std::getenv("RIRS_GAMMA");
    split.gamma=split_parameter(request,split.omega);
    const GridPlan& plan=grid_plan();
    if (split.gamma)
    {
        if (plan.smooth_aux) throw std::invalid_argument("RIRS_GAMMA uses :tail and cannot use :smooth");
        const double lengths=plan.tail ? plan.tail : 4.4;
        const CoulombParam short_terms=short_range_terms(split.gamma);
        const Basis& bare=cv.raw_basis(false);
        kernel->extend(bare,short_terms,split.gamma,lengths);
        if (!split.omega)
        {
            const CellIndex period=exchange_period(kv);
            const ModuleBase::Matrix3 repeat(period[0],0,0,0,period[1],0,0,0,period[2]);
            const ModuleBase::Matrix3 supercell=cell.lat0*repeat*cell.latvec;
            split.zero.evaluate(supercell);
            if (!(split.zero.value>0.))
                throw std::invalid_argument("BvK cell has nonpositive Madelung mode for RI-RS whitening");
        }
    }
    else if (plan.tail>0.)
    {
        const Basis& bare=cv.raw_basis(false);
        kernel->extend(bare,terms,split.omega,plan.tail);
    }
    if (use_gamma(kv,real))
        prepare(cv,cell,basis,lp,cutoff,comm,*kernel);
    else
    {
        const Mesh mesh=exchange_mesh(kv,input,real);
        const Basis& auxiliary=kernel->screened(cv);
        kernel->bloch=std::make_shared<BlochExchange>(cv,cell,basis,lp,cutoff,comm,mesh,split,
                                                       real,input,kernel->reference,auxiliary,kernel->tail_width);
    }
    return kernel;
}
}
#endif
