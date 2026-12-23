#ifndef ABACUS_RIRS_BLOCH_EXCHANGE_H
#define ABACUS_RIRS_BLOCH_EXCHANGE_H
#include "transfer_fit.h"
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
    return true;
}

inline bool use_gamma(const K_Vectors& kv,bool real,int nat)
{
    const CellIndex period=RI_Util::get_Born_vonKarmen_period(kv);
    const CellIndex one={1,1,1};
    const bool distributed=std::getenv("RIRS_DISTRIBUTED");
    const bool gamma=real && period==one && kv.kvec_d.front().norm()<1.e-12;
    if (!gamma && (distributed || std::getenv("RIRS_MIX_OPERATOR")))
        throw std::invalid_argument("distributed fitting and operator mixing require real Gamma RI-RS");
    return gamma && (nat==40 || nat==135 || distributed);
}

template<class Input>
Mesh exchange_mesh(const K_Vectors& kv,const Input& input,bool real)
{
    if (input.cal_stress) throw std::invalid_argument("Bloch RI-RS stress is not supported");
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
    using Type=Conv_Coulomb_Pot_K::Coulomb_Type;
    const typename Settings::mapped_type::second_type& terms=settings.begin()->second.second;
    if (terms.size()!=1 || !terms.count(Type::Erfc) || terms.at(Type::Erfc).size()!=1)
        throw std::invalid_argument("Bloch RI-RS needs one screened Coulomb kernel");
    const std::map<std::string,std::string>& param=terms.at(Type::Erfc).front();
    const std::string& method=param.at("singularity_correction");
    const double omega=std::stod(param.at("omega"));
    if (!(omega>0) || method=="spencer" || method=="revised_spencer")
        throw std::invalid_argument("Bloch RI-RS needs positive omega and an untruncated erfc kernel");
    return omega;
}

struct BlochExchange
{
    Mesh mesh;
    Geometry g;
    ImageGrid fine;
    TransferFit fit;
    Points points;
    Matrix xk;
    struct SpinState
    {
        Matrix density;
        Row forward;
        Matrix back;
    };
    std::vector<SpinState> states;
    bool keep_integrals;
    int alpha;
    double cutoff;
    const UnitCell* cell;
    bool differentiated=false;

    template<class CV,class Basis>
    BlochExchange(CV& cv,const UnitCell& lattice,const Basis& basis,int lp,double radius,
                  MPI_Comm comm,const Mesh& mesh_in,double omega,bool real_density,bool want_force)
        : mesh(mesh_in), g(lattice,cv,60.), fine(g,mesh,cv.raw_basis(true),real_density), fit(comm),
          keep_integrals(want_force), cutoff(radius), cell(&lattice)
    {
        const long long before=writes();
        const double tic=barrier(comm);
        fit.radial.omega=omega;
        const char* density=std::getenv("RIRS_ALPHA");
        if (!density || std::stoi(density)<1) throw std::invalid_argument("set a positive RIRS_ALPHA");
        alpha=std::stoi(density);
        const int m=g.ao.back();
        const int n=m*alpha;
        const int p=g.aux.back();
        int la=0;
        for (const typename Basis::value_type& t:basis)
        {
            const int l=int(t.size())-1;
            la=std::max(la,l);
        }
        Geometry reference=g;
        // Select on ideal fractional sites once per geometry so nearby
        // distortions share offsets and only translate the atomic grids.
        if (std::getenv("RIRS_IDEAL"))
        {
            const decltype(lattice.latvec.Inverse()) inverse=lattice.latvec.Inverse();
            CellIndex sites={4,4,4};
            if (lattice.nat==5 || lattice.nat==40 || lattice.nat==135)
            {
                const Point axes[]={lattice.a1,lattice.a2,lattice.a3};
                for (int j=0; j<3; ++j)
                {
                    const int copies=std::lround(axes[j].norm()*lattice.lat0/7.55);
                    sites[j]=2*std::max(1,copies);
                }
            }
            for (Point& pt:reference.centers)
            {
                Point fractional=(pt/lattice.lat0)*inverse;
                fractional=ideal_site(fractional,sites);
                pt=lattice.lat0*(fractional*lattice.latvec);
            }
        }
        Matrix x(size_t(n)*m*mesh.count);
        points.resize(n);
        for (int a=fit.rank; a<lattice.nat; a+=fit.size)
        {
            const Image origin={a,{0,0,0}};
            const size_t center=std::find(g.images.begin(),g.images.end(),origin)-g.images.begin();
            const Points samples=reference.grid(a,alpha,la,lp,cutoff,basis);
            const int first=alpha*g.ao[a];
            for (size_t i=0; i<samples.size(); ++i)
                points[first+i]=g.centers[center]+(samples[i]-reference.centers[center]);
        }
        const int coordinates=3*n;
        Parallel_Common::reduce_data(reinterpret_cast<double*>(points.data()),coordinates,comm);
        sample(basis,x,nullptr);
        Parallel_Common::reduce_data(x.data(),x.size(),comm);
        GPU gpu;
        xk=gpu.transform(mesh,x,false);
        fit.prepare(cv,lattice,mesh,p);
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

    template<class Basis>
    void sample(const Basis& basis,Matrix& x,Row* forces) const
    {
        const int n=points.size();
        const int m=g.ao.back();
        const int nat=g.type.size();
        for (int a=fit.rank; a<nat; a+=fit.size)
            for (size_t j=0; j<g.images.size(); ++j)
            {
                const int b=g.images[j].first;
                const CellIndex& t=g.images[j].second;
                const int r=mesh.index(t);
                const Complex phase=Mesh::phase(mesh.origin,t);
                const int width=g.width(b);
                Row values(width);
                Point grad;
                for (int i=alpha*g.ao[a]; i<alpha*g.ao[a+1]; ++i)
                {
                    const Point delta=points[i]-g.centers[j];
                    if (delta.norm()>=cutoff) continue;
                    Complex* row=x.data()+i+size_t(n)*(g.ao[b]+m*r);
                    if (forces)
                    {
                        for (int l=0; l<width; ++l) values[l]=(row[l*n]*std::conj(phase)).real();
                        evaluate(basis[g.type[b]],delta,values.data(),1,&grad);
                    }
                    else
                    {
                        std::fill(values.begin(),values.end(),0.);
                        evaluate(basis[g.type[b]],delta,values.data(),1);
                        for (int l=0; l<width; ++l) row[l*n]+=phase*values[l];
                    }
                }
                if (forces) add_image_force(*forces,nat,a,b,g.centers[j],grad);
            }
    }

    template<class CV,class Basis>
    double exchange(GPU& gpu,CV& cv,const Basis& basis,SpinState& state,Matrix& h,Row* forces)
    {
        const Matrix& density=state.density;
        const int n=points.size();
        const int m=g.ao.back();
        const int p=g.aux.back();
        const int count=mesh.count;
        const Basis& aux=cv.raw_basis(true);
        const Matrix yk=gpu.product(n,m,m,count,xk,density,false,false,1.);
        const Matrix ak=gpu.product(n,n,m,count,yk,xk,false,true,1.);
        Matrix a=gpu.transform(mesh,ak,true);
        const Matrix y=gpu.transform(mesh,yk,true);
        // Each spin's last SCF update owns both reduced grid contractions.
        // Forces still need the metric response and the ionic grid adjoint.
        const bool reuse=forces && !state.forward.empty();
        Matrix rhs;
        if (reuse) rhs.assign(state.forward.begin(),state.forward.end());
        else
        {
            rhs=fine.integrate(basis,aux,mesh,g,y,nullptr,nullptr,fit.rank,fit.size);
            Parallel_Common::reduce_data(rhs.data(),rhs.size(),fit.comm);
            if (keep_integrals && !forces)
            {
                // The forward integrand is |O|^2 times real auxiliary samples.
                state.forward.resize(rhs.size());
                for (size_t i=0; i<rhs.size(); ++i) state.forward[i]=rhs[i].real();
            }
        }
        const double value=fit.solve(gpu,mesh,cv,*cell,n,p,a,rhs,forces);
        Matrix temporary;
        Matrix& back=keep_integrals?state.back:temporary;
        if (!reuse)
        {
            back=fine.integrate(basis,aux,mesh,g,y,&rhs,nullptr,fit.rank,fit.size);
            Parallel_Common::reduce_data(back.data(),back.size(),fit.comm);
        }
        const Matrix wk=gpu.transform(mesh,a,false);
        Matrix u=gpu.product(n,m,n,count,wk,xk,false,false,1.);
        const Matrix bk=gpu.transform(mesh,back,false);
        if (forces)
        {
            fine.integrate(basis,aux,mesh,g,y,&rhs,forces,fit.rank,fit.size);
            for (size_t i=0; i<u.size(); ++i) u[i]+=bk[i];
            const Matrix dxk=gpu.product(n,m,m,count,u,density,false,false,4.);
            Matrix dx=gpu.transform(mesh,dxk,true);
            sample(basis,dx,forces);
        }
        else
        {
            for (size_t i=0; i<u.size(); ++i) u[i]+=2.*bk[i];
            const Matrix hk=gpu.product(m,m,n,count,xk,u,true,false,1.);
            h=gpu.transform(mesh,hk,true);
        }
        return value;
    }

    static void assign(Complex& target,const Complex& value) { target=value; }
    static void assign(double& target,const Complex& value)
    {
        if (std::abs(value.imag())>1.e-8) throw std::runtime_error("complex Hexx requires exx_real_number 0");
        target=value.real();
    }

    template<class CV,class Basis,class D,class Ex>
    void update(CV& cv,const Basis& basis,const D& ds,Ex& ex)
    {
        const double tic=barrier(fit.comm);
        const long long before=writes();
        const int m=g.ao.back();
        const int nat=g.type.size();
        const double spin=ds.size()==1?2.:1.;
        GPU gpu;
        states.clear();
        states.resize(ds.size());
        differentiated=false;
        ex.Hexxs.clear();
        ex.Hexxs.resize(ds.size());
        ex.Eexx=0;
        for (size_t s=0; s<ds.size(); ++s)
        {
            Matrix d(size_t(m)*m*mesh.count);
            for (const typename D::value_type::value_type& left:ds[s])
                for (const typename D::value_type::mapped_type::value_type& right:left.second)
                {
                    const int a=left.first;
                    const int b=right.first.first;
                    const CellIndex& t=right.first.second;
                    const int r=mesh.index(t);
                    const Complex phase=Mesh::phase(mesh.origin,t);
                    for (int i=0; i<g.width(a); ++i)
                        for (int j=0; j<g.width(b); ++j)
                            d[g.ao[a]+i+m*(g.ao[b]+j+m*r)]+=phase*right.second(i,j);
                }
            Parallel_Common::reduce_data(d.data(),d.size(),fit.comm);
            states[s].density=gpu.transform(mesh,d,false);
            Matrix h;
            const double value=exchange(gpu,cv,basis,states[s],h,nullptr);
            if (!std::isfinite(value)) throw std::runtime_error("nonfinite Bloch exchange energy");
            ex.Eexx-=spin*value;
            for (int r=0; r<mesh.count; ++r)
            {
                const int neg=mesh.opposite(r);
                const Complex phase=std::conj(Mesh::phase(mesh.origin,mesh.cells[r]));
                for (int a=0; a<nat; ++a)
                    for (int b=0; b<nat; ++b)
                    {
                        const size_t na=g.width(a);
                        const size_t nb=g.width(b);
                        using Tensor=typename D::value_type::mapped_type::mapped_type;
                        Tensor block({na,nb});
                        for (size_t i=0; i<na; ++i)
                            for (size_t j=0; j<nb; ++j)
                            {
                                const size_t u=g.ao[a]+i;
                                const size_t v=g.ao[b]+j;
                                const Complex element=-phase*(h[u+m*(v+m*r)]+std::conj(h[v+m*(u+m*neg)]));
                                if (!std::isfinite(std::abs(element))) throw std::runtime_error("nonfinite Bloch Hexx");
                                assign(block(i,j),element);
                            }
                        ex.Hexxs[s][a][{b,mesh.cells[r]}]=std::move(block);
                    }
            }
        }
        const double elapsed=barrier(fit.comm)-tic;
        report("exchange",elapsed,before);
    }

    template<class CV,class Basis,class Ex>
    void differentiate(CV& cv,const Basis& basis,Ex& ex)
    {
        if (differentiated) return;
        const double tic=barrier(fit.comm);
        const long long before=writes();
        const int nat=g.type.size();
        Row forces(3*nat);
        GPU gpu;
        Matrix unused;
        for (SpinState& state:states) exchange(gpu,cv,basis,state,unused,&forces);
        Parallel_Common::reduce_data(forces.data(),forces.size(),fit.comm);
        const double factor=states.size()==1?-2.:-1.;
        ex.force_exx.create(nat,3);
        for (size_t i=0; i<forces.size(); ++i) ex.force_exx.c[i]=factor*forces[i];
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
}
#endif
