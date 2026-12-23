#ifndef ABACUS_RIRS_FOURIER_H
#define ABACUS_RIRS_FOURIER_H
#include "raw_kernel.h"
#include "sample.h"
#include <type_traits>
#include "source_base/math_sphbes.h"
#include "source_base/ylm.h"
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
#include "fourier_blocks.h"
#endif
namespace rirs
{
#if defined(__CUBLASMP) && defined(__CUSOLVERMP)
template<class CV, class Cell>
Row distributed_fourier(CV& cv,const Cell& cell,int rank,int size,const Row* adjoint)
{
    const Geometry g(cell,cv,60.);
    const decltype(cell.latvec)& lattice=cell.latvec;
    if (lattice.e12 || lattice.e13 || lattice.e21 || lattice.e23 || lattice.e31 || lattice.e32)
        throw std::invalid_argument("distributed Gamma requires orthogonal supercells");
    // Express all three reciprocal axes in units of the common step.
    // For 4 x 5 x 5 BTO, (5i,4j,4k) shares exactly the original cutoff.
    int sx = 1;
    int sy = 1;
    int sz = 1;
    if (lattice.e11 != lattice.e22 || lattice.e11 != lattice.e33)
    {
        if (lattice.e11 != 4 || lattice.e22 != 5 || lattice.e33 != 5)
            throw std::invalid_argument("expected cubic or 4 x 5 x 5 BTO");
        sx = 5;
        sy = 4;
        sz = 4;
    }
    const double side=lattice.e11*cell.lat0*sx;
    const double step=2*M_PI/side;
    const double omega=.11;
    typedef typename std::decay<decltype(cv.raw_basis(false))>::type AuxBasis;
    const AuxBasis& basis=cv.raw_basis(false);
    Points centers;
    for (int a=0;a<cell.nat;++a)
        centers.push_back(cell.lat0*cell.atoms[g.type[a]].tau[cell.iat2ia[a]]);
    const int limit=int(std::ceil(68*side/15.1-1e-10));
    std::vector<Row> radial(limit*limit+1);
    std::vector<unsigned char> present(radial.size());
    int owned = 0;
    std::vector<int> index;
    Points dirs;
    for(int i=0;i<=limit;i+=sx)
        for(int j=-(limit/sy)*sy;j<=limit;j+=sy)
            for(int k=-(limit/sz)*sz;k<=limit;k+=sz)
            {
                int s=i*i+j*j+k*k;
                if(s>limit*limit || (!i && (j<0 || (!j && k<0)))) continue;
                dirs.emplace_back(i,j,k);
                index.push_back(s);
                present[s] = 1;
            }
    for (unsigned char& in_sphere : present)
        if (in_sphere) in_sphere = 1 + (owned++ % size);
    #pragma omp parallel for schedule(dynamic)
    for(int s=0;s<=limit*limit;++s)
    {
        if (!present[s] || present[s] != rank + 1) continue;
        for(const typename AuxBasis::value_type& type:basis)
            for(int l=0;l<int(type.size());++l)
                for(const typename AuxBasis::value_type::value_type::value_type& f:type[l])
                {
                    double sum=0;
                    for(int j=0;j<f.getNr();++j)
                    {
                        double r=f.getRadial(j);
                        int weight=(j==0 || j==f.getNr()-1)?1:(j%2?4:2);
                        sum+=weight*f.getRab(j)*r*r*f.getPsi(j)*
                             ModuleBase::Sphbes::sphbesj(l,step*std::sqrt(s)*r);
                    }
                    radial[s].push_back(4*M_PI*sum/3);
                }
    }
    for (unsigned char& owner : present)
        if (owner) owner = 1;
    distributed::share_radial(radial, present);
    return distributed::fourier_blocks(basis, g, centers, dirs, index, radial, step, omega,
                                        cell.omega, rank, size, adjoint, sx, sy, sz);
}
#endif
struct RadialTable
{
    double omega=.11;
    std::vector<Row> samples;
};

template<bool shifted, class CV,class Cell>
Row fourier_block(CV& cv,const Cell& cell,int rank,int size,const Row* adjoint,bool strain,
                  const Point& transfer, RadialTable& table)
{
    GPU gpu;
    Geometry g(cell,cv,60);
    const int width=g.aux.back();
    const int p=shifted?2*width:width;
    const int nf=3*cell.nat;
    Row gradient(nf+(strain?9:0));
    const decltype(cell.latvec.Inverse()) dual=cell.latvec.Inverse().Transpose();
    const double omega=table.omega;
    const double range=1/(4*omega*omega);
    ModuleBase::Ylm::set_coefficients();
    typedef typename std::decay<decltype(cv.raw_basis(false))>::type AuxBasis;
    const AuxBasis& basis=cv.raw_basis(false);
    const size_t count=size_t(p)*p;
    Row V(adjoint?0:count);
    Points centers;
    for(int a=0;a<cell.nat;++a)
    {
        Point c=cell.lat0*cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
        centers.push_back(c);
    }
    // Freeze the integer sphere during strain. The undeformed BTO40
    // and BTO135 cells use radii 68 and 102, respectively.
    const double radius=34*2*M_PI/7.55;
    const double extent=std::max({cell.a1.norm(),cell.a2.norm(),cell.a3.norm()});
    const int limit=shifted?int(std::ceil(radius*extent*cell.lat0/(2*M_PI)+0.5)):
                            int(std::lround(34*std::cbrt(cell.nat/5.)));
    constexpr double spacing=.003;
    double qmax=0;
    Points dirs;
    const int begin=shifted?-limit:0;
    for(int i=begin;i<=limit;++i)
        for(int j=-limit;j<=limit;++j)
            for(int k=-limit;k<=limit;++k)
            {
                int s=i*i+j*j+k*k;
                if(!shifted && (s>limit*limit || (!i && (j<0 || (!j && k<0))))) continue;
                const Point q=((Point(i,j,k)+transfer)*dual)*(2*M_PI/cell.lat0);
                if(shifted && q.norm()>radius) continue;
                dirs.push_back(q);
                qmax=std::max(qmax,q.norm());
            }
    std::vector<Row>& radial=table.samples;
    const int previous=radial.size();
    const int bins=int(qmax/spacing)+3;
    if(bins>previous) radial.resize(bins);
    #pragma omp parallel for schedule(dynamic)
    for(int s=previous;s<bins;++s)
    {
        for(const typename AuxBasis::value_type& type:basis)
            for(int l=0;l<int(type.size());++l)
                for(const typename AuxBasis::value_type::value_type::value_type& f:type[l])
                {
                    double sum=0;
                    double slope=0;
                    for(int j=0;j<f.getNr();++j)
                    {
                        double r=f.getRadial(j);
                        int weight=(j==0 || j==f.getNr()-1)?1:(j%2?4:2);
                        const double w=weight*f.getRab(j)*r*r*f.getPsi(j);
                        const double qr=spacing*s*r;
                        sum+=w*ModuleBase::Sphbes::sphbesj(l,qr);
                        slope+=w*r*ModuleBase::Sphbes::dsphbesj(l,qr);
                    }
                    radial[s].push_back(4*M_PI*sum/3);
                    radial[s].push_back(4*M_PI*slope/3);
                }
    }
    bool first=true;
    int lmax=0;
    for(const typename AuxBasis::value_type& type:basis)
        lmax=std::max(lmax,int(type.size())-1);
    if(adjoint) gpu.load_left(*adjoint);
    for(int start=2048*rank;start<int(dirs.size());start+=2048*size)
    {
        int n=std::min(2048,int(dirs.size())-start);
        Row chi(p*2*n);
        Points dq(strain?chi.size():0);
        #pragma omp parallel for
        for(int k=0;k<n;++k)
        {
            Point d=dirs[start+k];
            const double norm=d.norm();
            const Point unit=norm?d*(1./norm):Point(0,0,1);
            double y[121];
            double gy[363];
            ModuleBase::Ylm::grad_rl_sph_harm(lmax,unit.x,unit.y,unit.z,y,gy);
            const double multiplicity=(!shifted && norm)?2.:1.;
            const double scale=std::sqrt(multiplicity/cell.omega);
            const int bin=int(norm/spacing);
            const double v=norm/spacing-bin;
            const Row& lo=radial[bin];
            const Row& hi=radial[bin+1];
            Row values(lo.size());
            for(size_t j=0;j<lo.size();j+=2)
            {
                values[j]=scale*((1-v)*(1-v)*((1+2*v)*lo[j]+spacing*v*lo[j+1])
                                 +v*v*((3-2*v)*hi[j]+spacing*(v-1)*hi[j+1]));
                values[j+1]=scale*(6*v*(1-v)*(hi[j]-lo[j])/spacing
                                 +(1-v)*(1-3*v)*lo[j+1]+v*(3*v-2)*hi[j+1]);
            }
            int f=0;
            for(int t=0;t<int(basis.size());++t)
            {
                for(int a=0;a<cell.nat;++a) if(g.type[a]==t)
                {
                    int r=f;
                    int b=g.aux[a];
                    double phase=-(d*centers[a]);
                    for(int l=0;l<int(basis[t].size());++l)
                    {
                        double angle=phase-M_PI*l/2;
                        double c=std::cos(angle);
                        double sn=std::sin(angle);
                        for(size_t orbital=0;orbital<basis[t][l].size();++orbital)
                        {
                            const double u=values[2*r];
                            const double du=values[2*r+1];
                            ++r;
                            for(int m=0;m<=2*l;++m,++b)
                            {
                                const int lm=l*l+m;
                                const int pos=b+2*p*k;
                                const double z=u*y[lm];
                                chi[pos]=z*c;
                                chi[pos+p]=z*sn;
                                // Rows of [Re chi, Im chi; -Im chi, Re chi] generate
                                // the real representation of conj(chi_i) chi_j.
                                if(shifted)
                                {
                                    chi[pos+width]=-chi[pos+p];
                                    chi[pos+p+width]=chi[pos];
                                }
                                if(strain && norm)
                                {
                                    const Point dy(gy[3*lm],gy[3*lm+1],gy[3*lm+2]);
                                    const Point dz=du*y[lm]*unit+(u/norm)*(dy-l*y[lm]*unit);
                                    dq[pos]=dz*c;
                                    dq[pos+p]=dz*sn;
                                }
                            }
                        }
                    }
                }
                for(const typename AuxBasis::value_type::value_type& shell:basis[t]) f+=shell.size();
            }
        }
        for(int k=0;k<n;++k)
        {
            const double q=dirs[start+k].norm2();
            double weight=std::sqrt(q?(-4*M_PI*std::expm1(-q/(4*omega*omega))/q):M_PI/(omega*omega));
            for(int i=0;i<2*p;++i) chi[i+2*p*k]*=weight;
            if(strain)
            {
                const double logk=q?(range*std::exp(-range*q)/(-std::expm1(-range*q))-1/q):0.;
                for(int j=2*p*k;j<2*p*(k+1);++j)
                    dq[j]=weight*dq[j]+(chi[j]*logk)*dirs[start+k];
            }
        }
        if(adjoint)
        {
            Row back=gpu.apply_left(p,2*n,chi);
            #pragma omp parallel for
            for(int a=0;a<cell.nat;++a)
            {
                Point change;
                for(int k=0;k<n;++k)
                {
                    double phase=0;
                    for(int i=g.aux[a];i<g.aux[a+1];++i)
                    {
                        int j=i+2*p*k;
                        phase+=back[j]*chi[j+p]-back[j+p]*chi[j];
                        if(shifted)
                        {
                            j+=width;
                            phase+=back[j]*chi[j+p]-back[j+p]*chi[j];
                        }
                    }
                    change+=2*phase*dirs[start+k];
                }
                gradient[3*a]+=change.x;
                gradient[3*a+1]+=change.y;
                gradient[3*a+2]+=change.z;
            }
            if(strain)
            {
                #pragma omp parallel
                {
                    double response[9]={};
                    #pragma omp for
                    for(int k=0;k<n;++k)
                    {
                        Point change;
                        double volume=0;
                        for(int j=2*p*k;j<2*p*(k+1);++j)
                        {
                            change+=back[j]*dq[j];
                            volume+=back[j]*chi[j];
                        }
                        add_reciprocal_strain(response,dirs[start+k],change,volume);
                    }
                    #pragma omp critical
                    for(int i=0;i<9;++i) gradient[nf+i]+=response[i];
                }
            }
        }
        else
        {
            gpu.accumulate_outer(p,2*n,chi,first);
            first=false;
        }
    }
    if(adjoint) return gradient;
    if(!first) gpu.download(V);
    return V;
}

template<class CV,class Cell>
Row fourier(CV& cv,const Cell& cell,int rank,int size,const Row* adjoint,bool strain)
{
    RadialTable table;
    const Point gamma;
    return fourier_block<false>(cv,cell,rank,size,adjoint,strain,gamma,table);
}
}
#endif
