#ifndef ABACUS_RIRS_FOURIER_H
#define ABACUS_RIRS_FOURIER_H
#include "raw_kernel.h"
#include <type_traits>
#include "source_base/math_sphbes.h"
namespace rirs
{
template<class CV,class Cell>
Row fourier(CV& cv,const Cell& cell,int rank,int size,const Row* adjoint)
{
    GPU gpu;
    Geometry g(cell,cv,60);
    const int p=g.aux.back();
    Row gradient(3*cell.nat);
    const decltype(cell.latvec)& lattice=cell.latvec;
    if(lattice.e11!=lattice.e22 || lattice.e11!=lattice.e33)
        throw std::invalid_argument("spherical reciprocal grid requires cubic BTO");
    const double side=lattice.e11*cell.lat0;
    const double step=2*M_PI/side;
    const double omega=.11;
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
    // Keep the physical reciprocal cutoff fixed as the supercell grows.
    const int limit=int(std::ceil(68*side/15.1-1e-10));
    std::vector<Row> radial(limit*limit+1);
    std::vector<int> index;
    Points dirs;
    for(int i=0;i<=limit;++i)
        for(int j=-limit;j<=limit;++j)
            for(int k=-limit;k<=limit;++k)
            {
                int s=i*i+j*j+k*k;
                if(s>limit*limit || (!i && (j<0 || (!j && k<0)))) continue;
                dirs.emplace_back(i,j,k);
                index.push_back(s);
            }
    #pragma omp parallel for schedule(dynamic)
    for(int s=0;s<=limit*limit;++s)
    {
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
    bool first=true;
    if(adjoint) gpu.load_left(*adjoint);
    for(int start=2048*rank;start<int(dirs.size());start+=2048*size)
    {
        int n=std::min(2048,int(dirs.size())-start);
        Row chi(p*2*n);
        #pragma omp parallel for
        for(int k=0;k<n;++k)
        {
            Point d=dirs[start+k];
            int s=index[start+k];
            ModuleBase::matrix y(121,1);
            Point unit=s?d:Point(0,0,1);
            ModuleBase::YlmReal::Ylm_Real(121,1,&unit,y);
            int f=0;
            for(int t=0;t<int(basis.size());++t)
            {
                for(int a=0;a<cell.nat;++a) if(g.type[a]==t)
                {
                    int r=f;
                    int b=g.aux[a];
                    double phase=-step*(d*centers[a]);
                    for(int l=0;l<int(basis[t].size());++l)
                    {
                        double angle=phase-M_PI*l/2;
                        double c=std::cos(angle);
                        double sn=std::sin(angle);
                        for(size_t orbital=0;orbital<basis[t][l].size();++orbital)
                        {
                            double u=radial[s][r++]*std::sqrt((s?2.:1.)/cell.omega);
                            for(int m=0;m<=2*l;++m,++b)
                            {
                                double z=u*y(l*l+m,0);
                                chi[b+2*p*k]=z*c;
                                chi[b+2*p*k+p]=z*sn;
                            }
                        }
                    }
                }
                for(const typename AuxBasis::value_type::value_type& shell:basis[t]) f+=shell.size();
            }
        }
        for(int k=0;k<n;++k)
        {
            double q=step*step*index[start+k];
            double weight=std::sqrt(q?(-4*M_PI*std::expm1(-q/(4*omega*omega))/q):M_PI/(omega*omega));
            for(int i=0;i<2*p;++i) chi[i+2*p*k]*=weight;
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
                    }
                    change+=2*step*phase*dirs[start+k];
                }
                gradient[3*a]+=change.x;
                gradient[3*a+1]+=change.y;
                gradient[3*a+2]+=change.z;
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
}
#endif
