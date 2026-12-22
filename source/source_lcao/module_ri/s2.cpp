#include "s2.h"
#include "source_base/ylm.h"
#include "s2_domain.h"
#include <chrono>
#include "source_lcao/module_lr/utils/exciton_plotter.h"
#include <cuda_runtime.h>
#include <cmath>
#include <numeric>
#include <set>
#include <iostream>
#include "windows.h"
namespace s2 {
using V=ModuleBase::Vector3<double>;
using Key=std::array<int,3>;
using Index=std::pair<int,int>;
void dx_phi(const OrbitalEvaluator::AtomTypeData& td,V d,Arr& dx,int axis){
    const double r=d.norm();
    if(r<1.e-9) throw std::runtime_error("on-center gradient");
    const V u=d*(1./r);
    const int size=(td.nwl+1)*(td.nwl+1);
    Arr y(size);
    Arr gy(size*3);
    ModuleBase::Ylm::grad_rl_sph_harm(td.nwl,u.x,u.y,u.z,y.data(),gy.data());
    const double h=td.dr_uniform;
    const int i=r/h;
    const double t=r/h-i;
    for(const OrbitalEvaluator::AtomTypeData::RadialBlock& b:td.radial_blocks){
        const double* f=b.psi_uniform+i;
        const double* g=b.dpsi_uniform+i;
        const double p=f[0]+t*t*(3-2*t)*(f[1]-f[0])+h*t*(1-t)*((1-t)*g[0]-t*g[1]);
        const double dp=6*t*(1-t)*(f[1]-f[0])/h+(1-4*t+3*t*t)*g[0]+t*(3*t-2)*g[1];
        for(int j=0;j<b.size;j++){
            const int k=b.ylm_begin+j;
            const double* a=gy.data()+3*k;
            const double angular=a[axis]-u[axis]*(u.x*a[0]+u.y*a[1]+u.z*a[2]);
            dx[b.begin_iw+j]=dp*u[axis]*y[k]+p*angular/r;
        }
    }
}
struct Cluster {
    V center;
    int type;
    int nw;
    int offset;
    std::vector<V> points;
    std::vector<int> ids;
};
struct Plan {
    int nat;
    Tile t;
    Arr w;
    std::vector<Panel> panels;
    std::vector<Cluster> atoms;
    Arr density;
    Pullback bar;
    OrbitalEvaluator eval;
    ModuleBase::Matrix3 lattice;
    std::vector<V> points;
};
const Arr& derivatives(Plan& s,bool stress){
    Pullback& bar=s.bar;
    if(!bar.forces.empty()) return stress?bar.stress:bar.forces;
    const double start=MPI_Wtime();
    Tile& t=s.t;
    const int b=t.grid;
    const int g=b*b*b;
    bar.forces.resize(3*s.nat);
    bar.stress.resize(9);
    bar.x.resize(t.x.size());
    bar.grid.resize(t.samples.size());
    bar.spectrum.resize(g);
    accumulate(t,s.density,s.panels,&bar);
    for(int i=0;i<g;i++){
        double q[3]={};
        double q2=0;
        for(int j=0;j<3;j++){
            int k=i;
            for(int d=2;d>=0;d--){
                q[j]+=remainder(k%b,double(b))*t.reciprocal[3*d+j];
                k/=b;
            }
            q2+=q[j]*q[j];
        }
        const double z=q2/.0484;
        const double fac=q2==0?0:2*(1-z/expm1(z))/q2;
        for(int j=0;j<3;j++) for(int k=0;k<3;k++)
            bar.stress[3*j+k]+=bar.spectrum[i]*((j==k)+fac*q[j]*q[k]);
    }
    const ModuleBase::Matrix3 a=s.lattice;
    const ModuleBase::Matrix3 inv=a.Inverse();
    std::vector<int> owner(t.p+g);
    std::vector<V> delta(t.p+g,V(0,0,0));
    for(int i=0;i<s.nat;i++) for(int id:s.atoms[i].ids){
        owner[id]=i;
        delta[id]=s.points[id]-s.atoms[i].center;
    }
    for(int i=0;i<s.nat;i++){
        const Cluster& u=s.atoms[i];
        Arr grad(u.nw);
        const double r=s.eval.atypes_[u.type].rcut;
        const double rx=r*V(inv.e11,inv.e21,inv.e31).norm();
        const double ry=r*V(inv.e12,inv.e22,inv.e32).norm();
        const double rz=r*V(inv.e13,inv.e23,inv.e33).norm();
        for(int j=0;j<t.p+g;j++){
            const V f=(s.points[j]-u.center)*inv;
            for(int x=ceil(f.x-rx);x<=f.x+rx;x++)
            for(int y=ceil(f.y-ry);y<=f.y+ry;y++)
            for(int z=ceil(f.z-rz);z<=f.z+rz;z++){
                const V d=(f-V(x,y,z))*a;
                if(d.norm()>=r || d.norm()<1.e-9) continue;
                const V arm=d-delta[j];
                for(int axis=0;axis<3;axis++){
                    dx_phi(s.eval.atypes_[u.type],d,grad,axis);
                    double v=0;
                    for(int l=0;l<u.nw;l++){
                        const int k=u.offset+l;
                        v+=grad[l]*(j<t.p?bar.x[k*t.p+j]:bar.grid[k*g+j-t.p]);
                    }
                    bar.forces[3*owner[j]+axis]+=v;
                    bar.forces[3*i+axis]-=v;
                    for(int l=0;l<3;l++) bar.stress[3*axis+l]+=v*arm[l];
                }
            }
        }
    }
    printf("PULLBACK seconds=%.8g\n",MPI_Wtime()-start);
    return stress?bar.stress:bar.forces;
}
void spheres(Cluster& atom,int c,int& p){
    const double radii[]={.4,.85,1.4,2.1,3.2};
    const int count=c*atom.nw;
    const int extra=atom.points.empty()?0:1;
    for(int h=0;h<5;h++){
        int n=count/5+(h<count%5);
        for(int i=0;i<n;i++){
            double z=1-2*(i+.5)/n;
            double a=2.39996323*i+h+extra*1.42;
            double r=sqrt(1-z*z);
            atom.points.push_back(atom.center+V(r*cos(a),r*sin(a),z)*radii[h]);
            atom.ids.push_back(p++);
        }
    }
}

std::shared_ptr<Plan> prepare(const UnitCell& cell,const LCAO_Orbitals& orb,MPI_Comm comm,int c){
    const double start=MPI_Wtime();
    std::shared_ptr<Plan> plan=std::make_shared<Plan>();
    Plan& s=*plan;
    Tile& t=s.t;
    s.nat=cell.nat;
    s.atoms.resize(s.nat);
    const ModuleBase::Matrix3 a=cell.latvec*cell.lat0;
    const ModuleBase::Matrix3 inv=a.Inverse();
    const double lattice[]={a.e11,a.e12,a.e13,a.e21,a.e22,a.e23,a.e31,a.e32,a.e33};
    const double inverse[]={inv.e11,inv.e12,inv.e13,inv.e21,inv.e22,inv.e23,inv.e31,inv.e32,inv.e33};
    t.volume=fabs(a.Det());
    double extent[3]={};
    for(int j=0;j<3;j++){
        for(int k=0;k<3;k++){
            const double v=inverse[3*k+j];
            t.reciprocal[3*j+k]=6.283185307179586*v;
            extent[j]+=v*v;
        }
        extent[j]=sqrt(extent[j]);
    }
    t.grid=std::getenv("GRID")?std::atoi(std::getenv("GRID")):36;
    const int extra=std::getenv("EXTRA")?std::atoi(std::getenv("EXTRA")):2;
    const int b=t.grid;
    const int g=b*b*b;
    Arr frac(3*s.nat);
    for(int i=0;i<s.nat;i++){
        Cluster& u=s.atoms[i];
        u.type=cell.iat2it[i];
        u.nw=cell.atoms[u.type].nw;
        u.offset=t.m;
        t.m+=u.nw;
        u.center=cell.atoms[u.type].tau[cell.iat2ia[i]]*cell.lat0;
        V f=u.center*inv;
        frac[3*i]=f.x-floor(f.x);
        frac[3*i+1]=f.y-floor(f.y);
        frac[3*i+2]=f.z-floor(f.z);
        spheres(u,c,t.p);
    }
    t.coarse=t.p;
    for(Cluster& u:s.atoms) spheres(u,extra,t.p);
    t.x.resize(size_t(t.p)*t.m);
    t.samples.resize(size_t(g)*t.m);
    std::vector<V> points(t.p+g);
    for(const Cluster& u:s.atoms) for(int j=0;j<u.ids.size();j++) points[u.ids[j]]=u.points[j];
    for(int i=0;i<g;i++) points[t.p+i]=s.atoms.front().center+V(i/b/b,i/b%b,i%b)*(1./b)*a;
    s.lattice=a;
    OrbitalEvaluator& eval=s.eval;
    eval.init(orb,cell);
    for(const Cluster& u:s.atoms){
        const double r=eval.atypes_[u.type].rcut;
        Arr phi(u.nw);
        for(int j=0;j<t.p+g;j++){
            V f=(points[j]-u.center)*inv;
            for(int x=ceil(f.x-r*extent[0]);x<=f.x+r*extent[0];x++)
            for(int y=ceil(f.y-r*extent[1]);y<=f.y+r*extent[1];y++)
            for(int z=ceil(f.z-r*extent[2]);z<=f.z+r*extent[2];z++){
                V d=(f-V(x,y,z))*a;
                if(d.norm()>=r) continue;
                eval.eval_phi(u.type,d,phi.data());
                for(int k=0;k<u.nw;k++){
                    if(j<t.p) t.x[(u.offset+k)*t.p+j]+=phi[k];
                    else t.samples[(u.offset+k)*g+j-t.p]+=phi[k];
                }
            }
        }
    }
    const double radius=std::getenv("RADIUS")?std::atof(std::getenv("RADIUS")):0;
    const double domain=std::getenv("DOMAIN")?std::atof(std::getenv("DOMAIN")):0;
    if(domain>0){
        for(const Cluster& u:s.atoms) t.ids.push_back(u.ids);
        t.local.resize(13*s.nat*s.nat);
        windows(s.nat,frac.data(),lattice,inverse,domain,4.,t.local.data());
        if(radius>0){
            t.pairs.resize(13*s.nat*s.nat);
            windows(s.nat,frac.data(),lattice,inverse,radius,4.,t.pairs.data());
        }
        s.panels=localized(t);
        printf("LOCAL domain=%.8g panels=%zu\n",domain,s.panels.size());
    }else s.w=kernel(t);
    if(std::getenv("DERIVATIVES")){
        s.points.swap(points);
        t.dx.resize(t.x.size());
        t.df.resize(t.samples.size());
    }else Arr().swap(t.samples);
    if(radius>0 && domain<=0){
        Arr win(13*s.nat*s.nat);
        windows(s.nat,frac.data(),lattice,inverse,radius,4.,win.data());
        for(int i=0;i<s.nat;i++) for(int j=0;j<s.nat;j++)
            for(int x:s.atoms[i].ids) for(int y:s.atoms[j].ids)
                s.w[x+y*t.p]*=win[13*(i*s.nat+j)];
    }
    printf("INDEPENDENT atoms=%d m=%d p=%d grid=%d c=%d extra=%d radius=%g kernel_s=%.8f\n",s.nat,t.m,t.p,b,c,extra,radius,MPI_Wtime()-start);
    return plan;
}
double compute(Plan& s,const Blocks& dm,Blocks& H){
    const double start=MPI_Wtime();
    const int m=s.t.m;
    const int p=s.t.p;
    Arr d(m*m);
    for(const Blocks::value_type& row:dm) for(const Blocks::mapped_type::value_type& entry:row.second){
        if(entry.first.second!=Key{0,0,0}) continue;
        const Cluster& a=s.atoms[row.first];
        const Cluster& b=s.atoms[entry.first.first];
        for(int y=0;y<b.nw;y++) for(int x=0;x<a.nw;x++)
            d[a.offset+x+m*(b.offset+y)]=entry.second(x,y);
    }
    if(!s.points.empty()){ s.density=d; s.bar=Pullback(); }
    Arr h=d;
    if(!s.panels.empty()) project(s.t,s.panels,d,h);
    else contract(1,m,m,p,p,h.data(),s.t.x.data(),s.t.x.data(),s.w.data());
    const double energy=std::inner_product(d.begin(),d.end(),h.begin(),0.);
    H.clear();
    for(int i=0;i<s.nat;i++) for(int j=0;j<s.nat;j++){
        const Cluster& a=s.atoms[i];
        const Cluster& b=s.atoms[j];
        RI::Tensor<double>& out=H[i][{j,{0,0,0}}];
        out=RI::Tensor<double>({size_t(a.nw),size_t(b.nw)});
        for(int y=0;y<b.nw;y++) for(int x=0;x<a.nw;x++) out(x,y)=h[a.offset+x+m*(b.offset+y)];
    }
    printf("TILE step_s=%.8f E=%.12g\n",MPI_Wtime()-start,energy);
    return energy;
}
}
