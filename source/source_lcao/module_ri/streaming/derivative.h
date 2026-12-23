#ifndef ABACUS_RIRS_DERIVATIVE_H
#define ABACUS_RIRS_DERIVATIVE_H
#include "polaron.h"
#include "adjoint.h"

namespace rirs
{
struct Derivative
{
    Row force,stress;
    explicit Derivative(int nat):force(3*nat),stress(9) {}
    void pair(int a,int b,Point delta,Point grad)
    {
        const double r[]={delta.x,delta.y,delta.z},v[]={grad.x,grad.y,grad.z};
        for(int i=0;i<3;++i)
        {
            force[3*a+i]+=v[i];
            force[3*b+i]-=v[i];
            for(int j=0;j<3;++j) stress[3*i+j]-=v[i]*r[j];
        }
    }
};

inline Row transpose(const Row& a,int rows,int cols)
{
    Row b(a.size());
    #pragma omp parallel for
    for(int j=0;j<cols;++j)
        for(int i=0;i<rows;++i) b[j+i*cols]=a[i+j*rows];
    return b;
}

template<class CV,class Cell,class Basis,class Ex>
void differentiate(Kernel& k,CV& cv,const Cell& cell,const Basis& basis,double cutoff,Ex& ex)
{
    if(k.differentiated) return;
    if(k.integrate)
    {
        const long long before=writes();
        const double tic=barrier(k.comm);
        const int rank=k.rank;
        const int size=k.ranks;
        Geometry g(cell,cv,60.);
        GPU gpu;
        const int n=k.points.size();
        const int m=g.ao.back();
        const int alpha=n/m;
        Row sum(3*cell.nat);
        for(const Row& d:k.densities)
        {
            IonicBars bars;
            Row h;
            adaptive(k,gpu,d,&h,&bars);
            gpu.clear();
            Row().swap(h);
            Row force(3*cell.nat);
            {
                Row tmp;
                fine_rhs(basis,cv.raw_basis(true),g,bars.xd,n,rank,size,tmp,nullptr,true,&force);
            }
            Row().swap(bars.xd);
            for(int a=rank;a<cell.nat;a+=size)
                for(size_t j=0;j<g.images.size();++j)
                {
                    int b=g.images[j].first;
                    Point grad;
                    for(int i=alpha*g.ao[a];i<alpha*g.ao[a+1];++i)
                    {
                        Point delta=k.points[i]-g.centers[j];
                        if(delta.norm()<cutoff)
                            evaluate(basis[g.type[b]],delta,bars.x.data()+i+n*g.ao[b],n,&grad);
                    }
                    force[3*b]+=grad.x; force[3*b+1]+=grad.y; force[3*b+2]+=grad.z;
                    force[3*a]-=grad.x; force[3*a+1]-=grad.y; force[3*a+2]-=grad.z;
                }
            Row().swap(bars.x);
            if(k.shared_fit)
            {
                bars.v.resize(size_t(k.metric_width)*k.metric_width);
                Parallel_Common::bcast_data(bars.v.data(),bars.v.size(),k.comm);
            }
            Row dv=fourier(cv,cell,rank,size,&bars.v);
            for(size_t i=0;i<sum.size();++i) sum[i]+=(k.densities.size()==1?-2.:-1.)*(force[i]-dv[i]);
        }
        Parallel_Common::reduce_data(sum.data(),sum.size(),k.comm);
        ex.force_exx.create(cell.nat,3);
        std::copy(sum.begin(),sum.end(),ex.force_exx.c);
        k.differentiated=true;
        std::printf("RIRS_IO,force,%d,%.9g,%lld\n",rank,barrier(k.comm)-tic,(long long)(writes()-before));
        return;
    }
    if(k.dunlap) throw std::invalid_argument("Dunlap derivatives unavailable");
    const double start=barrier(k.comm);
    const auto io=writes();
    int rank,size;
    MPI_Comm_rank(k.comm,&rank);
    MPI_Comm_size(k.comm,&size);
    GPU gpu;
    Geometry g(cell,cv,6*cutoff);
    const int m=g.ao.back(),n=k.points.size(),nat=cell.nat;
    const int begin=n*rank/size,width=n*(rank+1)/size-begin;
    const double factor=k.densities.size()==1?-2.:-1.;
    Derivative result(nat);
    Row bar(n*m);
    std::vector<Row> weight(nat);
    for(int a=rank;a<nat;a+=size) weight[a].resize(n*g.naux(a));
    // W = dE/dK. Compute W Z on column slabs and scatter to owners.
    for(int owner=0;owner<size;++owner)
    {
        int first=n*owner/size,last=n*(owner+1)/size;
        for(int off=first;off<last;off+=1024)
        {
            int count=std::min(1024,last-off);
            Row w(n*count);
            if(rank==owner)
            {
                Row local(k.local.begin()+m*(off-first),k.local.begin()+m*(off-first+count));
                for(const auto& d:k.densities)
                {
                    Row y=gpu.multiply(m,count,m,d,local);
                    Row rho=gpu.multiply(n,count,m,k.x,y);
                    for(size_t i=0;i<rho.size();++i)
                    {
                        w[i]+=factor*rho[i]*rho[i];
                        rho[i]*=4*factor*k.kernel[n*(off-first)+i];
                    }
                    Row dx=gpu.multiply(n,m,count,rho,y,true);
                    for(size_t i=0;i<bar.size();++i) bar[i]+=dx[i];
                }
            }
            MPI_Bcast(w.data(),w.size(),MPI_DOUBLE,owner,k.comm);
            for(int a=rank;a<nat;a+=size)
            {
                auto& t=k.tiles[a];
                int p=g.naux(a),r=t.index.size();
                Row local(r*count);
                for(int j=0;j<count;++j)
                    for(int i=0;i<r;++i) local[i+r*j]=w[t.index[i]+n*j];
                auto wz=gpu.multiply(p,count,r,transpose(t.z,r,p),local);
                std::copy(wz.begin(),wz.end(),weight[a].begin()+p*off);
            }
        }
    }
    SphereFit solver;
    for(int a=rank;a<nat;a+=size)
    {
        auto& t=k.tiles[a];
        int p=g.naux(a),r=t.index.size(),na=g.width(a);
        Point center=cell.lat0*cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
        // dV = Z^T W Z. Fold all images of the same Gamma block.
        std::vector<Row> dv(nat);
        for(int b=0;b<nat;++b)
        {
            const auto& u=k.tiles[b];
            const int s=u.index.size();
            Row slice(p*s);
            for(int i=0;i<s;++i) std::copy_n(weight[a].data()+p*u.index[i],p,slice.data()+p*i);
            dv[b]=gpu.multiply(p,g.naux(b),s,slice,u.z);
        }
        weight[a].clear();
        std::vector<Image> sphere;
        std::map<Image,Point> delta;
        for(size_t i=0;i<g.images.size();++i)
        {
            Point v=g.centers[i]-center;
            if(v.norm()<=2*cutoff) sphere.push_back(g.images[i]);
            delta[g.images[i]]=v;
        }
        const std::map<std::string,bool> flags{{"cal_dC",true},{"writable_Cws",false},
            {"writable_dCws",false},{"writable_Vws",false},{"writable_dVws",false}};
        for(size_t j=0;j<g.images.size();j+=32)
        {
            std::vector<Image> chunk(g.images.begin()+j,g.images.begin()+std::min(j+32,g.images.size()));
            auto deriv=cv.cal_dVs(cell,{a},chunk,flags);
            for(auto& e:deriv[a])
            {
                const int b=e.first.first;
                double vec[3]={};
                for(int h=0;h<3;++h)
                    for(int q=0;q<g.naux(b);++q)
                        for(int i=0;i<p;++i) vec[h]+=dv[b][i+p*q]*e.second[h](i,q);
                result.pair(a,b,delta[e.first],Point(vec[0],vec[1],vec[2]));
            }
        }
        Row x(r*m),bz(r*p);
        for(int j=0;j<m;++j)
            for(int i=0;i<r;++i) x[i+r*j]=k.x[t.index[i]+n*j];
        // bar_Z = 2 W (V Z^T)^T, in the local support.
        for(const auto& d:k.densities)
        {
            Row y=gpu.multiply(r,m,m,x,d);
            for(int off=0;off<n;off+=1024)
            {
                int count=std::min(1024,n-off);
                Row slice(count*m);
                for(int j=0;j<m;++j) std::copy_n(k.x.data()+j*n+off,count,slice.data()+j*count);
                auto rho=gpu.multiply(r,count,m,y,slice,true);
                for(double& v:rho) v=2*factor*v*v;
                Row vz(t.vz.begin()+p*off,t.vz.begin()+p*(off+count));
                auto dz=gpu.multiply(r,p,count,rho,vz,true);
                for(size_t i=0;i<bz.size();++i) bz[i]+=dz[i];
            }
        }
        Row u,dx;
        {
            auto gram=gpu.multiply(r,r,m,x,x,true);
            std::vector<int> idx(r);
            std::iota(idx.begin(),idx.end(),0);
            u=solver.solve(gram,bz,idx,r,p);
            dx=fit_response(gpu,x,gram,t.z,u,r,m,p);
        }
        Row ux(size_t(r)*na*p);
        for(int q=0;q<p;++q)
            for(int i=0;i<na;++i)
                for(int l=0;l<r;++l) ux[l+r*(i+na*q)]=2*u[l+r*q]*x[l+r*(g.ao[a]+i)];
        auto bc=gpu.multiply(m,na*p,r,transpose(x,r,m),ux);
        Row folded(size_t(m)*na*p);
        for(size_t j=0;j<sphere.size();j+=4)
        {
            std::vector<Image> chunk(sphere.begin()+j,sphere.begin()+std::min(j+4,sphere.size()));
            auto blocks=cv.cal_Cs_dCs(cell,{a},chunk,flags);
            for(auto& e:blocks.first[a])
            {
                int b=e.first.first,nb=g.width(b);
                auto& dc=blocks.second.at(a).at(e.first);
                double vec[3]={};
                for(int q=0;q<p;++q)
                    for(int i=0;i<na;++i)
                        for(int h=0;h<nb;++h)
                        {
                            int pos=g.ao[b]+h+m*(i+na*q);
                            folded[pos]+=e.second(q,i,h);
                            for(int j=0;j<3;++j) vec[j]+=bc[pos]*dc[j](q,i,h);
                        }
                result.pair(a,b,delta[e.first],Point(vec[0],vec[1],vec[2]));
            }
        }
        ux=gpu.multiply(r,m,na*p,ux,folded,true);
        for(size_t i=0;i<dx.size();++i) dx[i]+=ux[i];
        ux=gpu.multiply(r,na*p,m,x,folded);
        for(int q=0;q<p;++q)
            for(int i=0;i<na;++i)
                for(int l=0;l<r;++l) dx[l+r*(g.ao[a]+i)]+=2*u[l+r*q]*ux[l+r*(i+na*q)];
        for(int j=0;j<m;++j)
            for(int i=0;i<r;++i) bar[t.index[i]+n*j]+=dx[i+r*j];
    }
    MPI_Allreduce(MPI_IN_PLACE,bar.data(),bar.size(),MPI_DOUBLE,MPI_SUM,k.comm);
    for(int a=rank;a<nat;a+=size)
    {
        Point center=cell.lat0*cell.atoms[g.type[a]].tau[cell.iat2ia[a]];
        for(size_t j=0;j<g.images.size();++j)
        {
            const int b=g.images[j].first;
            Point grad;
            for(int i=10*g.ao[a];i<10*g.ao[a+1];++i)
            {
                Point delta=k.points[i]-g.centers[j];
                if(delta.norm()<cutoff)
                    evaluate(basis[g.type[b]],delta,bar.data()+i+n*g.ao[b],n,&grad);
            }
            result.pair(b,a,center-g.centers[j],grad);
        }
    }
    for(Row* v:{&result.force,&result.stress})
        MPI_Allreduce(MPI_IN_PLACE,v->data(),v->size(),MPI_DOUBLE,MPI_SUM,k.comm);
    ex.force_exx.create(nat,3);
    ex.stress_exx.create(3,3);
    std::copy(result.force.begin(),result.force.end(),ex.force_exx.c);
    for(int i=0;i<9;++i) ex.stress_exx.c[i]=result.stress[i]/cell.omega;
    k.differentiated=true;
    auto elapsed=barrier(k.comm)-start;
    if(!rank) std::printf("POLARON derivative seconds=%.6f bytes=%lld\n",elapsed,writes()-io);
}
} // namespace rirs
#endif
