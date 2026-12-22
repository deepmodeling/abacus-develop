#include "s2.h"
#include "s2_domain.h"
#include <chrono>
#include "source_lcao/module_lr/utils/exciton_plotter.h"
#include <cuda_runtime.h>
#include <cmath>
#include <numeric>
#include <set>
#include <iostream>
namespace s2 {
using V=ModuleBase::Vector3<double>;

using Key=std::array<int,3>;
using Index=std::pair<int,int>;
const double pi=3.141592653589793;
V near(V d,V L){
    return {std::remainder(d.x,L.x),std::remainder(d.y,L.y),std::remainder(d.z,L.z)};
}
V coord(int i,int n){
    return V(i/n/n,i/n%n,i%n);
}
struct Cluster {
    V center;
    int type;
    int nw;
    int motif;
    Key bin;
    std::vector<V> points;
    std::vector<int> ids;
    std::vector<Index> support;
    int m=0;
    Arr x;
};
struct Pair {
    int i;
    int j;
    Arr w;
};
struct Plan {
    MPI_Comm comm;
    int rank;
    int size;
    int copies;
    int nat;
    bool full;
    V box;
    Key dims;
    std::vector<Cluster> atoms;
    std::map<Key,std::vector<int>> bins;
    std::map<std::array<int,4>,std::vector<Pair>> batches;
    std::map<Index,size_t> offsets;
    size_t count=0;
    Key wrap(Key v) const{
        for(int a=0;a<3;a++) v[a]=(v[a]%dims[a]+dims[a])%dims[a];
        return v;
    }
    Index canonical(int i,int j) const{
        if(full) return {i,j};
        const Cluster& u=atoms[i];
        const Cluster& v=atoms[j];
        Key d=v.bin;
        for(int a=0;a<3;a++) d[a]-=u.bin[a];
        return {u.motif,bins.at(wrap(d)).at(v.motif)};
    }
};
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
Tile sample(Plan& s,OrbitalEvaluator& eval,double length,bool si,Key origin){
    Tile t;
    t.n=s.full?2:(si?4:3);
    t.grid=(si||std::getenv("FINE_GRID"))?24:18;
    t.length=length;
    int reps=t.n*t.n*t.n;
    t.p=0;
    t.m=0;
    const std::vector<int>& base=s.bins.at(origin);
    V offset=V(origin[0],origin[1],origin[2])*length;
    for(int i:base){
        s.atoms[i].ids.clear();
        spheres(s.atoms[i],6,t.p);
        t.m+=s.atoms[i].nw*reps;
    }
    t.coarse=t.p;
    for(int i:base) spheres(s.atoms[i],2,t.p);
    int g=t.grid*t.grid*t.grid;
    int rows=g+t.p;
    std::vector<V> points(rows);
    for(int i:base){
        const Cluster& a=s.atoms[i];
        for(int k=0;k<a.ids.size();k++) points[a.ids[k]]=a.points[k]-offset;
    }
    for(int j=0;j<g;j++) points[t.p+j]=coord(j,t.grid)*(length/t.grid);
    V box=V(1,1,1)*(length*t.n);
    t.samples.resize(size_t(t.m)*rows);
    t.x.resize(t.m*t.p);
    t.phase.resize(2*reps*reps);
    int col=0;
    for(int r=0;r<reps;r++){
        V shift=coord(r,t.n);
        for(int k=0;k<reps;k++){
            V q=coord(k,t.n);
            double angle=2*pi*(shift.x*q.x+shift.y*q.y+shift.z*q.z)/t.n;
            t.phase[2*k*reps+r]=cos(angle);
            t.phase[(2*k+1)*reps+r]=sin(angle);
        }
        for(int i:base){
            const Cluster& atom=s.atoms[i];
            V center=atom.center-offset+shift*length;
            Arr phi(atom.nw);
            for(int j=0;j<rows;j++){
                V d=near(points[j]-center,box);
                int images=s.full?1:0;
                for(int u=-images;u<=images;u++) for(int v=-images;v<=images;v++) for(int w=-images;w<=images;w++){
                V dr=d+V(u*box.x,v*box.y,w*box.z);
                if(dr.norm()>=eval.atypes_[atom.type].rcut) continue;
                eval.eval_phi(atom.type,dr,phi.data());
                for(int l=0;l<atom.nw;l++){
                    t.samples[(col+l)*rows+j]+=phi[l];
                    if(j<t.p) t.x[(col+l)*t.p+j]+=phi[l];
                }
                }
            }
            col+=atom.nw;
        }
    }
    return t;
}
void expand(Plan& s,OrbitalEvaluator& eval){
    const std::vector<int>& base=s.bins.at({0,0,0});
    for(Cluster& a:s.atoms){
        const Cluster& origin=s.atoms[base[a.motif]];
        a.ids=origin.ids;
        int p=a.ids.size();
        std::set<Key> seen;
        for(int x=-2;x<=2;x++) for(int y=-2;y<=2;y++) for(int z=-2;z<=2;z++){
            Key bin=s.wrap({a.bin[0]+x,a.bin[1]+y,a.bin[2]+z});
            if(!seen.insert(bin).second) continue;
            for(int j:s.bins.at(bin)){
                const Cluster& b=s.atoms[j];
                if(near(a.center-b.center,s.box).norm()>3.2+eval.atypes_[b.type].rcut) continue;
                a.support.emplace_back(j,a.m);
                a.x.resize((a.m+b.nw)*p);
                Arr phi(b.nw);
                for(int k=0;k<p;k++){
                    V d=near(origin.points[k]-origin.center+a.center-b.center,s.box);
                    int images=s.dims[0]==2?1:0;
                    for(int u=-images;u<=images;u++) for(int v=-images;v<=images;v++) for(int w=-images;w<=images;w++){
                        V dr=d+V(u*s.box.x,v*s.box.y,w*s.box.z);
                        if(dr.norm()>=eval.atypes_[b.type].rcut) continue;
                        eval.eval_phi(b.type,dr,phi.data());
                        for(int l=0;l<b.nw;l++) a.x[(a.m+l)*p+k]+=phi[l];
                    }
                }
                a.m+=b.nw;
            }
        }
    }
}
std::shared_ptr<Plan> prepare(const UnitCell& cell,const LCAO_Orbitals& orb,MPI_Comm comm,int){
    double start=MPI_Wtime();
    std::shared_ptr<Plan> plan=std::make_shared<Plan>();
    Plan& s=*plan;
    s.comm=comm;
    MPI_Comm_rank(comm,&s.rank);
    MPI_Comm_size(comm,&s.size);
    if(cudaSetDevice(s.rank)!=cudaSuccess) throw std::runtime_error("GPU mapping");
    const bool si=cell.ntype==1;
    const double length=si?10.26:7.55;
    const ModuleBase::Matrix3& L=cell.latvec;
    if(fabs(L.e12)+fabs(L.e13)+fabs(L.e21)+fabs(L.e23)+fabs(L.e31)+fabs(L.e32)>1e-10)
        throw std::runtime_error("orthogonal cells only");
    s.box=V(L.e11,L.e22,L.e33)*cell.lat0;
    s.dims={int(round(s.box.x/length)),int(round(s.box.y/length)),int(round(s.box.z/length))};
    for(int d:s.dims) if(d<2||d>4) throw std::runtime_error("unsupported repeat");
    s.copies=s.dims[0]*s.dims[1]*s.dims[2];
    s.nat=cell.nat;
    s.full=cell.nat==40 && !std::getenv("PROJECT_D");
    s.atoms.resize(cell.nat);
    for(int i=0;i<cell.nat;i++){
        Cluster& a=s.atoms[i];
        a.type=cell.iat2it[i];
        a.nw=cell.atoms[a.type].nw;
        a.center=cell.atoms[a.type].tau[cell.iat2ia[i]]*cell.lat0;
        V v=a.center*(1./length);
        a.bin=s.wrap({int(floor(v.x+1e-7)),int(floor(v.y+1e-7)),int(floor(v.z+1e-7))});
        a.motif=s.bins[a.bin].size();
        s.bins[a.bin].push_back(i);
    }
    const std::vector<int>& base=s.bins.at({0,0,0});
    if(s.bins.size()!=s.copies) throw std::runtime_error("missing bin");
    for(const Cluster& a:s.atoms){
        const Cluster& b=s.atoms[base.at(a.motif)];
        if(s.bins.at(a.bin).size()!=base.size() || a.type!=b.type ||
            near(a.center-b.center,V(length,length,length)).norm()>1e-6)
            throw std::runtime_error("nonrepeating motif");
    }
    OrbitalEvaluator eval;
    eval.init(orb,cell);
    const bool robust=std::getenv("DUNLAP")!=nullptr;
    const bool independent=std::getenv("NO_REUSE")!=nullptr;
    int built=0;
    double norm2=0;
    int jobs=0;
    for(const decltype(s.bins)::value_type& source:s.bins){
    if(!independent && source.first!=Key{0,0,0}) continue;
    Tile t=sample(s,eval,length,si,source.first);
    Arr w=kernel(t,s.rank,s.size,robust);
    MPI_Allreduce(MPI_IN_PLACE,w.data(),w.size(),MPI_DOUBLE,MPI_SUM,s.comm);
    if(!jobs) expand(s,eval);
    std::map<std::array<int,4>,size_t> cursor;
    jobs=0;
    const double cutoff=18.;
    for(int i:base){
        const Cluster& a=s.atoms[i];
        for(int j=0;j<cell.nat;j++){
            const Cluster& b=s.atoms[j];
            if(!built){
                s.offsets[{a.motif,j}]=s.count;
                s.count+=a.nw*b.nw;
            }
            if(near(a.center-b.center,s.box).norm()>cutoff) continue;
            if(jobs++%s.size!=s.rank) continue;
            int p=a.ids.size();
            int q=b.ids.size();
            Pair pair{i,j,Arr(p*q)};
            for(int r=0;r<t.n*t.n*t.n;r++){
                V shift=coord(r,t.n);
                const Cluster& origin=s.atoms[base[b.motif]];
                V displacement=origin.center+shift*length-a.center;
                V delta=near(displacement,V(1,1,1)*(t.n*length));
                if(delta.norm()>cutoff) continue;
                V target=delta+a.center-origin.center;
                Key bin=s.wrap({int(round(target.x/length)),int(round(target.y/length)),int(round(target.z/length))});
                if(bin!=b.bin) continue;
                for(int u=0;u<q;u++) for(int v=0;v<p;v++)
                    pair.w[v+p*u]+=w[(r*t.p+b.ids[u])*t.p+a.ids[v]];
            }
            norm2+=std::inner_product(pair.w.begin(),pair.w.end(),pair.w.begin(),0.);
            const std::array<int,4> shape={a.m,b.m,p,q};
            if(independent) for(double& value:pair.w) value/=s.copies;
            if(!built) s.batches[shape].push_back(std::move(pair));
            else{
                Arr& current=s.batches.at(shape).at(cursor[shape]++).w;
                for(size_t l=0;l<current.size();l++) current[l]+=pair.w[l];
            }
        }
    }
    built+=jobs;
    }
    MPI_Allreduce(MPI_IN_PLACE,&norm2,1,MPI_DOUBLE,MPI_SUM,s.comm);
    if(s.full){
        // All 8 x 8 bin pairs are in range. Each rank owns complete
        // pairs and applies them to its copy of the actual Gamma D.
        int p=0;
        for(int i:base) p+=s.atoms[i].ids.size();
        Arr blocks(p*p*s.copies);
        for(const decltype(s.batches)::value_type& group:s.batches) for(const Pair& pair:group.second){
            const Cluster& a=s.atoms[pair.i];
            const Cluster& b=s.atoms[pair.j];
            const Key& d=b.bin;
            int off=(4*d[0]+2*d[1]+d[2])*p*p;
            for(int j=0;j<b.ids.size();j++) for(int i=0;i<a.ids.size();i++)
                blocks[off+p*b.ids[j]+a.ids[i]]=pair.w[j*a.ids.size()+i];
        }
        MPI_Allreduce(MPI_IN_PLACE,blocks.data(),blocks.size(),MPI_DOUBLE,MPI_SUM,s.comm);
        s.batches.clear();
        s.offsets.clear();
        s.count=0;
        for(int i=0;i<s.nat;i++) for(int j=0;j<s.nat;j++){
            s.offsets[{i,j}]=s.count;
            s.count+=s.atoms[i].nw*s.atoms[j].nw;
        }
        int m=0;
        std::vector<int> starts;
        for(int i=0;i<s.nat;i++){
            starts.push_back(m);
            m+=s.atoms[i].nw;
        }
        for(const decltype(s.bins)::value_type& group:s.bins){
            Cluster block;
            block.m=m;
            block.bin=group.first;
            for(int i=0;i<s.nat;i++) block.support.emplace_back(i,starts[i]);
            block.x.resize(m*p);
            for(int i:group.second){
                const Cluster& a=s.atoms[i];
                for(Index item:a.support) for(int l=0;l<s.atoms[item.first].nw;l++)
                    for(int k=0;k<a.ids.size();k++)
                        block.x[(starts[item.first]+l)*p+a.ids[k]]=a.x[(item.second+l)*a.ids.size()+k];
            }
            s.atoms.push_back(std::move(block));
        }
        int index=0;
        for(int i=s.nat;i<s.atoms.size();i++) for(int j=s.nat;j<s.atoms.size();j++){
            if(index++%s.size!=s.rank) continue;
            Key d=s.atoms[j].bin;
            for(int l=0;l<3;l++) d[l]-=s.atoms[i].bin[l];
            d=s.wrap(d);
            int off=(4*d[0]+2*d[1]+d[2])*p*p;
            Arr panel(blocks.begin()+off,blocks.begin()+off+p*p);
            s.batches[{m,m,p,p}].push_back({i,j,std::move(panel)});
        }
        s.copies=1;
    }
    if(!s.rank) printf("BLOCKS built=%d hits=%d mean_norm2=%.14g\n",built,jobs*int(s.bins.size())-built,norm2/built);
    printf("TILE rank=%d robust=%d jobs=%d kernel_s=%.8f\n",s.rank,int(robust),jobs,MPI_Wtime()-start);
    return plan;
}
double compute(Plan& s,const Blocks& dm,Blocks& H){
    double start=MPI_Wtime();
    Arr d(s.count);
    Arr h(s.count);
    double sum2=0;
    for(const Blocks::value_type& row:dm) for(const Blocks::mapped_type::value_type& entry:row.second){
        int i=row.first;
        int j=entry.first.first;
        if(entry.first.second!=Key{0,0,0}) continue;
        size_t off=s.offsets.at(s.canonical(i,j));
        for(int y=0;y<s.atoms[j].nw;y++) for(int x=0;x<s.atoms[i].nw;x++){
            double v=entry.second(x,y);
            d[off+y*s.atoms[i].nw+x]+=v/s.copies;
            sum2+=v*v;
        }
    }
    MPI_Allreduce(MPI_IN_PLACE,d.data(),d.size(),MPI_DOUBLE,MPI_SUM,s.comm);
    MPI_Allreduce(MPI_IN_PLACE,&sum2,1,MPI_DOUBLE,MPI_SUM,s.comm);
    double variance=sum2-s.copies*std::inner_product(d.begin(),d.end(),d.begin(),0.);
    int screened=0;
    for(const decltype(s.batches)::value_type& batch:s.batches){
        int m=batch.first[0];
        int n=batch.first[1];
        int p=batch.first[2];
        int q=batch.first[3];
        int limit=std::max(1,std::min(16,16000000/(m*n+p*m+q*n+2*p*q+p*n)));
        const std::vector<Pair>& jobs=batch.second;
        for(int first=0;first<jobs.size();first+=limit){
            int count=std::min(limit,int(jobs.size())-first);
            Arr x(count*m*p);
            Arr y(count*n*q);
            Arr w(count*p*q);
            Arr block(count*m*n);
            std::vector<const Pair*> live;
            for(int pass=0;pass<2;pass++){
                int total=pass?live.size():count;
                for(int z=0;z<total;z++){
                    const Pair& pair=pass?*live[z]:jobs[first+z];
                    const Cluster& a=s.atoms[pair.i];
                    const Cluster& b=s.atoms[pair.j];
                    int id=pass?z:live.size();
                    double peak=0;
                    for(Index left:a.support) for(Index right:b.support){
                        int i=left.first;
                        int j=right.first;
                        int nu=s.atoms[i].nw;
                        int nv=s.atoms[j].nw;
                        size_t off=s.offsets.at(s.canonical(i,j));
                        for(int v=0;v<nv;v++) for(int u=0;u<nu;u++){
                            size_t pos=off+v*nu+u;
                            double& value=block[id*m*n+(right.second+v)*m+left.second+u];
                            if(pass) h[pos]+=value;
                            else{
                                value=d[pos];
                                peak=std::max(peak,fabs(value));
                            }
                        }
                    }
                    if(pass) continue;
                    if(peak<1e-10){screened++;continue;}
                    live.push_back(&pair);
                    std::copy(a.x.begin(),a.x.end(),x.begin()+id*m*p);
                    std::copy(b.x.begin(),b.x.end(),y.begin()+id*n*q);
                    std::copy(pair.w.begin(),pair.w.end(),w.begin()+id*p*q);
                }
                if(!pass && !live.empty()) contract(live.size(),m,n,p,q,block.data(),x.data(),y.data(),w.data());
            }
        }
    }
    double energy=s.copies*std::inner_product(d.begin(),d.end(),h.begin(),0.);
    MPI_Allreduce(MPI_IN_PLACE,&energy,1,MPI_DOUBLE,MPI_SUM,s.comm);
    MPI_Allreduce(MPI_IN_PLACE,h.data(),h.size(),MPI_DOUBLE,MPI_SUM,s.comm);
    H.clear();
    for(int i=s.rank;i<s.nat;i+=s.size) for(int j=0;j<s.nat;j++){
        int m=s.atoms[i].nw;
        int n=s.atoms[j].nw;
        size_t off=s.offsets.at(s.canonical(i,j));
        RI::Tensor<double>& out=H[i][{j,{0,0,0}}];
        out=RI::Tensor<double>({size_t(m),size_t(n)});
        for(int y=0;y<n;y++) for(int x=0;x<m;x++) out(x,y)=h[off+y*m+x];
    }
    printf("TILE rank=%d step_s=%.8f projected_rms=%.9g screened=%d E=%.12g\n",s.rank,MPI_Wtime()-start,sqrt(fabs(variance)/sum2),screened,energy);
    return energy;
}
}
