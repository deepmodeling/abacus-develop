#ifndef ABACUS_RIRS_SAMPLE_H
#define ABACUS_RIRS_SAMPLE_H
#include "grid.h"
#include "stream.h"
#include "source_base/math_ylmreal.h"

namespace rirs
{
template<class Basis>
void evaluate(const Basis& basis, Point delta, double* out, int stride,
              Point* gradient=nullptr)
{
    const double r = delta.norm();
    const int nl = basis.size();
    ModuleBase::matrix y(nl*nl,1);
    ModuleBase::matrix dx,dy,dz;
    if (gradient)
    {
        dx.create(nl*nl,1);
        dy.create(nl*nl,1);
        dz.create(nl*nl,1);
        ModuleBase::YlmReal::grad_Ylm_Real(nl*nl,1,&delta,y,dx,dy,dz);
    }
    else ModuleBase::YlmReal::Ylm_Real(nl*nl,1,&delta,y);
    for (int l=0; l<nl; ++l)
        for (const auto& orbital : basis[l])
        {
            double f = 0,df=0;
            if (r < orbital.getRcut())
            {
                const double h = orbital.getDruniform();
                const int j = r/h;
                const double t = r/h-j;
                const auto a = orbital.getPsiuniform()+j;
                const auto d = orbital.getDpsiuniform()+j;
                f = (1-t)*(1-t)*((1+2*t)*a[0]+h*t*d[0])
                    + t*t*((3-2*t)*a[1]+h*(t-1)*d[1]);
                df=6*t*(1-t)*(a[1]-a[0])/h+(1-t)*(1-3*t)*d[0]+t*(3*t-2)*d[1];
            }
            for (int k=0; k<2*l+1; ++k, out+=stride)
            {
                int j=l*l+k;
                if (gradient)
                    *gradient+=(f*Point(dx(j,0),dy(j,0),dz(j,0))
                              + (r>0 ? df*y(j,0)/r : 0.)*delta)*(*out);
                else *out+=f*y(j,0);
            }
        }
}

// The BTO supercells have orthogonal lattice vectors and wrapped positions.
struct Geometry
{
    Points centers;
    std::vector<Image> images;
    std::vector<int> ao{0}, aux{0}, type;

    template<class Cell, class CV>
    Geometry(const Cell& cell, CV& cv, double radius)
    {
        for (int a=0; a<cell.nat; ++a)
        {
            int t = cell.iat2it[a];
            type.push_back(t);
            ao.push_back(ao.back()+cell.atoms[t].nw);
            aux.push_back(aux.back()+cv.get_index_abfs_size(t));
        }
        const auto& l = cell.latvec;
        double side = cell.lat0*std::min({l.e11,l.e22,l.e33});
        if (side<=0 || l.e12 || l.e13 || l.e21 || l.e23 || l.e31 || l.e32)
            throw std::invalid_argument("RI-RS requires diagonal BTO lattice");
        const int n = 1+int(radius/side);
        for (int x=-n; x<=n; ++x)
            for (int y=-n; y<=n; ++y)
                for (int z=-n; z<=n; ++z)
                    for (int b=0; b<cell.nat; ++b)
                    {
                        images.push_back({b,{x,y,z}});
                        centers.push_back(cell.lat0*(cell.atoms[type[b]].tau[cell.iat2ia[b]]
                            + Point(x,y,z)*l));
                    }
    }

    int width(int a) const { return ao[a+1]-ao[a]; }
    int naux(int a) const { return aux[a+1]-aux[a]; }

    template<class Orbitals>
    Points grid(int a, int alpha, int la, int lp, double radius, const Orbitals& orbitals) const
    {
        auto origin = std::find(images.begin(),images.end(),Image{a,{0,0,0}})-images.begin();
        const Point center = centers[origin];
        Points local;
        std::vector<int> atoms;
        size_t index = 0;
        for (size_t i=0; i<images.size(); ++i)
            if ((centers[i]-center).norm() <= 2*radius)
            {
                if (i == size_t(origin)) index = local.size();
                local.push_back(centers[i]);
                atoms.push_back(images[i].first);
            }
        auto pool = candidates(center,width(a),alpha,la,lp,radius);
        for(int density=2*alpha;;density*=2)
        {
            int available=0;
            for(const Point& point:pool)
            {
                if(owns_point(local,index,point)) ++available;
                if(available>=alpha*width(a)) break;
            }
            if(available>=alpha*width(a)) break;
            if(density>128) throw std::runtime_error("insufficient owned points after refinement");
            pool=candidates(center,width(a),density,la,lp,radius);
        }
        return select(local,index,pool,alpha*width(a),[&](Point p, const auto& cluster) {
            Row x;
            for (int i : cluster)
            {
                int b = atoms[i];
                size_t start = x.size();
                x.resize(start+width(b));
                evaluate(orbitals[type[b]],p-local[i],x.data()+start,1);
            }
            return x;
        });
    }

    template<class Orbitals>
    Row samples(const Points& points, double cutoff, const Orbitals& orbitals) const
    {
        Row values(points.size()*ao.back());
        for (size_t i=0; i<images.size(); ++i)
        {
            int b = images[i].first;
            for (size_t j=0; j<points.size(); ++j)
            {
                Point d = points[j]-centers[i];
                if (d.norm() < cutoff)
                    evaluate(orbitals[type[b]],d,&values[ao[b]*points.size()+j],points.size());
            }
        }
        return values;
    }
};
} // namespace rirs
#endif
