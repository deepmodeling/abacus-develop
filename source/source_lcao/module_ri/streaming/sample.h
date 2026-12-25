#ifndef ABACUS_RIRS_SAMPLE_H
#define ABACUS_RIRS_SAMPLE_H
#include "grid.h"
#include "image_cells.h"
#include "becke_response.h"
#include "source_base/matrix3.h"
#include "source_base/math_ylmreal.h"
#include <cstdio>
#include <string>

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
        for (const typename Basis::value_type::value_type& orbital : basis[l])
        {
            double f = 0,df=0;
            if (r < orbital.getRcut())
            {
                const double h = orbital.getDruniform();
                const int j = r/h;
                const double t = r/h-j;
                const double* const a = orbital.getPsiuniform()+j;
                const double* const d = orbital.getDpsiuniform()+j;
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

// An atom-centred point keeps its Cartesian offset. Its image separation
// changes even when both centres belong to the same atom.
inline void add_image_force(Row& forces, int nat, int a, int b, const Point& separation, const Point& grad)
{
    const size_t nf = size_t(3) * nat;
    for (int i = 0; i < 3; ++i)
    {
        forces[size_t(3)*b+i] += grad[i];
        forces[size_t(3)*a+i] -= grad[i];
        if (forces.size() > size_t(nf))
            for (int j = 0; j < 3; ++j)
                forces[nf+3*i+j] += grad[i] * separation[j];
    }
}

// Complete the real representation of the conjugate Fourier column and
// its gradient with respect to G+q using exactly the same signs.
template<class T>
inline void conjugate_column(T* column,int width)
{
    column[width]=-1.*column[size_t(2)*width];
    column[size_t(3)*width]=column[0];
}

// With fractional centres fixed, q.r stays constant. The Fourier columns
// vary through q -> F^-T q and their inverse square root volume factor.
inline void add_reciprocal_strain(double* strain, const Point& q, const Point& dq, double volume_term)
{
    for (int i = 0; i < 3; ++i)
    {
        for (int j = 0; j < 3; ++j)
            strain[3*i+j] -= 2 * q[i] * dq[j];
        strain[3*i+i] -= volume_term;
    }
}

// Keep the unsymmetrized exchange derivative for directional strain checks.
// The LCAO driver applies the hybrid fraction to the symmetric tensor.
template<class Ex>
void exchange_stress(Ex& ex,double* raw,double scale,int rank)
{
    for (int i=0;i<9;++i) raw[i]*=scale;
    if (!rank)
        std::printf("RIRS_STRESS_RAW_RY_BOHR3,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g\n",
                    raw[0],raw[1],raw[2],raw[3],raw[4],raw[5],raw[6],raw[7],raw[8]);
    ex.stress_exx.create(3,3);
    for (int i=0;i<3;++i)
        for (int j=0;j<3;++j)
            ex.stress_exx(i,j)=0.5*(raw[3*i+j]+raw[3*j+i]);
}

template<class Basis>
Row radial_extent(const Basis& basis)
{
    Row radii;
    for (const typename Basis::value_type& type:basis)
    {
        double radius=0.;
        for (const typename Basis::value_type::value_type& shell:type)
            for (const typename Basis::value_type::value_type::value_type& f:shell)
            {
                const double cutoff=f.getRcut();
                radius=std::max(radius,cutoff);
            }
        radii.push_back(radius);
    }
    return radii;
}

struct Geometry
{
    ModuleBase::Matrix3 lattice;
    Row ao_radius;
    Row aux_radius;
    double grid_radius=0.;
    double tail_width=0.;
    double partition_radius=0.;
    int extent[3]={};
    bool rectangular=false;
    Points centers;
    std::vector<Image> images;
    std::vector<int> ao{0};
    std::vector<int> aux{0};
    std::vector<int> type;
    std::vector<std::string> species;

    template<class Cell, class CV>
    Geometry(const Cell& cell, CV& cv)
    {
        lattice=cell.lat0*cell.latvec;
        rectangular=!(lattice.e12 || lattice.e13 || lattice.e21 || lattice.e23 || lattice.e31 || lattice.e32);
        for (int a=0; a<cell.nat; ++a)
        {
            int t = cell.iat2it[a];
            type.push_back(t);
            const int next_ao=dimension(size_t(ao.back())+cell.atoms[t].nw);
            ao.push_back(next_ao);
            const int next_aux=dimension(size_t(aux.back())+cv.get_index_abfs_size(t));
            aux.push_back(next_aux);
        }
    }

    template<class Cell,class CV,class Basis>
    Geometry(const Cell& cell,CV& cv,const Basis& basis,const Basis& auxiliary,double width)
        : Geometry(cell,cv)
    {
        tail_width=width;
        ao_radius=radial_extent(basis);
        for (int t=0; t<cell.ntype; ++t) species.push_back(cell.atoms[t].label);
        aux_radius=radial_extent(auxiliary);
        grid_radius=*std::max_element(ao_radius.begin(),ao_radius.end());
        const double longest=*std::max_element(aux_radius.begin(),aux_radius.end());
        partition_radius=2*(grid_radius+partition_width);
        const double reach=grid_radius+longest;
        const double radius=std::max(partition_radius,reach);
        const ModuleBase::Matrix3& l=cell.latvec;
        const ModuleBase::Matrix3 dual=lattice.Inverse().Transpose();
        // A pair of wrapped fractional centres may differ by one more period.
        for (int i=0;i<3;++i)
        {
            Point axis;
            axis[i]=1.;
            extent[i]=1+int(radius*(axis*dual).norm());
        }
        for (int x=-extent[0];x<=extent[0];++x)
            for (int y=-extent[1];y<=extent[1];++y)
                for (int z=-extent[2];z<=extent[2];++z)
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
    Points grid(int a, int alpha, int la, int lp, double radius, const Orbitals& orbitals,
                const ImageCells& cells, size_t origin) const
    {
        const Point center = centers[origin];
        Points local;
        std::vector<int> atoms;
        size_t index = 0;
        const double reach=2*radius;
        const std::vector<size_t> neighborhood=cells.within(centers,center,reach);
        for (size_t i:neighborhood)
        {
            if (i==origin) index=local.size();
            local.push_back(centers[i]);
            atoms.push_back(images[i].first);
        }
        Points pool = candidates(center,width(a),alpha,la,lp,radius);
        const int target=dimension(size_t(alpha)*width(a));
        for(size_t density=size_t(2)*alpha;;density*=2)
        {
            int available=0;
            for(const Point& point:pool)
            {
                if(owns_point(local,index,point)) ++available;
                if(available>=target) break;
            }
            if(available>=target) break;
            if(density>128) throw std::runtime_error("insufficient owned points after refinement");
            pool=candidates(center,width(a),density,la,lp,radius);
        }
        return select(local,index,pool,target,[&](Point p, const std::vector<size_t>& cluster) {
            Row x;
            for (size_t i : cluster)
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
        const int rows=dimension(points.size());
        Row values(size_t(rows)*ao.back());
        for (size_t i=0; i<images.size(); ++i)
        {
            int b = images[i].first;
            for (size_t j=0; j<points.size(); ++j)
            {
                Point d = points[j]-centers[i];
                if (d.norm() < cutoff)
                    evaluate(orbitals[type[b]],d,&values[ao[b]*points.size()+j],rows);
            }
        }
        return values;
    }
};
} // namespace rirs
#endif
