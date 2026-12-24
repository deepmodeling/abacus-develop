#ifndef ABACUS_RIRS_ORBITAL_GRADIENT_CUH
#define ABACUS_RIRS_ORBITAL_GRADIENT_CUH

#include "sampling_grid.h"

// Differentiate the real harmonics as polynomials of x/r,y/r,z/r.
template<bool sample, bool point>
__global__ void ionic_sample(const double* points,int s,const double* images,
                             const double* tables,const double* phi,const double* psi,double* result,
                             const double* mapping,int groups,size_t width,int count)
{
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    const unsigned int site=sample_column();
    if(k>=s || site>=count) return;
    const double* image=images+size_t(site)*(point?8:7);
    const double* q=points+size_t(point?7:4)*k;
    double x=q[0]-image[0];
    double y=q[1]-image[1];
    double z=q[2]-image[2];
    double r=sqrt(x*x+y*y+z*z);
    if(r>=image[6] || (point ? !r : r<1e-12)) return;
    x/=r; y/=r; z/=r;
    int top=int(image[5]);
    double yl[121];
    double dx[121];
    double dy[121];
    double dz[121];
    double re=1;
    double im=0;
    double prev_re=0;
    double prev_im=0;
    for(int m=0;m<=top;++m)
    {
        double a=0;
        double b=1;
        double da=0;
        double db=0;
        double ratio=1;
        for(int j=1;j<=2*m;++j) ratio/=j;
        double rx=-m*(2*m-1)*prev_re;
        double ix=-m*(2*m-1)*prev_im;
        for(int l=m;l<=top;++l)
        {
            int lm=l*l+(m?2*m-1:0);
            double c=sqrt((2*l+1)*(m?2.:1.)*ratio/(4*M_PI));
            yl[lm]=c*b*re;
            dx[lm]=c*b*rx; dy[lm]=-c*b*ix; dz[lm]=c*db*re;
            if(m)
            {
                yl[lm+1]=c*b*im;
                dx[lm+1]=c*b*ix; dy[lm+1]=c*b*rx; dz[lm+1]=c*db*im;
            }
            double next=((2*l+1)*z*b-(l+m)*a)/(l+1-m);
            double dn=((2*l+1)*(b+z*db)-(l+m)*da)/(l+1-m);
            a=b; b=next; da=db; db=dn;
            ratio*=double(l+1-m)/(l+1+m);
        }
        prev_re=re; prev_im=im;
        re=-(2*m+1)*(x*prev_re-y*prev_im);
        im=-(2*m+1)*(y*prev_re+x*prev_im);
    }
    // Match grad_Ylm_Real at the origin, including the nonzero s orbital.
    if (point && r<1.e-9)
    {
        for (int j=0; j<(top+1)*(top+1); ++j)
        {
            if (j) yl[j]=0.;
            dx[j]=0.;
            dy[j]=0.;
            dz[j]=0.;
        }
    }
    const double* tab=tables+size_t(image[3]);
    double radial=0;
    double gx=0;
    double gy=0;
    double gz=0;
    for(int i=0;i<int(image[4]);++i,tab+=5)
    {
        if(r>=tab[0]) continue;
        double h=tab[1];
        int j=int(r/h);
        int l=int(tab[2]);
        double t=r/h-j;
        const double* p=tables+size_t(tab[3])+size_t(2)*j;
        double f=(1-t)*(1-t)*((1+2*t)*p[0]+h*t*p[1])+t*t*((3-2*t)*p[2]+h*(t-1)*p[3]);
        double df=6*t*(1-t)*(p[2]-p[0])/h+(1-t)*(1-3*t)*p[1]+t*(3*t-2)*p[3];
        int offset=int(tab[4]);
        if(mapping && offset>=0)
        {
            offset=int(mapping[offset]);
            if(offset<0) continue;
        }
        const int first=offset<0 ? -offset-1 : offset;
        for(int m=0;m<=2*l;++m)
        {
            int lm=l*l+m;
            const size_t index=k+size_t(first+m)*s;
            if(sample)
            {
                const double dot=x*dx[lm]+y*dy[lm]+z*dz[lm];
                const double component=df*yl[lm]-f*dot/r;
                atomicAdd(result+index,x*component+f*dx[lm]/r);
                atomicAdd(result+index+width,y*component+f*dy[lm]/r);
                atomicAdd(result+index+2*width,z*component+f*dz[lm]/r);
                continue;
            }
            const double weight=offset<0 ? psi[index] : phi[index];
            radial+=df*weight*yl[lm];
            gx+=f*weight*dx[lm]; gy+=f*weight*dy[lm]; gz+=f*weight*dz[lm];
        }
    }
    if(sample) return;
    radial-=(x*gx+y*gy+z*gz)/r;
    if (point)
    {
        const int a=int(q[3]);
        const int b=int(image[7]);
        const double grad[3]={gx/r+x*radial,gy/r+y*radial,gz/r+z*radial};
        for (int i=0;i<3;++i)
        {
            if (!grad[i]) continue;
            if (a!=b)
            {
                atomicAdd(result+3*b+i,grad[i]);
                atomicAdd(result+3*a+i,-grad[i]);
            }
            if (groups)
                for (int j=0;j<3;++j)
                {
                    const double moment=grad[i]*(image[j]-q[4+j]);
                    atomicAdd(result+groups+3*i+j,moment);
                }
        }
        return;
    }
    const size_t column=3*(size_t(site)*groups+k/width);
    atomicAdd(result+column,gx/r+x*radial);
    atomicAdd(result+column+1,gy/r+y*radial);
    atomicAdd(result+column+2,gz/r+z*radial);
}


// Point records extend xyz with their owner and its unshifted center.
// Image records extend the radial descriptor with the image's atom.
extern "C" void point_response(int rows, int count, int stress_offset, const double* q,
                               const double* images, const double* tables, const double* bars, double* forces)
{
    const size_t blocks=(size_t(rows)+127)/128;
    const dim3 grid=sampling_grid(blocks,count);
    ionic_sample<false,true><<<grid,128>>>(q,rows,images,tables,bars,nullptr,forces,nullptr,stress_offset,0,count);
    sampling_check("RI-RS sampling point response");
}
#endif
