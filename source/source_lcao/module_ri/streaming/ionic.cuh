#ifndef ABACUS_RIRS_IONIC_CUH
#define ABACUS_RIRS_IONIC_CUH
// Differentiate the real harmonics as polynomials of x/r,y/r,z/r.
__global__ void ionic_sample(const double* points,int s,const double* images,
                             const double* tables,const double* phi,const double* psi,double* result,const double* mapping)
{
    int k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=s) return;
    const double* image=images+blockIdx.y*7;
    const double* q=points+4*k;
    double x=q[0]-image[0],y=q[1]-image[1],z=q[2]-image[2];
    double r=sqrt(x*x+y*y+z*z);
    if(r>=image[6] || r<1e-12) return;
    x/=r; y/=r; z/=r;
    int top=int(image[5]);
    double yl[121],dx[121],dy[121],dz[121];
    double re=1,im=0,prev_re=0,prev_im=0;
    for(int m=0;m<=top;++m)
    {
        double a=0,b=1,da=0,db=0,ratio=1;
        for(int j=1;j<=2*m;++j) ratio/=j;
        double rx=-m*(2*m-1)*prev_re,ix=-m*(2*m-1)*prev_im;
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
    const double* tab=tables+int(image[3]);
    double radial=0,gx=0,gy=0,gz=0;
    for(int i=0;i<int(image[4]);++i,tab+=5)
    {
        if(r>=tab[0]) continue;
        double h=tab[1];
        int j=int(r/h),l=int(tab[2]);
        double t=r/h-j;
        const double* p=tables+int(tab[3])+2*j;
        double f=(1-t)*(1-t)*((1+2*t)*p[0]+h*t*p[1])+t*t*((3-2*t)*p[2]+h*(t-1)*p[3]);
        double df=6*t*(1-t)*(p[2]-p[0])/h+(1-t)*(1-3*t)*p[1]+t*(3*t-2)*p[3];
        int offset=int(tab[4]);
        if(mapping && offset>=0)
        {
            offset=int(mapping[offset]);
            if(offset<0) continue;
        }
        const double* bar=offset<0?psi+(-offset-1)*s:phi+offset*s;
        for(int m=0;m<=2*l;++m)
        {
            double weight=bar[k+m*s];
            int lm=l*l+m;
            radial+=df*weight*yl[lm];
            gx+=f*weight*dx[lm]; gy+=f*weight*dy[lm]; gz+=f*weight*dz[lm];
        }
    }
    radial-=(x*gx+y*gy+z*gz)/r;
    atomicAdd(result+3*blockIdx.y,gx/r+x*radial);
    atomicAdd(result+3*blockIdx.y+1,gy/r+y*radial);
    atomicAdd(result+3*blockIdx.y+2,gz/r+z*radial);
}

__global__ void ionic_pairs(double* o,double* back,const double* q,int n,double* dw)
{
    int i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=n) return;
    int j=i+n*blockIdx.y;
    double v=o[j],b=back[j],w=q[4*blockIdx.y+3];
    atomicAdd(dw+blockIdx.y,2*v*v*b);
    o[j]=4*v*b*w;
    back[j]=2*v*v*w;
}
#endif
