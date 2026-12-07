// Locally collinear spin TB09 and polarized PW92, with a weak-form PBE subtraction.
// Radial orbitals are real and spin independent. The projected spin density is not.
void add_spin_sphere(const Sphere& sphere, const std::vector<double>& occupation,
                     int np, int nspin, double c, double sign, std::vector<double>& matrix)
{
    using namespace XC_Functional_Libxc;
    if ((nspin!=2 && nspin!=4) || occupation.size()!=size_t(nspin*np*np)
        || matrix.size()!=occupation.size() || !std::isfinite(c))
        throw std::invalid_argument("Inconsistent spin-resolved sphere dimensions");
    Tb09SphereFunctional pbe_x,pbe_c;
    pbe_x.initialize(XC_GGA_X_PBE,"Could not initialize spin PBE exchange",XC_POLARIZED);
    pbe_c.initialize(XC_GGA_C_PBE,"Could not initialize spin PBE correlation",XC_POLARIZED);
    std::vector<double> integral(nspin*np*np,0.0);
    for (size_t first=0;first<sphere.core.size();first+=128)
    {
        const int points=std::min<size_t>(128,sphere.core.size()-first);
        const int plane=points*np;
        std::vector<double> basis(4*plane), projected(4*plane);
        std::vector<double> rho(nspin*points), lapl(nspin*points), tau(nspin*points);
        std::vector<std::vector<Vec>> grad(nspin,std::vector<Vec>(points));
        const double* phi=sphere.phi.data()+first*np;
        const Vec* dphi=sphere.grad.data()+first*np;
        for (int i=0;i<plane;++i)
        {
            basis[i]=phi[i];
            for (int u=0;u<3;++u) basis[(u+1)*plane+i]=dphi[i][u];
        }
        for (int a=0;a<nspin;++a)
        {
            const int feature_rows = 4 * points;
            const double* spin_occupation = occupation.data() + a * np * np;
            BlasConnector::gemm('N', 'T', feature_rows, np, np, 1.0, basis.data(), np, spin_occupation, np,
                                0.0, projected.data(), np);
            const double fraction=nspin==2 ? 0.5 : double(a==0);
            for (int i=0;i<points;++i)
            {
                const int j=nspin*i+a;
                const auto& frozen=sphere.core[first+i];
                rho[j]=fraction*frozen.rho;
                grad[a][i]=frozen.grad*fraction;
                lapl[j]=fraction*frozen.lapl;
                double kinetic=0;
                for (int p=0;p<np;++p)
                {
                    const int k=i*np+p;
                    rho[j]+=phi[k]*projected[k];
                    grad[a][i]+=dphi[k]*(2*projected[k]);
                    lapl[j]+=2*sphere.lapl[(first+i)*np+p]*projected[k];
                    for (int u=0;u<3;++u) kinetic+=0.5*dphi[k][u]*projected[(u+1)*plane+k];
                }
                lapl[j]+=4*kinetic;
                tau[j]=fraction*frozen.tau+kinetic;
            }
        }
        Tb09SpinChannels ch;
        std::vector<ModuleXC::NcggaSpinMapPoint> maps(points);
        std::vector<std::array<Vec,2>> grad_s(points);
        if (nspin==4)
        {
            ch=make_tb09_spin_channels(rho,grad,lapl,tau);
            for (int i=0;i<points;++i)
            {
                const std::array<double,3> m={{rho[4*i+1],rho[4*i+2],rho[4*i+3]}};
                maps[i]=ModuleXC::make_ncgga_spin_map_point(rho[4*i],
                        ModuleXC::make_ncgga_radial_point(m,1e-6));
                for (int s=0;s<2;++s)
                    for (int a=0;a<4;++a) grad_s[i][s]+=grad[a][i]*maps[i].jacobian(s,a);
            }
        }
        else
        {
            ch.rho=rho; ch.lapl=lapl; ch.tau=tau;
            ch.sigma.resize(3*points);
            for (int i=0;i<points;++i)
            {
                grad_s[i]={{grad[0][i],grad[1][i]}};
                ch.sigma[3*i]=grad[0][i].norm2();
                ch.sigma[3*i+1]=grad[0][i]*grad[1][i];
                ch.sigma[3*i+2]=grad[1][i].norm2();
            }
        }
        const auto vtb=v_xc_tb09(2,ch.rho,ch.sigma,ch.lapl,ch.tau,c);
        std::vector<double> vx(2*points),vc(2*points),sx(3*points),sc(3*points);
        xc_gga_vxc(pbe_x.get(),points,ch.rho.data(),ch.sigma.data(),vx.data(),sx.data());
        xc_gga_vxc(pbe_c.get(),points,ch.rho.data(),ch.sigma.data(),vc.data(),sc.data());
        std::vector<double> weighted(plane);
        for (int a=0;a<nspin;++a)
        {
            for (int i=0;i<points;++i)
            {
                double local=nspin==2 ? vtb[2*i+a] :
                    tb09_pauli_potential(vtb[2*i],vtb[2*i+1],ch.direction[i])[a];
                Vec gradient_term;
                for (int s=0;s<2;++s)
                {
                    const double j=nspin==2 ? double(s==a) : maps[i].jacobian(s,a);
                    const int ss=3*i+2*s, ud=3*i+1;
                    const Vec flux=grad_s[i][s]*(2*(sx[ss]+sc[ss]))
                                  +grad_s[i][1-s]*(sx[ud]+sc[ud]);
                    local-=ModuleBase::e2*j*(vx[2*i+s]+vc[2*i+s]);
                    gradient_term-=flux*(ModuleBase::e2*j);
                    if (nspin==4 && a>0 && !maps[i].saturated)
                    {
                        Vec derivative;
                        for (int b=1;b<4;++b)
                            derivative+=grad[b][i]*maps[i].radial.jacobian(a-1,b-1);
                        local-=ModuleBase::e2*(s==0?0.5:-0.5)*(derivative*flux);
                    }
                }
                for (int p=0;p<np;++p)
                {
                    const int k=i*np+p;
                    weighted[k]=sphere.core[first+i].weight*(0.5*local*phi[k]+gradient_term*dphi[k]);
                }
            }
            double* spin_integral = integral.data() + a * np * np;
            BlasConnector::gemm('T', 'N', np, np, points, 1.0, phi, np, weighted.data(), np, 1.0, spin_integral, np);
        }
    }
    for (int a=0;a<nspin;++a)
        for (int p=0;p<np;++p)
            for (int q=0;q<np;++q)
            {
                const int k=a*np*np+p*np+q;
                matrix[k]+=sign*(integral[k]+integral[a*np*np+q*np+p]);
            }
}
