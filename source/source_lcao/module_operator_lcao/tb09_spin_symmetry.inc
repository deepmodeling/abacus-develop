// Active spatial rotation on V4 real harmonics: Y(R*u)=T(R)Y(u).
// A Gauss/product rule exactly integrates the products of two harmonics up to lmax.
struct Tb09SiteOperation
{
    std::vector<int> target;
    std::vector<std::vector<double>> orbital;
    std::array<std::array<double,4>,4> spin{};
};

std::vector<double> projector_rotation(const ElementData& el,const ModuleBase::Matrix3& spatial)
{
    const int lm=*std::max_element(el.l.begin(),el.l.end());
    const int ntheta=std::max(4,lm+2);
    const int nphi=4*ntheta;
    std::vector<double> z(ntheta),w(ntheta),yl,rot;
    ModuleBase::Integral::Gauss_Legendre_grid_and_weight(ntheta,z.data(),w.data());
    const int np=el.nproj;
    std::vector<double> transform(np*np,0.0);
    for (int i=0;i<ntheta;++i)
        for (int j=0;j<nphi;++j)
        {
            const double az=ModuleBase::TWO_PI*j/nphi;
            const double s=std::sqrt(1.-z[i]*z[i]);
            const Vec u(s*std::cos(az),s*std::sin(az),z[i]);
            const Vec v=u*spatial;
            ModuleBase::Ylm::rl_sph_harm(lm,u.x,u.y,u.z,yl);
            ModuleBase::Ylm::rl_sph_harm(lm,v.x,v.y,v.z,rot);
            int start=0;
            for (int l:el.l)
            {
                const int dim=2*l+1;
                for (int m=0;m<dim;++m)
                    for (int n=0;n<dim;++n)
                        transform[(start+m)*np+start+n]+=(w[i]*ModuleBase::TWO_PI/nphi)*rot[l*l+m]*yl[l*l+n];
                start+=dim;
            }
        }
    std::vector<double> unit(np*np);
    multiply('N','T',np,np,np,transform.data(),np,transform.data(),np,0.0,unit.data());
    for (int i=0;i<np;++i)
        for (int j=0;j<np;++j)
            if (std::abs(unit[i*np+j]-double(i==j))>2.e-8)
                throw std::runtime_error("Nonorthogonal real-harmonic symmetry transformation");
    return transform;
}

std::vector<Tb09SiteOperation> tb09_magnetic_operations(const UnitCell& cell,
                                                         const std::vector<ElementData>& elements, int nspin)
{
    const auto& sym=cell.symm;
    const int number=sym.nrotk+(nspin==4 && sym.magnetic_nspin4?sym.nrotk_anti:0);
    if (number<1) throw std::runtime_error("Empty onsite magnetic symmetry group");
    std::vector<Tb09SiteOperation> result;
    for (int g=0;g<number;++g)
    {
        const bool anti=g>=sym.nrotk;
        const auto& frac=anti?sym.gmatrix_anti[g-sym.nrotk]:sym.gmatrix[g];
        auto cart=cell.latvec.Inverse()*frac*cell.latvec;
        // A rounded lattice can pass the space-group tolerance with a small
        // metric defect. Harmonics and axial spins require an orthogonal map.
        const auto gram=cart*cart.Transpose();
        const double defect=std::max({std::abs(gram.e11-1.),std::abs(gram.e22-1.),
            std::abs(gram.e33-1.),std::abs(gram.e12),std::abs(gram.e13),std::abs(gram.e23)});
        if (defect>std::max(1.e-12,10.*sym.epsilon))
            throw std::runtime_error("Lattice rotation exceeds the detected space-group tolerance");
        for (int step=0;step<3;++step) cart=(cart+cart.Inverse().Transpose())*0.5;
        Tb09SiteOperation op;
        op.spin[0][0]=1.;
        if (nspin == 2)
        {
            // The collinear magnetic group preserves the initial signed sublattices.
            // Without SOC, each spin channel is a spatial scalar on that group.
            op.spin[1][1] = 1.;
        }
        else
        {
            const auto axial=ModuleSymmetry::SpinRotation::spin_so3(cart);
            for (int j=0;j<3;++j)
            {
                Vec e; e[j]=1.;
                const Vec direction=(axial*e)*(anti?-1.:1.);
                for (int i=0;i<3;++i) op.spin[i+1][j+1]=direction[i];
            }
        }
        for (int i=0;i<cell.nat;++i)
        {
            const int other=anti?sym.get_rotated_atom_anti(g-sym.nrotk,i):sym.get_rotated_atom(g,i);
            if (other<0 || other>=cell.nat || cell.iat2it[i]!=cell.iat2it[other])
                throw std::runtime_error("Invalid atom map in the onsite magnetic symmetry group");
            op.target.push_back(other);
        }
        for (const auto& el:elements) op.orbital.push_back(projector_rotation(el,cart));
        result.push_back(std::move(op));
    }
    return result;
}

// Use the same orbital and spin representation for densities and potentials.
void symmetrize_site_fields(const std::vector<Tb09SiteOperation>& group, const std::vector<Site>& sites,
                            const std::vector<ElementData>& elements,const std::vector<size_t>& offsets,
                            int nspin, std::vector<double>& field)
{
    if (group.empty()) return;
    std::vector<double> restored(field.size(),0.), left, rotated;
    for (const auto& op:group)
        for (size_t atom=0;atom<sites.size();++atom)
        {
            const int type=sites[atom].type;
            const int np=elements[type].nproj;
            const size_t count=np*np;
            left.resize(count); rotated.resize(count);
            const auto& t=op.orbital[type];
            double* target=restored.data()+offsets[op.target[atom]];
            for (int s=0;s<nspin;++s)
            {
                multiply('N','N',np,np,np,t.data(),np,field.data()+offsets[atom]+s*count,np,0.,left.data());
                multiply('N','T',np,np,np,left.data(),np,t.data(),np,0.,rotated.data());
                for (int d=0;d<nspin;++d)
                {
                    const double factor=op.spin[d][s]/group.size();
                    if (factor==0.) continue;
                    for (size_t k=0;k<count;++k) target[d*count+k]+=factor*rotated[k];
                }
            }
        }
    field.swap(restored);
}
