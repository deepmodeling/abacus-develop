// DMR spinor blocks already contain the real Pauli densities (0,x;y,z).
// Independent spin and orbital masks are needed for a distributed AO layout.
void project_pauli(const HContainer<double>& density, const Site& site, int np,
                   const std::vector<std::vector<PairEntry>>& plan, double* result,
                   std::vector<double>& work)
{
    std::vector<double> component;
    for (size_t i=0; i<plan.size(); ++i)
    {
        if (plan[i].empty()) continue;
        const Neighbor& row=site.neighbors[i];
        const int nr=row.row_spin.size();
        for (int a=0; a<4; ++a)
        {
            work.assign(nr*np,0.0);
            for (const auto& entry:plan[i])
            {
                const Neighbor& col=site.neighbors[entry.col];
                const int nc=col.col_spin.size();
                const double* data=density.get_wrapper() ? density.get_wrapper()+entry.offset
                    : density.find_matrix(row.atom,col.atom,col.cell-row.cell)->get_pointer();
                component.assign(nr*nc,0.0);
                for (int r=0;r<nr;++r)
                    if (row.row_spin[r]==a/2)
                        for (int c=0;c<nc;++c)
                            if (col.col_spin[c]==a%2) component[r*nc+c]=data[r*nc+c];
                multiply('N','N',nr,np,nc,component.data(),nc,col.col.data(),np,1.0,work.data());
            }
            multiply('T','N',np,np,nr,row.row.data(),np,work.data(),np,1.0,result+a*np*np);
        }
    }
}

// H = v0*I + vx*sigma_x + vy*sigma_y + vz*sigma_z, in the grid operator's convention.
void add_spinor_matrix(const Site& site, const double* hcenter, int np,
                       HContainer<std::complex<double>>& h)
{
    std::vector<double> left, block;
    const std::complex<double> coefficients[4][4]={
        {{1,0},{0,0},{0,0},{1,0}},
        {{0,0},{1,0},{1,0},{0,0}},
        {{0,0},{0,-1},{0,1},{0,0}},
        {{1,0},{0,0},{0,0},{-1,0}}
    };
    for (const auto& row:site.neighbors)
    {
        const int nr=row.row_spin.size();
        if (!nr) continue;
        left.resize(nr*np);
        for (int a=0;a<4;++a)
        {
            multiply('N','N',nr,np,np,row.row.data(),np,hcenter+a*np*np,np,0.0,left.data());
            for (const auto& col:site.neighbors)
            {
                const int nc=col.col_spin.size();
                if (!nc) continue;
                auto* target=h.find_matrix(row.atom,col.atom,col.cell-row.cell);
                if (!target) continue;
                block.resize(nr*nc);
                multiply('N','T',nr,nc,np,left.data(),np,col.col.data(),np,0.0,block.data());
                auto* data=target->get_pointer();
                for (int r=0;r<nr;++r)
                    for (int c=0;c<nc;++c)
                        data[r*nc+c]+=coefficients[a][2*row.row_spin[r]+col.col_spin[c]]*block[r*nc+c];
            }
        }
    }
}
