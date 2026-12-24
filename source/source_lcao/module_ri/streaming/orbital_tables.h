#ifndef ABACUS_RIRS_ORBITAL_TABLES_H
#define ABACUS_RIRS_ORBITAL_TABLES_H

#include "radial_shells.h"
#include "sample.h"
#include <map>

namespace rirs
{
template<class Basis, class Aux>
void orbital_tables(const Basis& basis, const Aux* aux, const Geometry& g, const GridPlan& plan,
                    Row& tables, std::vector<size_t>& offsets, std::vector<int>& counts)
{
    const int nat=g.type.size();
    const std::vector<int>& columns=g.ao;
    const std::vector<int>& right=g.aux;
    std::map<int,std::vector<size_t>> samples;
    for(int a=0;a<nat;++a)
    {
        const int t=g.type[a];
        std::vector<size_t>& radial=samples[t];
        size_t shell=0;
        Row desc;
        for(int which=0;which<(aux?2:1);++which)
        {
            const bool auxiliary=which==1;
            const typename Basis::value_type& shells=auxiliary?(*aux)[t]:basis[t];
            int start=auxiliary?right[a]:columns[a];
            for(int l=0;l<int(shells.size());++l)
                for(const typename Basis::value_type::value_type::value_type& f:shells[l])
                {
                    if(shell==radial.size())
                    {
                        radial.push_back(tables.size());
                        for(int i=0;i<f.getNruniform();++i)
                        {
                            double value=f.getPsiuniform()[i];
                            double slope=f.getDpsiuniform()[i];
                            if (auxiliary && (plan.smooth_aux || g.tail_width))
                            {
                                const double gap=f.getRcut()-i*f.getDruniform();
                                if (g.tail_width) taper_auxiliary(gap,g.tail_width,value,slope);
                                else smooth_auxiliary(gap,value,slope);
                            }
                            tables.insert(tables.end(),{value,slope});
                        }
                    }
                    const double column=auxiliary ? -1-start : start;
                    const double index=radial[shell++];
                    desc.insert(desc.end(),{f.getRcut(),f.getDruniform(),double(l),index,column});
                    start+=2*l+1;
                }
        }
        offsets.push_back(tables.size());
        counts.push_back(desc.size()/5);
        tables.insert(tables.end(),desc.begin(),desc.end());
    }
}
}
#endif
