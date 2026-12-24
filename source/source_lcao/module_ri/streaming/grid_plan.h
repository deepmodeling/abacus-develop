#ifndef ABACUS_RIRS_GRID_PLAN_H
#define ABACUS_RIRS_GRID_PLAN_H
#include <climits>
#include <chrono>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <cmath>

namespace rirs {
inline double grid_seconds()
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
enum class Partition { legacy, ssf, becke2, becke3 };

struct GridPlan
{
    enum Mapping { cosine, quadratic, m4, mk };
    int nr=256;
    int na=3470;
    int map=0;
    double cut=0.;
    bool pruned=false;
    bool anchored=false;
    bool smooth_aux=false;
    double tail=0.;
    double radial_scale=1.;
    double band_scale=1.;
    double bragg_fraction=1.;
    Partition partition=Partition::legacy;
    explicit GridPlan(const char* spec)
    {
        if (!spec) return;
        char* end=nullptr;
        const long radial=std::strtol(spec,&end,10);
        if (*end!='x' || radial<1 || radial>INT_MAX)
            throw std::invalid_argument("invalid RI-RS radial count");
        const char* angular_start=end+1;
        const long angular=std::strtol(angular_start,&end,10);
        if (angular<1 || angular>INT_MAX)
            throw std::invalid_argument("invalid RI-RS angular count");
        nr=static_cast<int>(radial);
        na=static_cast<int>(angular);
        if (*end==':')
        {
            const char* mapping_start=end+1;
            char* next=nullptr;
            const long mapping=std::strtol(mapping_start,&next,10);
            if (next!=mapping_start)
            {
                if (mapping!=0 && mapping!=1)
                    throw std::invalid_argument("invalid RI-RS grid mapping");
                map=static_cast<int>(mapping);
                end=next;
                if (*end==':')
                {
                    const char* threshold=end+1;
                    cut=std::strtod(threshold,&next);
                    if (next!=threshold) end=next;
                }
            }
        }
        if (!std::isfinite(cut) || cut<0)
            throw std::invalid_argument("expected radial x angular [:mapping:cut][:pruned]");
        const size_t pos=end-spec;
        const std::string input(spec);
        bool radial_set=false;
        bool bands_set=false;
        for (size_t start=pos; start<input.size();)
        {
            const size_t next=input.find(':',start+1);
            const size_t length=next-start;
            const std::string option=input.substr(start,length);
            if (option==":pruned" && !pruned) pruned=true;
            else if (option==":anchored" && !anchored) anchored=true;
            else if (option==":smooth" && !smooth_aux && !tail) smooth_aux=true;
            else if (option==":tail" && !tail && !smooth_aux) tail=4.4;
            else if (option.find(":tail=")==0 && !tail && !smooth_aux)
            {
                tail=factor(option);
                if (tail<=.4) throw std::invalid_argument("screened extent must exceed taper width");
            }
            else if (option.find(":scale=")==0 && !radial_set)
            {
                radial_scale=factor(option);
                radial_set=true;
            }
            else if (option.find(":bands=")==0 && !bands_set)
            {
                band_scale=factor(option);
                bands_set=true;
            }
            else if (option==":equal" && bragg_fraction==1.) bragg_fraction=0.;
            else if (option==":half" && bragg_fraction==1.) bragg_fraction=.5;
            else if (option==":m4" && map==cosine) map=m4;
            else if (option==":mk" && map==cosine) map=mk;
            else if (option==":ssf" && partition==Partition::legacy) partition=Partition::ssf;
            else if (option==":becke2" && partition==Partition::legacy) partition=Partition::becke2;
            else if (option==":becke3" && partition==Partition::legacy) partition=Partition::becke3;
            else throw std::invalid_argument("unknown or conflicting RI-RS grid option " + option);
            start=next;
        }
        if (bragg_fraction!=1. && partition==Partition::legacy)
            throw std::invalid_argument("radius adjustment requires ssf, becke2 or becke3");
        if (radial_set && map<m4)
            throw std::invalid_argument("scale requires m4 or mk");
        if (bands_set && !pruned)
            throw std::invalid_argument("bands requires pruned");
        if (pruned && na!=974 && na!=1202)
            throw std::invalid_argument("pruned RI-RS requires 974 or 1202 angular points");
    }
  private:
    static double factor(const std::string& option)
    {
        const size_t pos=option.find('=')+1;
        const std::string value=option.substr(pos);
        size_t count=0;
        const double number=std::stod(value,&count);
        if (count!=value.size() || !std::isfinite(number) || number<=0.)
            throw std::invalid_argument("expected a positive finite grid scale");
        return number;
    }
};
inline const GridPlan& grid_plan()
{
    static const char* spec=std::getenv("RIRS_QUAD");
    static const GridPlan config(spec);
    return config;
}
}
#endif
