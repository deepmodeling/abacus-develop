#ifndef ABACUS_RIRS_GRID_PLAN_H
#define ABACUS_RIRS_GRID_PLAN_H
#include <cstdio>
#include <chrono>
#include <cstdlib>
#include <stdexcept>

namespace rirs {
inline double grid_seconds()
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
struct GridPlan
{
    int nr=256;
    int na=3470;
    int map=0;
    double cut=0.;
    GridPlan()
    {
        if(const char* spec=std::getenv("RIRS_QUAD"))
            if(std::sscanf(spec,"%dx%d:%d:%lf",&nr,&na,&map,&cut)<2 || nr<1 || na<1 || (map!=0 && map!=1) || cut<0)
                throw std::invalid_argument("expected radial x angular [:mapping:cut]");
    }
};
inline const GridPlan& grid_plan() { static const GridPlan config; return config; }
}
#endif
