#ifndef ABACUS_RIRS_GRID_PLAN_H
#define ABACUS_RIRS_GRID_PLAN_H
#include <cstdio>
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
struct GridPlan
{
    int nr=256;
    int na=3470;
    int map=0;
    double cut=0.;
    bool pruned=false;
    explicit GridPlan(const char* spec)
    {
        if (!spec) return;
        int pos=0;
        const int fields=std::sscanf(spec,"%dx%d%n:%d%n:%lf%n",&nr,&na,&pos,&map,&pos,&cut,&pos);
        const std::string suffix=spec+pos;
        pruned=suffix==":pruned";
        if (fields<2 || nr<1 || na<1 || (map!=0 && map!=1) || !std::isfinite(cut)
            || cut<0 || (!suffix.empty() && !pruned))
            throw std::invalid_argument("expected radial x angular [:mapping:cut][:pruned]");
        if (pruned && na!=974 && na!=1202)
            throw std::invalid_argument("pruned RI-RS requires 974 or 1202 angular points");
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
