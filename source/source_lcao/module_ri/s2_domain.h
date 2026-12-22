#ifndef S2_DOMAIN_H
#define S2_DOMAIN_H
#include <vector>
namespace s2 {
using Arr=std::vector<double>;
struct Tile {
    double reciprocal[9];
    int grid;
    int m;
    int p;
    int coarse;
    double volume;
    Arr samples;
    Arr x;
    Arr dx;
    Arr df;
    Arr local;
    Arr pairs;
    std::vector<std::vector<int>> ids;
};
struct Pullback {
    Arr x;
    Arr grid;
    Arr forces;
    Arr stress;
    Arr spectrum;
};
struct Panel {
    int center;
    std::vector<int> rows;
    Arr values;
};
std::vector<Panel> localized(const Tile&);
double accumulate(const Tile&,const Arr&,const std::vector<Panel>&,Pullback*);
void project(const Tile&,const std::vector<Panel>&,const Arr&,Arr&);
Arr kernel(const Tile&);
void contract(int,int,int,int,int,double*,const double*,const double*,const double*);
}
#endif
