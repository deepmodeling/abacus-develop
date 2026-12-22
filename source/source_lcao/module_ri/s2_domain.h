#ifndef S2_DOMAIN_H
#define S2_DOMAIN_H
#include <vector>
namespace s2 {
using Arr=std::vector<double>;
struct Tile {
    int n;
    int grid;
    int m;
    int p;
    int coarse;
    double length;
    Arr samples;
    Arr phase;
    Arr x;
};
Arr kernel(const Tile&,int,int,bool);
void contract(int,int,int,int,int,double*,const double*,const double*,const double*);
}
#endif
