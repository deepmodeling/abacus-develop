#ifndef ABACUS_RIRS_TEST_ORBITALS_H
#define ABACUS_RIRS_TEST_ORBITALS_H
#include "../geometry.h"

namespace
{
using rirs::Point;

struct Radial
{
    double values[6] = {.7,.56,.43,.28,.12,0.};
    double slopes[6] = {0.,-.14,-.23,-.19,-.12,0.};
    double getRcut() const { return 2.5; }
    double getDruniform() const { return .5; }
    int getNruniform() const { return 6; }
    const double* getPsiuniform() const { return values; }
    const double* getDpsiuniform() const { return slopes; }
};

struct Cell
{
    double lat0 = 12.;
    ModuleBase::Matrix3 latvec;
    int nat = 2;
    int iat2it[3] = {0,0,1};
    int iat2ia[3] = {0,1,0};
    struct Species
    {
        int nw = 25;
        Point tau[2] = {{0.,0.,0.},{.125,0.,0.}};
    };
    Species atoms[2];
};
}
#endif
