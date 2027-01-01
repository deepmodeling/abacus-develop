#ifndef ABACUS_RIRS_TEST_ORBITALS_H
#define ABACUS_RIRS_TEST_ORBITALS_H
#include "../geometry.h"

namespace
{
using rirs::Vec3d;

struct TestRadialNao
{
    double psi[6] = {.7,.56,.43,.28,.12,0.};
    double dpsi_dr[6] = {0.,-.14,-.23,-.19,-.12,0.};
    double getRcut() const { return 2.5; }
    double getDruniform() const { return .5; }
    int getNruniform() const { return 6; }
    const double* getPsiuniform() const { return psi; }
    const double* getDpsiuniform() const { return dpsi_dr; }
};

struct TestCell
{
    double lat0 = 12.;
    ModuleBase::Matrix3 latvec;
    int nat = 2;
    int iat2it[3] = {0,0,1};
    int iat2ia[3] = {0,1,0};
    struct TestSpecies
    {
        int nw = 25;
        Vec3d tau[2] = {{0.,0.,0.},{.125,0.,0.}};
    };
    TestSpecies atoms[2];
};
}
#endif
