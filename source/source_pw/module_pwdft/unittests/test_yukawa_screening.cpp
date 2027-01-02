#include "source_base/constants.h"
#include "source_pw/module_pwdft/yukawa_screening.h"

#include <gtest/gtest.h>

TEST(YukawaScreeningTest, EqualSpinDensitiesGiveTotalDensityScreening)
{
    // At total density pi/3 the Thomas-Fermi factor is unity, giving 2/1.6.
    double up[] = {ModuleBase::PI / 6.0};
    double down[] = {ModuleBase::PI / 6.0};
    double* rho[] = {up, down};

    YukawaScreening screening;
    screening.cal_lambda(rho, 1, 2);
    EXPECT_NEAR(screening.get_lambda(), 1.25, 1e-12);
}

TEST(YukawaScreeningTest, NonuniformSpinSplitMatchesPointwiseTotal)
{
    // A small negative spin component must be summed with its partner before clamping.
    double up[] = {0.125, 0.75, -0.001};
    double down[] = {0.375, 0.25, 0.251};
    double* collinear[] = {up, down};
    double charge[] = {0.5, 1.0, 0.25};
    double* unpolarized[] = {charge};

    YukawaScreening reference;
    reference.cal_lambda(unpolarized, 3, 1);
    YukawaScreening screening;
    screening.cal_lambda(collinear, 3, 2);
    EXPECT_NEAR(screening.get_lambda(), reference.get_lambda(), 1e-12);
}

TEST(YukawaScreeningTest, NoncollinearMagnetizationDoesNotChangeScreening)
{
    double charge[] = {0.5, 1.0};
    double mx[] = {0.1, 0.2};
    double my[] = {0.2, -0.1};
    double mz[] = {-0.3, 0.4};
    double* noncollinear[] = {charge, mx, my, mz};
    double* unpolarized[] = {charge};

    YukawaScreening reference;
    reference.cal_lambda(unpolarized, 2, 1);
    YukawaScreening screening;
    screening.cal_lambda(noncollinear, 2, 4);
    EXPECT_NEAR(screening.get_lambda(), reference.get_lambda(), 1e-12);
}
