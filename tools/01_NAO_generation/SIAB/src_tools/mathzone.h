#ifndef MATHZONE_H
#define MATHZONE_H

#include <cassert>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

using namespace std;

class Mathzone
{
  public:
    Mathzone();
    ~Mathzone();

    static void Spherical_Bessel(
        const int &msh,
        const double *r,
        const double &q,
        const int &l,
        double *jl
    );
    static void Spherical_Bessel_Roots(
        const int &num,
        const int &l,
        const double &epsilon,
        double *eigenvalue,
        const double &rcut);
    static void Pointwise_Product(
        const size_t mesh,
        const double *func1,
        const double *func2,
        double *mul_func);
    static void Simpson_Integral(
        const int mesh,
        const double *func,
        const double *rab,
        double &asum);
    static double Boltzmann_dist(const double &value, const double &t);
    static double PI;
};

#endif
