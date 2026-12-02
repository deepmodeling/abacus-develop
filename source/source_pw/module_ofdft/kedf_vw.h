#ifndef KEDF_vW_H
#define KEDF_vW_H
#include <cmath>
#include <cstdio>
#include <vector>

#include "source_base/global_function.h"
#include "source_base/matrix.h"
#include "source_base/timer.h"
#include "source_basis/module_pw/pw_basis.h"

/**
 * @brief A class which calculates the kinetic energy, potential, and stress with von Weizsäcker (vW) KEDF.
 * See Weizsäcker C F. Zeitschrift für Physik, 1935, 96(7): 431-458.
 * @author sunliang on 2022-06
 */
class KEDF_vW
{
  public:
    KEDF_vW()
    {
        this->stress.create(3, 3);
    }
    ~KEDF_vW()
    {
    }

    void set_para(double dV, double vw_weight);

    double get_energy(double** pphi, ModulePW::PW_Basis* pw_rho, const int nspin);
    double get_energy_density(double** pphi, int is, int ir, ModulePW::PW_Basis* pw_rho);
    void tau_vw(const double* const* pphi, ModulePW::PW_Basis* pw_rho, double* rtau_vw);
    void vw_potential(const double* const* pphi, ModulePW::PW_Basis* pw_rho, ModuleBase::matrix& rpotential);
    void get_stress(const double* const* pphi, ModulePW::PW_Basis* pw_rho);

    double vw_energy = 0.;
    ModuleBase::matrix stress;

  private:
    void laplacian_phi(const std::vector<std::vector<double>>& pphi,
                       std::vector<std::vector<double>>& rLapPhi,
                       ModulePW::PW_Basis* pw_rho);

    double dV_ = 0.;
    double vw_weight_ = 1.;
};
#endif
