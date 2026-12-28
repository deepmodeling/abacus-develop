//=========================================================
// AUTHOR : Peize Lin
// DATE : 2016-01-24
//=========================================================

#ifndef W_ABACUS_DEVELOP_ABACUS_DEVELOP_SOURCE_MODULE_HAMILT_LCAO_HAMILT_LCAODFT_CENTER2_ORB_ORB11_H
#define W_ABACUS_DEVELOP_ABACUS_DEVELOP_SOURCE_MODULE_HAMILT_LCAO_HAMILT_LCAODFT_CENTER2_ORB_ORB11_H

#include "center2orb.h"
#include "source_base/parallel_shared_memory.h"
#include "source_base/sph_bessel_recursive.h"
#include "source_base/vector3.h"
#include "source_basis/module_ao/orb_atomic_lm.h"
#include "source_basis/module_ao/orb_gaunt_table.h"

#include <cstddef>
#include <map>
#include <memory>
#include <set>
#include <vector>

class Center2_Orb::Orb11
{
  public:
    /// Use the Bessel table spacing for both quadrature and interpolation.
    Orb11(const Numerical_Orbital_Lm& nA_in,
          const Numerical_Orbital_Lm& nB_in,
          const RadialBesselTable& bessel_table,
          const ORB_gaunt_table& MGT_in)
        : nA(nA_in), nB(nB_in), psb_(bessel_table.table), MGT(MGT_in), dr_(bessel_table.dr)
    {
    }

    /// Standalone tables only carry the product dr * dk.
    Orb11(const Numerical_Orbital_Lm& nA_in,
          const Numerical_Orbital_Lm& nB_in,
          const ModuleBase::Sph_Bessel_Recursive::D2* psb,
          const ORB_gaunt_table& MGT_in);

    void init_radial_table();
    void init_radial_table(const std::set<size_t>& radials); // unit: Bohr/MOT.dr

    /// Build full tables in bounded batches, using the same Simpson quadrature.
    static void init_radial_table(const std::vector<Orb11 *> &orbitals, const bool use_gpu);
    /// Build immutable shared tables for freshly constructed orbital objects.
    static void init_radial_table(
        const std::vector<Orb11*>& orbitals,
        const bool use_gpu,
        const Parallel_Common::SharedMemoryContext& sharing);

    double cal_overlap(const ModuleBase::Vector3<double>& RA,
                       const ModuleBase::Vector3<double>& RB, // unit: Bohr
                       const int& mA,
                       const int& mB) const;

    ModuleBase::Vector3<double> cal_grad_overlap( // caoyu add 2021-11-19
        const ModuleBase::Vector3<double>& RA,
        const ModuleBase::Vector3<double>& RB, // unit: Bohr
        const int& mA,
        const int& mB) const;

    /// All magnetic components, ordered as [mA][mB].
    std::vector<double> cal_overlap(const ModuleBase::Vector3<double> &RA, const ModuleBase::Vector3<double> &RB) const;
    std::vector<ModuleBase::Vector3<double>> cal_grad_overlap(
        const ModuleBase::Vector3<double> &RA, const ModuleBase::Vector3<double> &RB) const;

  private:
    friend class SharedRadialTablesTest;

    static void build_radial_tables(const std::vector<Orb11*>& orbitals,
                                    const bool use_gpu,
                                    double* shared_values,
                                    const int rank,
                                    const int size);
    const double* radial_values(const int l, const int rmesh, const bool derivative) const;
    template <typename T> std::vector<T> contract_angular(const std::vector<T> &components) const;

    const Numerical_Orbital_Lm& nA;
    const Numerical_Orbital_Lm& nB;

    const ModuleBase::Sph_Bessel_Recursive::D2* psb_ = nullptr;
    const ORB_gaunt_table& MGT;

    std::map<int, std::vector<double>> Table_r; // unit: Bohr/MOT.dr
    std::map<int, std::vector<double>> Table_dr;

    std::shared_ptr<const Parallel_Common::SharedDoubleBuffer> radial_storage_;
    std::size_t radial_offset_ = 0;

    const double dr_ = radial_step(psb_, nA);
};

// this->Table_r[LAB][ir]

#endif // W_ABACUS_DEVELOP_ABACUS_DEVELOP_SOURCE_MODULE_HAMILT_LCAO_HAMILT_LCAODFT_CENTER2_ORB_ORB11_H
