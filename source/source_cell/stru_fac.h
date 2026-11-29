#ifndef STRU_FAC_H
#define STRU_FAC_H

#include "source_base/complexmatrix.h"
#include "source_base/parallel_grid.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/unitcell.h"

class Structure_Factor
{

  public:
    Structure_Factor();
    ~Structure_Factor();
    void set(const ModulePW::PW_Basis *rho_basis_in, const int &nbspline_in);

    //! Return the density grid used by PW RT-TDDFT to build independent sampled atomic phases.
    const ModulePW::PW_Basis &phase_grid() const { return *rho_basis; }

    //===============================================
    // Part 4: G vectors in reciprocal FFT box
    //===============================================
  public:
    int nbspline = 0;

    // structure factor (ntype, ngmc)
    ModuleBase::ComplexMatrix strucFac;

    /// @brief Calculate structure factors
    /// @param has_float_data whether the Hamiltonian carries float data, which
    ///        decides if the single-precision eigts copies are built as well
    void setup(
        const UnitCell *Ucell,
        const Parallel_Grid &pgrid,
        const ModulePW::PW_Basis *rho_basis,
        const bool has_float_data);

    /// @brief Update element structure factors on the density grid.
    void cal_sf(const UnitCell &cell, const Parallel_Grid &grid, const ModulePW::PW_Basis &basis);

    /// @brief Update atomic phases used by k-point projectors.
    //! PW RT-TDDFT refreshes endpoint projector phases separately from the density-grid structure factors.
    void cal_phase(const UnitCell &cell, const ModulePW::PW_Basis &basis, bool has_float);

    /// calculate structure factors through Cardinal B-spline interpolation
    void bspline_sf(
        const int,
        const UnitCell *Ucell,
        const Parallel_Grid &pgrid,
        const ModulePW::PW_Basis *rho_basis);

    void bsplinecoef(
        std::complex<double> *b1,
        std::complex<double> *b2,
        std::complex<double> *b3,
        const int nx,
        const int ny,
        const int nz,
        const int norder);

  public:
    // phase of e^{-iG*tau_s}
    ModuleBase::ComplexMatrix eigts1; // dimension: [Ucell->nat, 2*this->ncx + 1]
    ModuleBase::ComplexMatrix eigts2; // dimension: [Ucell->nat, 2*this->ncy + 1]
    ModuleBase::ComplexMatrix eigts3; // dimension: [Ucell->nat, 2*this->ncz + 1]

    template <typename FPTYPE>
    std::complex<FPTYPE> *get_eigts1_data() const;
    template <typename FPTYPE>
    std::complex<FPTYPE> *get_eigts2_data() const;
    template <typename FPTYPE>
    std::complex<FPTYPE> *get_eigts3_data() const;

  public:
    // sf with k points
    std::complex<double> *get_sk(
        const int ik,
        const int it,
        const int ia,
        const ModulePW::PW_Basis_K *wfc_basis) const;
    template <typename FPTYPE, typename Device>

    void get_sk(
        Device *ctx,
        const int ik,
        const ModulePW::PW_Basis_K *wfc_basis,
        std::complex<FPTYPE> *sk) const;

    std::complex<double> *get_skq(
        int ik,
        int it,
        int ia,
        const ModulePW::PW_Basis_K *wfc_basis,
        ModuleBase::Vector3<double> q) const;

  private:
    const UnitCell *ucell = nullptr;
    std::complex<float> *c_eigts1 = nullptr;
    std::complex<float> *c_eigts2 = nullptr;
    std::complex<float> *c_eigts3 = nullptr;

    std::complex<double> *z_eigts1 = nullptr;
    std::complex<double> *z_eigts2 = nullptr;
    std::complex<double> *z_eigts3 = nullptr;

    const ModulePW::PW_Basis *rho_basis = nullptr;
    std::string device = "cpu";
    int phase_size_[3] = {0, 0, 0};
    void sync_phase(bool has_float_data);
};
#endif // STRU_FAC_H
