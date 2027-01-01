#ifndef DFPT_TEST_TOOL_H
#define DFPT_TEST_TOOL_H

#include "source_base/matrix3.h"
#include "source_base/vector3.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/stru_fac.h"
#include "source_cell/unitcell.h"
#include "source_pw/module_dfpt/dfpt_pw.h"
#include "source_pw/module_dfpt/dfpt_symm.h"
#include "source_pw/module_dfpt/dfpt_xc_response.h"

#include "gtest/gtest.h"

#include <complex>
#include <string>
#include <vector>

namespace ModuleCell
{
class QList;
}

namespace ModuleDFPT
{
// A finite plane-wave well with a nonconstant occupied eigenstate. All
// response operators and iterations are production implementations; only
// the input potential and ionic charge are prescribed rather than SCF-built.
class DFPTResponseTest : public ::testing::Test
{
  protected:
    UnitCell cell_;
    ModulePW::PW_Basis rho_;
    ModulePW::PW_Basis_K wfc_;
    Structure_Factor structure_;
    XC_First_Order xc_kernel_;
    DFPT_PW driver_;
    std::string scratch_;
    std::string qfile_;
    psi::Psi<std::complex<double>> states_;
    ModuleBase::matrix weights_;
    ModuleBase::matrix energies_;
    int previous_symmetry_ = 0;

    void SetUp() override;
    void TearDown() override;
    DFPT_PW::Impl &impl();
    DFPT_PW_Data &data();
    void prepare_joint_response();
    DFPT_PW::ResponseResult run_finite_q();
    DFPT_PW::ResponseResult run_gamma_disp();
    DFPT_PW::ResponseResult run_gamma_field();
    void expect_failure(const DFPT_PW::ResponseResult &result, const std::string &reason);
    void set_q_complete(int iq);
    void seed_q_results();
};
} // namespace ModuleDFPT

namespace dfpt_test
{
// Single k and q. Sample each ground-state band followed by its k+q response.
psi::Psi<std::complex<double>> sample_states(
    const ModulePW::PW_Basis_K &pw_wfc,
    int npw_kq,
    int nbands,
    ModuleDFPT::DFPT_PW_Data &response,
    unsigned seed);

// Direct fractional operations of the primitive FCC lattice, without a basis.
std::vector<ModuleBase::Matrix3> fcc_gmatrices();

// Sixfold rotation about c in fractional row coordinates, gamma = 120 degrees.
ModuleBase::Matrix3 hex_c6();
ModuleBase::Matrix3 hex_lattice(double c_over_a);

// Fractional coordinates in lexicographic order, with kz varying fastest.
std::vector<ModuleBase::Vector3<double>> gamma_mesh(int nx, int ny, int nz);

// Primitive diamond cell with unit cubic lattice constant.
struct Diamond
{
    const ModuleBase::Matrix3 lattice{0, 0.5, 0.5, 0.5, 0, 0.5, 0.5, 0.5, 0};
    const std::vector<ModuleBase::Vector3<double>> positions = {{0, 0, 0}, {0.25, 0.25, 0.25}};

    std::vector<ModuleDFPT::ModeOpImage> mode_images() const;
};

// shared test-world conventions (the fixture values every test agrees on)
constexpr double lat0 = 1.8897261254578281; // bohr
constexpr double ecutwfc = 2.5;             // Ry
// rho cutoff inflated to 9x ecutwfc so every Delta = G''-G' of the
// convolution lies inside the rho ball and nothing aliases
constexpr double rho_mult = 9.0;
constexpr double cubic_edge = 10.0; // cubic cell edge in lat0 units

// Build the cubic single-atom cell (latvec / G / GT / tpiba / omega and
// the iat2it / iat2ia wiring; the atom itself is Coulomb flavor until a
// make_*_atom call replaces it).
void setup_cell(UnitCell &ucell, ModuleBase::Matrix3 &latvec);

// Rebuild the cubic density grid at fixed physical size with a chosen lattice unit.
// The long-wave tests place the ion at the origin, so tau needs no rescaling.
inline void set_cubic_rho(
    UnitCell &ucell,
    ModulePW::PW_Basis &pw_rho,
    double edge_bohr,
    double lat0_bohr)
{
    const ModuleBase::Matrix3 identity;
    const double cutoff_ry = 4.0;
    const bool gamma_only = false;
    const int fft_mode = 0;
    ucell.lat0 = lat0_bohr;
    ucell.latvec = identity * (edge_bohr / lat0_bohr);
    pw_rho.initgrids(lat0_bohr, ucell.latvec, cutoff_ry);
    pw_rho.initparameters(gamma_only, cutoff_ry);
    pw_rho.fft_bundle.initfftmode(fft_mode);
    pw_rho.setuptransform();
    pw_rho.collect_local_pw();
    ucell.G = pw_rho.G;
    ucell.GT = pw_rho.GT;
    ucell.tpiba = pw_rho.tpiba;
    ucell.tpiba2 = pw_rho.tpiba2;
    ucell.omega = pw_rho.omega;
}

// Reconfigure the cell's single atom as a bare Coulomb Z=4 atom at tau.
void make_coulomb_atom(UnitCell &ucell);

// Reconfigure the cell's single atom as a norm-conserving pseudo atom
// (analytic Bessel projectors, no nlcc).
void make_nc_atom(UnitCell &ucell);

// Add d and two coupled f channels for value, gradient and displacement checks.
void make_spdf_atom(UnitCell &ucell);

// Reconfigure the cell as a two-atom Z=4/Z=2 crystal breaking all
// symmetry (masses 12/4), the second atom at the anti-blind-spot tau
// (0.25, 0.31, 0.17).
void make_two_atom_cell(UnitCell &ucell);

// Extend the two-atom cell with a nonlinear core correction on the
// second species: a Gaussian rho_atc of total charge 0.24 e at the
// non-origin tau (0.25, 0.31, 0.17).
void make_nlcc_two_atom_cell(UnitCell &ucell);

// Assemble the shared rho/wfc bases for a (k, q) pair and bind the q
// list and the data object: the rho basis at rho_mult * ecutwfc, the
// wfc basis on the rho FFT box with the k list, the q list holding the
// single q, and q_cart = q_frac * ucell.G. Convention: k defaults to -q
// so the k+q ball stays inside the ground-state G list.
void setup_bases(
    ModulePW::PW_Basis &pw_rho,
    ModulePW::PW_Basis_K &pw_wfc,
    ModuleCell::QList &qlist,
    ModuleDFPT::DFPT_PW_Data &data,
    const UnitCell &ucell,
    const ModuleBase::Vector3<double> &k_d,
    const ModuleBase::Vector3<double> &q_d,
    int nbands,
    ModuleBase::Vector3<double> &q_cart);

// Analytic Coulomb local potential (Ry) at g2_bohr (bohr^-2) for valence
// zv in cell volume omega, mirroring
// vl_pw.cpp::vloc_coulomb independently of DFPT_Pert::vloc_at_g.
double vloc_coulomb(double zv, double omega, double g2_bohr);

// Analytic dVloc/dtau_alpha coefficient at displacement vector w
// (1/lat0): dV/dtau = -i (w)_alpha tpiba Vloc exp(-i 2pi w.tau) with the
// GS structure-factor phase convention.
std::complex<double> analytic_dvloc(
    const UnitCell &ucell,
    const ModuleBase::Vector3<double> &tau,
    int dir,
    const ModuleBase::Vector3<double> &w);

// Integer FFT triple key (ix, iy, iz) on the cubic cell.
long long fkey(int ix, int iy, int iz);
// Key of g on the cubic cell (gcar * a is integral).
long long gkey(const ModuleBase::Vector3<double> &g, double a);

} // namespace dfpt_test

#endif // DFPT_TEST_TOOL_H
