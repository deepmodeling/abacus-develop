// Shared fixtures and helpers of the rVV10 unit tests.
#ifndef TEST_NONLOCAL_XC_H
#define TEST_NONLOCAL_XC_H

#include "source_hamilt/module_vdw/nonlocal_xc.h"
#include "source_hamilt/module_vdw/rvv10_kernel.h"

#include "source_base/constants.h"
#include "source_base/matrix.h"
#include "source_base/matrix3.h"
#include "source_base/parallel_cell.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_device.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_basis/module_pw/pw_basis_big.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/charge.h"
#include "source_hamilt/module_xc/xc_functional.h"
#ifdef __LIBXC
#include "source_hamilt/module_xc/libxc_abacus.h"
#endif

#include "gtest/gtest.h"
#include <cmath>
#include <complex>
#include <tuple>
#include <vector>

namespace nonlocal_xc_test
{
typedef std::tuple<double, double, ModuleBase::matrix> VxcResult;
// rVV10 parameters of the rPW86-PBE pairing
const double rvv10_b_rpw86 = 6.3;
const double rvv10_c_rpw86 = 0.0093;
// Independent evaluations of one density differ by rounding only (FFT layout, order of the sums).
const double rounding_tolerance = 2.0e-12;
const double basis_cutoff = 4.0;

/// A smooth test field; the arguments are the grid coordinates as phases 2 pi i / n.
typedef double (*GridFunction)(const double ax, const double ay, const double az);

inline double valence_density(const double ax, const double ay, const double az)
{
    const double ayz = ay + az;
    return 0.004 + 0.006 * (1.0 + 0.25 * std::sin(ax) + 0.15 * std::cos(ayz));
}

inline double core_density(const double, const double, const double az) { return 0.002 * (1.0 + std::cos(az)); }

#ifdef __LIBXC
inline double kinetic_density(const double, const double ay, const double)
{
    return 0.003 * (1.0 + 0.2 * std::cos(ay));
}
#endif

inline double perturbation(const double ax, const double ay, const double)
{
    const double axy = ax + ay;
    const double ay2 = 2.0 * ay;
    return std::sin(axy) + 0.3 * std::cos(ay2);
}

/// Values of f on the z planes of this process, in the ABACUS layout [ixy * nplane + iz].
inline std::vector<double> local_grid(const ModulePW::PW_Basis &pw, GridFunction f)
{
    std::vector<double> values(pw.nrxx);
    for (int ix = 0; ix < pw.nx; ++ix)
    {
        const double ax = ModuleBase::TWO_PI * ix / pw.nx;
        for (int iy = 0; iy < pw.ny; ++iy)
        {
            const double ay = ModuleBase::TWO_PI * iy / pw.ny;
            for (int iz = 0; iz < pw.nplane; ++iz)
            {
                const int global_z = pw.startz_current + iz;
                const double az = ModuleBase::TWO_PI * global_z / pw.nz;
                values[(ix * pw.ny + iy) * pw.nplane + iz] = f(ax, ay, az);
            }
        }
    }
    return values;
}

/// The valence density as two spin channels (nspin = 2) or as the density and a magnetization (nspin = 4).
inline std::vector<std::vector<double>> spin_components(const std::vector<double> &valence, const int nspin)
{
    std::vector<std::vector<double>> components(nspin, valence);
    for (std::size_t ir = 0; ir < valence.size(); ++ir)
    {
        if (nspin == 2)
        {
            components[0][ir] = 0.7 * valence[ir];
            components[1][ir] = valence[ir] - components[0][ir];
        }
        else
        {
            components[1][ir] = 0.1 * valence[ir];
            components[2][ir] = -0.05 * valence[ir];
            components[3][ir] = 0.2 * valence[ir];
        }
    }
    return components;
}

/// Oblique lattice; z_sign = -1 gives its left-handed mirror image.
inline ModuleBase::Matrix3 oblique_lattice(const double z_sign)
{
    const double c3 = 2.0 * z_sign;
    const double b2 = std::sqrt(0.75);
    return ModuleBase::Matrix3(1.0, 0.0, 0.0, -0.5, b2, 0.0, 0.0, 0.0, c3);
}

/// The lattice after the strain eps_ab = h: every lattice vector gets a_i[a] += h * a_i[b].
inline ModuleBase::Matrix3 strained_lattice(
    const ModuleBase::Matrix3 &lattice,
    const int a,
    const int b,
    const double h)
{
    double m[3][3] = {{lattice.e11, lattice.e12, lattice.e13}, {lattice.e21, lattice.e22, lattice.e23},
        {lattice.e31, lattice.e32, lattice.e33}};
    for (int i = 0; i < 3; ++i)
    {
        m[i][a] += h * m[i][b];
    }
    return ModuleBase::Matrix3(m[0][0], m[0][1], m[0][2], m[1][0], m[1][1], m[1][2], m[2][0], m[2][1], m[2][2]);
}

/// Basis on the 5 x 7 x nz FFT grid of the given cell. With nz = 9 the z planes split 5 + 4 on two processes and
/// 3 + 2 + 2 + 2 on four, so that the plane distribution of the channels and their collective transforms are
/// exercised. Odd ny and nz leave no Nyquist plane on either axis.
inline void setup_grid(
    ModulePW::PW_Basis &basis,
    const ModuleBase::Matrix3 &lattice,
    const double cutoff,
    const int nz)
{
    basis.initgrids(10.0, lattice, 5, 7, nz);
    basis.initparameters(false, cutoff, 1, true);
    basis.setuptransform();
    basis.collect_local_pw();
}

/// XC runtime parameters with rVV10 on or off as given, on with the parameters of the rPW86-PBE pairing.
inline XCFunctionalParameters rvv10_parameters(const bool rvv10)
{
    XCFunctionalParameters parameters = XC_Functional::get_runtime_parameters();
    parameters.rvv10_params.clear();
    if (rvv10)
    {
        parameters.rvv10_params = {rvv10_b_rpw86, rvv10_c_rpw86};
    }
    return parameters;
}

/// Sets the XC runtime parameters for the lifetime of the object, as ESolver_FP does.
class RuntimeParameters
{
  public:
    explicit RuntimeParameters(const bool rvv10)
    {
        saved_ = XC_Functional::get_runtime_parameters();
        const XCFunctionalParameters parameters = rvv10_parameters(rvv10);
        XC_Functional::set_runtime_parameters(parameters);
    }
    ~RuntimeParameters() { XC_Functional::set_runtime_parameters(saved_); }

  private:
    XCFunctionalParameters saved_;
};

/// A Charge on pw that owns its density components, core density and the G-space buffers of gradcorr.
class ChargeOnGrid : public Charge
{
  public:
    ChargeOnGrid(
        ModulePW::PW_Basis &pw, const std::vector<std::vector<double>> &channels, const std::vector<double> &core)
    {
        channels_ = channels;
        core_ = core;
        const std::size_t ncomponents = channels.size();
        const std::vector<std::complex<double>> reciprocal(pw.npw);
        rhog_.assign(ncomponents, reciprocal);
        core_g_ = reciprocal;
        for (std::size_t is = 0; is < ncomponents; ++is)
        {
            rows_.push_back(channels_[is].data());
            rhog_rows_.push_back(rhog_[is].data());
        }
        rhopw = &pw;
        nrxx = pw.nrxx;
        nspin = static_cast<int>(ncomponents);
        rho = rows_.data();
        rhog = rhog_rows_.data();
        rho_core = core_.data();
        rhog_core = core_g_.data();
    }

  private:
    std::vector<std::vector<double>> channels_;
    std::vector<double *> rows_;
    std::vector<double> core_;
    std::vector<std::vector<std::complex<double>>> rhog_;
    std::vector<std::complex<double> *> rhog_rows_;
    std::vector<std::complex<double>> core_g_;
};

/// rVV10 contribution for the given valence channels and core density on pw.
inline VxcResult rvv10_result(
    ModulePW::PW_Basis &pw, const std::vector<std::vector<double>> &channels, const std::vector<double> &core)
{
    const ChargeOnGrid charge(pw, channels, core);
    const XCFunctionalParameters parameters = rvv10_parameters(true);
    double etxc = 0.0;
    double vtxc = 0.0;
    ModuleBase::matrix v(charge.nspin, pw.nrxx);
    vdw::add_rvv10(parameters, charge, etxc, vtxc, v);
    return VxcResult(etxc, vtxc, v);
}

/// rVV10 stress beyond the XC diagonal term for the given density on pw.
inline ModuleBase::matrix rvv10_stress(
    ModulePW::PW_Basis &pw, const std::vector<std::vector<double>> &channels, const std::vector<double> &core)
{
    const ChargeOnGrid charge(pw, channels, core);
    const XCFunctionalParameters parameters = rvv10_parameters(true);
    ModuleBase::matrix sigma(3, 3);
    vdw::add_rvv10_stress(parameters, charge, sigma);
    return sigma;
}

/// The energies, vtxc and the potentials on every point agree to rounding.
inline void expect_same_result(const VxcResult &actual, const VxcResult &expected)
{
    EXPECT_NEAR(std::get<0>(actual), std::get<0>(expected), rounding_tolerance);
    EXPECT_NEAR(std::get<1>(actual), std::get<1>(expected), rounding_tolerance);
    const ModuleBase::matrix &v = std::get<2>(actual);
    const ModuleBase::matrix &w = std::get<2>(expected);
    ASSERT_EQ(v.nr, w.nr);
    ASSERT_EQ(v.nc, w.nc);
    for (int is = 0; is < v.nr; ++is)
    {
        for (int ir = 0; ir < v.nc; ++ir)
        {
            EXPECT_NEAR(v(is, ir), w(is, ir), rounding_tolerance);
        }
    }
}

/// A functional evaluated with rVV10 equals the evaluation without it plus add_rvv10.
inline void expect_rvv10_added(const VxcResult &total, VxcResult semilocal, const Charge &chr)
{
    const XCFunctionalParameters parameters = rvv10_parameters(true);
    double &etxc = std::get<0>(semilocal);
    double &vtxc = std::get<1>(semilocal);
    ModuleBase::matrix &v = std::get<2>(semilocal);
    vdw::add_rvv10(parameters, chr, etxc, vtxc, v);
    expect_same_result(total, semilocal);
}

/// XC_Functional::v_xc for the given functional and density with and without rVV10; a four-component density is
/// evaluated as a magnetized one.
inline void expect_vxc_adds_rvv10(const char *functional, const Charge &chr, const int gga_grad)
{
    XC_Functional::ScopedType scope(functional);
    UnitCell ucell;
    ucell.omega = chr.rhopw->omega;
    ucell.tpiba = chr.rhopw->tpiba;
    ucell.magnet.lsign_ = false;
    const int nrxx = chr.nrxx;
    const int nspin = chr.nspin;
    const bool domag = nspin == 4;
    const bool domag_z = false;
    const double hybrid_alpha = 0.0;
    const double hse_omega = 0.0;
    VxcResult total;
    VxcResult semilocal;
    for (int with_rvv10 = 0; with_rvv10 < 2; ++with_rvv10)
    {
        const bool rvv10 = with_rvv10 == 1;
        RuntimeParameters parameters(rvv10);
        VxcResult &result = rvv10 ? total : semilocal;
        result = XC_Functional::v_xc(nrxx, &chr, &ucell, nspin, domag, domag_z, gga_grad, hybrid_alpha, hse_omega);
    }
    expect_rvv10_added(total, semilocal, chr);
}

/// The result on the distributed grid equals the result on the complete grid, on the planes of this process, for
/// the energy, vtxc, the potential and the stress.
inline void expect_distributed_matches_complete(ModulePW::PW_Basis &distributed, ModulePW::PW_Basis &complete)
{
    const std::vector<double> valence = local_grid(distributed, valence_density);
    const std::vector<double> core = local_grid(distributed, core_density);
    const std::vector<double> valence_complete = local_grid(complete, valence_density);
    const std::vector<double> core_complete = local_grid(complete, core_density);
    const VxcResult result = rvv10_result(distributed, {valence}, core);
    const VxcResult reference = rvv10_result(complete, {valence_complete}, core_complete);
    EXPECT_NEAR(std::get<0>(result), std::get<0>(reference), rounding_tolerance);
    EXPECT_NEAR(std::get<1>(result), std::get<1>(reference), rounding_tolerance);
    for (int ixy = 0; ixy < distributed.nxy; ++ixy)
    {
        for (int iz = 0; iz < distributed.nplane; ++iz)
        {
            const int local = ixy * distributed.nplane + iz;
            const int global = ixy * distributed.nz + distributed.startz_current + iz;
            EXPECT_NEAR(std::get<2>(result)(0, local), std::get<2>(reference)(0, global), rounding_tolerance);
        }
    }
    const ModuleBase::matrix stress = rvv10_stress(distributed, {valence}, core);
    const ModuleBase::matrix stress_complete = rvv10_stress(complete, {valence_complete}, core_complete);
    // a lower bound that shows the compared stress is not trivially zero
    const double nonzero_stress = 1.0e-10;
    const double stress_magnitude = std::abs(stress_complete(0, 0));
    EXPECT_GT(stress_magnitude, nonzero_stress);
    for (int a = 0; a < 3; ++a)
    {
        for (int b = 0; b < 3; ++b)
        {
            EXPECT_NEAR(stress(a, b), stress_complete(a, b), rounding_tolerance);
        }
    }
}

class NonlocalXCTest : public testing::Test
{
  protected:
    void SetUp() override
    {
        // the XC evaluators reduce over POOL_WORLD, which the shared main of the MPI tests leaves unset
        const ModuleBase::CommunicationDomain world = ModuleBase::world_comm_domain();
        const int nproc = world.size();
        const int rank = world.rank();
        POOL_WORLD = world.communicator();
        // The oblique cell catches row/column mistakes in the reciprocal metric of the kernel.
        const ModuleBase::Matrix3 lattice = oblique_lattice(1.0);
        pw.initmpi(nproc, rank, POOL_WORLD);
        serial.initmpi(1, 0, MPI_COMM_SELF);
        setup_grid(pw, lattice, basis_cutoff, 9);
        setup_grid(serial, lattice, basis_cutoff, 9);
    }

    /// grid on an oblique cell, distributed over the processes of the test
    ModulePW::PW_Basis pw{"cpu", "double"};
    /// the same grid, complete on every process
    ModulePW::PW_Basis serial{"cpu", "double"};
};
} // namespace nonlocal_xc_test

#endif // TEST_NONLOCAL_XC_H
