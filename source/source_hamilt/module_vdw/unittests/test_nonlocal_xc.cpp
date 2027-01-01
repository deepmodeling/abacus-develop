// vdw::add_rvv10 and add_rvv10_stress: the total density and parameters handed to the kernel, the variational
// potential and stress, the hooks in every XC evaluator, and the parameters restored by ScopedType.
#include "test_nonlocal_xc.h"

// The target links PW/XC objects only; the tests own the charge storage.
Charge::Charge() {}
Charge::~Charge() {}
UnitCell::UnitCell() {}
UnitCell::~UnitCell() {}
Magnetism::Magnetism() {}
Magnetism::~Magnetism() {}
SepPot::SepPot() {}
SepPot::~SepPot() {}
Sep_Cell::Sep_Cell() noexcept {}
Sep_Cell::~Sep_Cell() noexcept {}

namespace nonlocal_xc_test
{
TEST_F(NonlocalXCTest, PassesTotalDensityAndParametersToNativeKernel)
{
    // Exercise the adapter independently of the analytic kernel benchmark in test_rvv10_kernel.cpp.
    const std::vector<double> valence = local_grid(serial, valence_density);
    const std::vector<double> core = local_grid(serial, core_density);
    const VxcResult result = rvv10_result(serial, {valence}, core);

    // Form the analytic valence plus core density explicitly, then construct the expected host potential.
    std::vector<double> total(serial.nrxx);
    for (int ir = 0; ir < serial.nrxx; ++ir)
    {
        total[ir] = valence[ir] + core[ir];
    }
    std::vector<std::complex<double>> rhog(serial.npw);
    serial.real2recip(total.data(), rhog.data());
    std::vector<ModuleBase::Vector3<double>> grad(serial.nrxx);
    XC_Functional::grad_rho(rhog.data(), grad.data(), &serial, serial.tpiba);
    std::vector<double> sigma(serial.nrxx);
    std::vector<double> dedn(serial.nrxx);
    std::vector<double> dedsigma(serial.nrxx);
    for (int ir = 0; ir < serial.nrxx; ++ir)
    {
        sigma[ir] = grad[ir].norm2();
    }
    const double energy_ha =
        vdw::rvv10_energy(serial, rvv10_b_rpw86, rvv10_c_rpw86, total, sigma, &dedn, dedsigma, nullptr);
    for (int ir = 0; ir < serial.nrxx; ++ir)
    {
        grad[ir] *= 2.0 * dedsigma[ir];
    }
    std::vector<double> divergence(serial.nrxx);
    XC_Functional::grad_dot(grad.data(), divergence.data(), &serial, serial.tpiba);

    ModuleBase::matrix v(1, serial.nrxx);
    double vtxc = 0.0;
    for (int ir = 0; ir < serial.nrxx; ++ir)
    {
        const double potential = ModuleBase::e2 * (dedn[ir] - divergence[ir]);
        v(0, ir) = potential;
        vtxc += potential * valence[ir];
    }
    const double etxc = ModuleBase::e2 * energy_ha;
    vtxc *= serial.omega / serial.nxyz;
    const VxcResult expected(etxc, vtxc, v);
    expect_same_result(result, expected);

    // Changing the host parameters must be equivalent to passing those values to the kernel.
    const double other_b = 15.7;
    const double other_c = 0.02;
    // a lower bound that shows the energy depends on the parameters
    const double distinct_energy = 1.0e-8;
    XCFunctionalParameters other = rvv10_parameters(true);
    other.rvv10_params = {other_b, other_c};
    const ChargeOnGrid charge(serial, {valence}, core);
    double other_etxc = 0.0;
    double other_vtxc = 0.0;
    ModuleBase::matrix other_v(1, serial.nrxx);
    vdw::add_rvv10(other, charge, other_etxc, other_vtxc, other_v);
    const double other_expected =
        ModuleBase::e2 * vdw::rvv10_energy(serial, other_b, other_c, total, sigma, &dedn, dedsigma, nullptr);
    EXPECT_NEAR(other_etxc, other_expected, rounding_tolerance);
    const double energy_change = std::abs(other_etxc - etxc);
    EXPECT_GT(energy_change, distinct_energy);

    // spin channels share the total density: same energy and vtxc, and each channel gets the potential
    const std::vector<std::vector<double>> collinear = spin_components(valence, 2);
    const VxcResult polarized = rvv10_result(serial, collinear, core);
    EXPECT_NEAR(std::get<0>(polarized), etxc, rounding_tolerance);
    EXPECT_NEAR(std::get<1>(polarized), vtxc, rounding_tolerance);
    for (int ir = 0; ir < serial.nrxx; ++ir)
    {
        EXPECT_NEAR(std::get<2>(polarized)(0, ir), v(0, ir), rounding_tolerance);
        EXPECT_NEAR(std::get<2>(polarized)(1, ir), v(0, ir), rounding_tolerance);
    }

    // four-component layout: rho[0] is the total valence density, and only v(0) gets the potential
    const std::vector<std::vector<double>> magnetized = spin_components(valence, 4);
    const VxcResult noncollinear = rvv10_result(serial, magnetized, core);
    EXPECT_NEAR(std::get<0>(noncollinear), etxc, rounding_tolerance);
    EXPECT_NEAR(std::get<1>(noncollinear), vtxc, rounding_tolerance);
    for (int ir = 0; ir < serial.nrxx; ++ir)
    {
        EXPECT_NEAR(std::get<2>(noncollinear)(0, ir), v(0, ir), rounding_tolerance);
        for (int is = 1; is < 4; ++is)
        {
            EXPECT_EQ(std::get<2>(noncollinear)(is, ir), 0.0);
        }
    }
}

TEST_F(NonlocalXCTest, PotentialIsTheDerivativeOfTheEnergy)
{
    // central difference of the energy along a smooth perturbation: the truncation error is of order step^2
    const double finite_difference_step = 1.0e-5;
    const double finite_difference_tolerance = 2.0e-6;
    const std::vector<double> valence = local_grid(pw, valence_density);
    const std::vector<double> core = local_grid(pw, core_density);
    const std::vector<double> direction = local_grid(pw, perturbation);
    std::vector<double> plus = valence;
    std::vector<double> minus = valence;
    for (int ir = 0; ir < pw.nrxx; ++ir)
    {
        plus[ir] += finite_difference_step * direction[ir];
        minus[ir] -= finite_difference_step * direction[ir];
    }
    const VxcResult reference = rvv10_result(pw, {valence}, core);
    const VxcResult result_plus = rvv10_result(pw, {plus}, core);
    const VxcResult result_minus = rvv10_result(pw, {minus}, core);
    const double energy_difference = std::get<0>(result_plus) - std::get<0>(result_minus);
    const double finite_difference = energy_difference / (2.0 * finite_difference_step);

    double contraction = 0.0;
    for (int ir = 0; ir < pw.nrxx; ++ir)
    {
        contraction += std::get<2>(reference)(0, ir) * direction[ir];
    }
    Parallel_Common::reduce_data(&contraction, 1, pw.pool_world);
    contraction *= pw.omega / pw.nxyz;
    EXPECT_NEAR(finite_difference, contraction, finite_difference_tolerance);
}

TEST_F(NonlocalXCTest, StressIsTheStrainDerivativeOfTheEnergy)
{
    // A strain keeps the grid and every G component of the density, so the stress is the exact derivative
    // of the discrete energy: sigma_ab = -(1/omega) dE/d(eps_ab) at a fixed electron number.
    const double strain_step = 1.0e-4;
    const double strain_tolerance = 1.0e-5;
    // PW_Basis lowers a larger cutoff to the largest G sphere inside the FFT box. The test densities have
    // only first-shell G components, well inside that sphere, so a small strain changes none of them.
    const double largest_sphere_cutoff = 1.0e6;
    ModulePW::PW_Basis box{"cpu", "double"};
    box.initmpi(1, 0, MPI_COMM_SELF);
    const ModuleBase::Matrix3 lattice = oblique_lattice(1.0);
    setup_grid(box, lattice, largest_sphere_cutoff, 9);
    const std::vector<double> density = local_grid(box, valence_density);
    const std::vector<double> no_core(box.nrxx, 0.0);
    const VxcResult reference = rvv10_result(box, {density}, no_core);
    const ModuleBase::matrix extra = rvv10_stress(box, {density}, no_core);
    // the XC diagonal term that ABACUS adds from etxc and vtxc
    const double diagonal = -(std::get<0>(reference) - std::get<1>(reference)) / box.omega;

    const int components[4][2] = {{0, 0}, {2, 2}, {0, 1}, {1, 2}};
    for (const int *ab : components)
    {
        const int a = ab[0];
        const int b = ab[1];
        double energy[2] = {0.0, 0.0};
        for (int side = 0; side < 2; ++side)
        {
            const double h = (side == 0) ? strain_step : -strain_step;
            ModulePW::PW_Basis strained{"cpu", "double"};
            strained.initmpi(1, 0, MPI_COMM_SELF);
            const ModuleBase::Matrix3 strained_cell = strained_lattice(lattice, a, b, h);
            setup_grid(strained, strained_cell, largest_sphere_cutoff, 9);
            // keep the electron number: the density scales with the inverse volume ratio
            const double volume_ratio = strained.omega / box.omega;
            std::vector<double> scaled = density;
            for (double &value : scaled)
            {
                value /= volume_ratio;
            }
            const VxcResult strained_result = rvv10_result(strained, {scaled}, no_core);
            energy[side] = std::get<0>(strained_result);
        }
        const double finite_difference = -(energy[0] - energy[1]) / (2.0 * strain_step * box.omega);
        const double analytic = extra(a, b) + ((a == b) ? diagonal : 0.0);
        const double tolerance = strain_tolerance * std::abs(analytic) + 1.0e-12;
        SCOPED_TRACE(testing::Message() << "component " << a << b);
        EXPECT_NEAR(analytic, finite_difference, tolerance);
    }
}

TEST_F(NonlocalXCTest, VxcAddsRvv10ToEveryFunctionalPath)
{
    // v_xc and v_xc_meta with rVV10 equal the semilocal result plus add_rvv10, for native PBE (final
    // return), noncollinear PBE with gga_grad 0 (collinear-mapped branch) and 2 (NCGGA return), and with
    // Libxc a libxc GGA (v_xc_libxc) in the same layouts and unpolarized, and SCAN (v_xc_meta),
    // unpolarized and noncollinear.
    const std::vector<double> valence = local_grid(pw, valence_density);
    const std::vector<double> core = local_grid(pw, core_density);
    const std::vector<std::vector<double>> collinear = spin_components(valence, 2);
    const std::vector<std::vector<double>> noncollinear = spin_components(valence, 4);
    const ChargeOnGrid polarized(pw, collinear, core);
    const ChargeOnGrid magnetized(pw, noncollinear, core);
    expect_vxc_adds_rvv10("PBE", polarized, 0);
    expect_vxc_adds_rvv10("PBE", magnetized, 2);
    expect_vxc_adds_rvv10("PBE", magnetized, 0);
#ifdef __LIBXC
    expect_vxc_adds_rvv10("GGA_X_RPW86+GGA_C_PBE", polarized, 0);
    expect_vxc_adds_rvv10("GGA_X_RPW86+GGA_C_PBE", magnetized, 0);
    expect_vxc_adds_rvv10("GGA_X_RPW86+GGA_C_PBE", magnetized, 2);
    const std::vector<std::vector<double>> unpolarized(1, valence);
    const ChargeOnGrid single(pw, unpolarized, core);
    expect_vxc_adds_rvv10("GGA_X_RPW86+GGA_C_PBE", single, 0);

    XC_Functional::ScopedType scan("SCAN");
    const std::vector<double> kinetic = local_grid(pw, kinetic_density);
    const std::vector<int> func_id = XC_Functional::get_func_id();
    const double hybrid_alpha = 0.0;
    const double hse_omega = 0.0;
    typedef std::tuple<double, double, ModuleBase::matrix, ModuleBase::matrix> MetaResult;
    for (const int nspin : {1, 4})
    {
        std::vector<std::vector<double>> density = unpolarized;
        std::vector<std::vector<double>> kinetic_components(1, kinetic);
        if (nspin == 4)
        {
            density = noncollinear;
            kinetic_components = spin_components(kinetic, nspin);
        }
        std::vector<double *> kinetic_rows;
        for (std::vector<double> &component : kinetic_components)
        {
            kinetic_rows.push_back(component.data());
        }
        ChargeOnGrid charge(pw, density, core);
        charge.kin_r = kinetic_rows.data();
        VxcResult results[2];
        for (int with_rvv10 = 0; with_rvv10 < 2; ++with_rvv10)
        {
            const bool rvv10 = with_rvv10 == 1;
            RuntimeParameters parameters(rvv10);
            const MetaResult meta = XC_Functional_Libxc::v_xc_meta(
                func_id, pw.nrxx, pw.omega, pw.tpiba, &charge, nspin, hybrid_alpha, hse_omega);
            results[with_rvv10] = VxcResult(std::get<0>(meta), std::get<1>(meta), std::get<2>(meta));
        }
        expect_rvv10_added(results[1], results[0], charge);
    }
#endif
}

TEST_F(NonlocalXCTest, ScopedTypeRestoresTheRvv10Parameters)
{
    const RuntimeParameters outer(true);
    {
        const XC_Functional::ScopedType scoped("pbe");
        XCFunctionalParameters changed = XC_Functional::get_runtime_parameters();
        changed.rvv10_params = {15.7, 0.0};
        XC_Functional::set_runtime_parameters(changed);
    }
    const XCFunctionalParameters restored = XC_Functional::get_runtime_parameters();
    const std::vector<double> expected = {rvv10_b_rpw86, rvv10_c_rpw86};
    EXPECT_EQ(restored.rvv10_params, expected);
}
} // namespace nonlocal_xc_test
