#include "source_lcao/module_rt/td_moving_gauge.h"
#include "source_lcao/module_rt/td_overlap_grad.h"

#include "source_base/constants.h"
#include "source_base/parallel_cell.h"
#include "source_base/sph_bessel_tf.h"
#include "source_base/ylm.h"
#include "source_hamilt/module_hcontainer/unittests/tmp_mocks.h"
#include "source_io/module_parameter/input_parameter.h"

#include <gtest/gtest.h>

namespace
{
using Complex = std::complex<double>;
using Vector = ModuleBase::Vector3<double>;

TEST(MovingGauge, SelectsPropagationAndForce)
{
    Input_para inp;
    module_rt::TD_OverlapGrad dsr;
    EXPECT_EQ(module_rt::TD_MovingGauge::create(inp, dsr, false), nullptr);

    inp.td_moving_gauge = 2;
    inp.cal_force = false;
    const std::unique_ptr<module_rt::TD_MovingGauge> gauge = module_rt::TD_MovingGauge::create(inp, dsr, false);
    ASSERT_NE(gauge, nullptr);
    EXPECT_FALSE(gauge->includes_force());
}

TEST(MovingGauge, FixedIonsSkipConnectionAndForce)
{
    Input_para inp;
    inp.mdp.md_nstep = 1;
    inp.estep_per_md = 4;
    inp.propagator = 3;
    inp.cal_force = true;
    module_rt::TD_OverlapGrad dsr;
    for (const int mode : {1, 2})
    {
        inp.td_moving_gauge = mode;
        EXPECT_EQ(module_rt::TD_MovingGauge::create(inp, dsr, false), nullptr);
    }

    inp.mdp.md_nstep = 2;
    const std::unique_ptr<module_rt::TD_MovingGauge> gauge = module_rt::TD_MovingGauge::create(inp, dsr, false);
    ASSERT_NE(gauge, nullptr);
    EXPECT_TRUE(gauge->includes_force());
}

TEST(MovingGauge, TwoCentreForceAndHybridPhase)
{
    ModuleBase::Ylm::set_coefficients();
    const std::string file = "carbon.orb";
    ModuleBase::SphericalBesselTransformer sbt;
    RadialCollection orbitals;
    orbitals.build(1, &file, 'o');
    orbitals.set_transformer(sbt);
    const double rmax = 2 * orbitals.rcut_max();
    const int nr = static_cast<int>(rmax / 0.01) + 1;
    orbitals.set_uniform_grid(true, nr, rmax, 'i', true);
    TwoCenterIntegrator integrator;
    integrator.tabulate(orbitals, orbitals, 'S', nr, rmax);

    // One s orbital on each centre and unequal velocities distinguish bra and ket.
    Atom atoms[1];
    UnitCell cell;
    cell.nat = 2;
    cell.ntype = 1;
    cell.namax = 2;
    cell.atoms = atoms;
    atoms[0].na = 2;
    atoms[0].tau = {Vector(), Vector(1.5, 0, 0)};
    cell.lat0 = 1;
    cell.a1 = Vector(3, 0, 0);
    cell.set_iat2itia();
    const ModuleBase::Element_Basis_Index::Range range = {{{1, 1}}};
    const BasisFlattenedIndexing basis(ModuleBase::Element_Basis_Index::construct_index(range), {0, 0}, 1);
    const ModuleBase::CommunicationDomain world = ModuleBase::world_comm_domain();
    Parallel_Blkcyclic layout;
    ASSERT_EQ(layout.init(2, 2, 1, world.communicator(), false), 0);
    hamilt::HContainer<double> sr(basis, layout, nullptr);
    sr.insert_pair(0, 1);
    sr.insert_pair(1, 0);

    // Hybrid overlap forces also need ket gradients without moving-basis
    // propagation. This path must not read velocities or require a Hessian.
    module_rt::TD_OverlapGrad dsr;
    dsr.build(sr, cell, basis, layout, integrator, nullptr);
    double reference_gradient[3];
    integrator.calculate(0, 0, 0, 0, 0, 0, 0, 0, atoms[0].tau[1], nullptr, reference_gradient);
    EXPECT_GT(std::abs(reference_gradient[0]), 1e-6);
    for (int dir = 0; dir < 3; ++dir)
    {
        const hamilt::HContainer<double> &gradient = dsr.gradient(dir);
        ASSERT_EQ(gradient.size_atom_pairs(), sr.size_atom_pairs());
        for (int iap = 0; iap < gradient.size_atom_pairs(); ++iap)
        {
            const hamilt::AtomPair<double> &pair = gradient.get_atom_pair(iap);
            const int sign = pair.get_atom_j() - pair.get_atom_i();
            EXPECT_NEAR(pair.get_pointer(0)[0], sign * reference_gradient[dir], 1e-12);
        }
    }

    // A block size of one splits spinor components across a 2x2 process grid.
    // Only same-spin entries may receive the spatial gradient.
    const BasisFlattenedIndexing spinor(ModuleBase::Element_Basis_Index::construct_index(range), {0, 0}, 2);
    Parallel_Blkcyclic spin_layout;
    ASSERT_EQ(spin_layout.init(4, 4, 1, world.communicator(), false), 0);
    hamilt::HContainer<Complex> spin_sr(spinor, spin_layout, nullptr);
    spin_sr.insert_pair(0, 1);
    dsr.build(spin_sr, cell, spinor, spin_layout, integrator, nullptr);
    const hamilt::HContainer<double> &spin_gradient = dsr.gradient(0);
    ASSERT_EQ(spin_gradient.size_atom_pairs(), 1);
    const double *block = spin_gradient.get_atom_pair(0).get_pointer(0);
    int entry = 0;
    for (int row = 0; row < 2; ++row)
    {
        for (int col = 0; col < 2; ++col)
        {
            if (spin_layout.irloc(row) >= 0 && spin_layout.icloc(2 + col) >= 0)
            {
                const double expected_value = row == col ? reference_gradient[0] : 0.0;
                EXPECT_NEAR(block[entry], expected_value, 1e-12);
                ++entry;
            }
        }
    }

    atoms[0].vel = {Vector(0.7, 0, 0), Vector(-0.3, 0, 0)};
    Input_para inp;
    inp.td_moving_gauge = 2;
    inp.cal_force = true;
    const std::unique_ptr<module_rt::TD_MovingGauge> gauge = module_rt::TD_MovingGauge::create(inp, dsr, false);
    ASSERT_NE(gauge, nullptr);
    EXPECT_TRUE(gauge->includes_force());
    module_rt::TD_OverlapGrad::Components *output = gauge->prepare(basis, layout);
    ASSERT_NE(output, nullptr);
    dsr.build(sr, cell, basis, layout, integrator, output);

    // S has unit diagonal and off-diagonal s. In AO order P(0,1) = -i*eta.
    const double s = 0.25;
    const double eta = 0.4;
    std::vector<Complex> overlap(layout.size());
    std::vector<Complex> dmk(layout.size());
    for (int col = 0; col < layout.ncloc(); ++col)
    {
        for (int row = 0; row < layout.nrloc(); ++row)
        {
            const int i = layout.irglb(row);
            const int j = layout.icglb(col);
            const int index = row + col * layout.nrloc();
            overlap[index] = i == j ? 1.0 : s;
            dmk[index] = i == j ? Complex(1, 0) : Complex(0, (i - j) * eta);
        }
    }
    const Vector gamma;
    ModuleBase::matrix force(2, 3);
    gauge->add_force_k(cell, gamma, layout, overlap.data(), dmk.data(), nullptr, force);
    world.sum(force.c, 6);
    double gradient[3];
    double hessian[9];
    integrator.calculate(0, 0, 0, 0, 0, 0, 0, 0, atoms[0].tau[1], nullptr, gradient, hessian);
    // Explicit inverse of the 2x2 overlap gives the BB term. C uses the opposite centre's velocity.
    const double bb = s * gradient[0] * gradient[0] / (1.0 - s * s);
    const double scale = 4.0 * eta * (bb + hessian[0]);
    EXPECT_GT(std::abs(bb), 1e-6);
    EXPECT_GT(std::abs(hessian[0]), 1e-6);
    EXPECT_NEAR(force(0, 0), -0.3 * scale, 1e-11);
    EXPECT_NEAR(force(1, 0), -0.7 * scale, 1e-11);
    for (const double factor : {-1.0, 0.0})
    {
        atoms[0].vel[0].x = 0.7 * factor;
        atoms[0].vel[1].x = -0.3 * factor;
        output = gauge->prepare(basis, layout);
        dsr.build(sr, cell, basis, layout, integrator, output);
        ModuleBase::matrix changed(2, 3);
        gauge->add_force_k(cell, gamma, layout, overlap.data(), dmk.data(), nullptr, changed);
        world.sum(changed.c, 6);
        for (int i = 0; i < 6; ++i)
        {
            EXPECT_NEAR(changed.c[i], factor * force.c[i], 1e-11);
        }
    }

    // Replace the topology with a single periodic image. Only the ket velocity
    // enters P, and the hybrid phase multiplies the ordinary Bloch phase once.
    hamilt::HContainer<double> periodic(basis, layout, nullptr);
    atoms[0].vel[1].x = -0.3;
    const ModuleBase::Vector3<int> image(1, 0, 0);
    periodic.insert_pair(0, 1, image);
    inp.td_moving_gauge = 1;
    const std::unique_ptr<module_rt::TD_MovingGauge> propagation_only
        = module_rt::TD_MovingGauge::create(inp, dsr, false);
    ASSERT_NE(propagation_only, nullptr);
    EXPECT_FALSE(propagation_only->includes_force());
    output = propagation_only->prepare(basis, layout);
    EXPECT_EQ(output, nullptr);
    dsr.build(periodic, cell, basis, layout, integrator, output);
    const Vector a(0.2, 0, 0);
    const Complex phase = std::polar(1.0, a.x * cell.a1.x);
    const module_rt::HybridPhaseMap phases = {{image, phase}};
    const Vector k(0.25, 0, 0);
    std::vector<Complex> p(layout.size());
    propagation_only->get_P_k(&cell, k, p.data(), p.size(), layout.nrloc(), &phases);
    const Vector separation = atoms[0].tau[1] + cell.a1;
    integrator.calculate(0, 0, 0, 0, 0, 0, 0, 0, separation, nullptr, gradient);
    const Complex expected = -0.6 * gradient[0] * phase;
    EXPECT_GT(std::abs(expected), 1e-6);
    for (int col = 0; col < layout.ncloc(); ++col)
    {
        for (int row = 0; row < layout.nrloc(); ++row)
        {
            const bool pair = layout.irglb(row) == 0 && layout.icglb(col) == 1;
            const Complex reference = pair ? expected : Complex{};
            EXPECT_NEAR(std::abs(p[row + col * layout.nrloc()] - reference), 0, 1e-12);
        }
    }

    // Requesting force derivatives must leave the propagation matrix unchanged.
    output = gauge->prepare(basis, layout);
    dsr.build(periodic, cell, basis, layout, integrator, output);
    std::vector<Complex> with_force(layout.size());
    gauge->get_P_k(&cell, k, with_force.data(), with_force.size(), layout.nrloc(), &phases);
    EXPECT_EQ(with_force, p);

    // Pair opposite images so the folded overlap is Hermitian. Unit overlap
    // isolates C for these two orbitals, while finite off-diagonal overlap adds BB.
    const ModuleBase::Vector3<int> reverse(-1, 0, 0);
    periodic.insert_pair(1, 0, reverse);
    atoms[0].vel[0].x = 0.7;
    output = gauge->prepare(basis, layout);
    dsr.build(periodic, cell, basis, layout, integrator, output);
    integrator.calculate(0, 0, 0, 0, 0, 0, 0, 0, separation, nullptr, gradient, hessian);
    const Vector force_k(0.125, 0, 0);
    for (const Vector &potential : {gamma, a})
    {
        const double angle = potential.x * cell.a1.x * cell.lat0;
        const Complex shift = std::polar(1.0, angle);
        const module_rt::HybridPhaseMap translations = {{image, shift}, {reverse, std::conj(shift)}};
        // k is fractional, whereas A is Cartesian. The ordinary fold at k+A
        // must match the hybrid fold at k for the same S and DMK.
        const Vector shifted_k(force_k.x + angle / ModuleBase::TWO_PI, 0, 0);
        const Complex bloch = std::polar(1.0, ModuleBase::TWO_PI * shifted_k.x);
        for (const double offdiag : {0.0, s})
        {
            for (int col = 0; col < layout.ncloc(); ++col)
            {
                for (int row = 0; row < layout.nrloc(); ++row)
                {
                    const int i = layout.irglb(row);
                    const int j = layout.icglb(col);
                    const Complex element = i < j ? bloch : std::conj(bloch);
                    overlap[row + col * layout.nrloc()] = i == j ? 1.0 : offdiag * element;
                }
            }
            ModuleBase::matrix ordinary(2, 3);
            ModuleBase::matrix folded(2, 3);
            gauge->add_force_k(cell, shifted_k, layout, overlap.data(), dmk.data(), nullptr, ordinary);
            gauge->add_force_k(cell, force_k, layout, overlap.data(), dmk.data(), &translations, folded);
            world.sum(ordinary.c, 6);
            world.sum(folded.c, 6);
            const double periodic_bb = offdiag * gradient[0] * gradient[0] / (1.0 - offdiag * offdiag);
            const double periodic_scale = 4.0 * eta * bloch.real() * (periodic_bb + hessian[0]);
            EXPECT_NEAR(folded(0, 0), -0.3 * periodic_scale, 1e-11);
            EXPECT_NEAR(folded(1, 0), -0.7 * periodic_scale, 1e-11);
            for (int i = 0; i < 6; ++i)
            {
                EXPECT_NEAR(folded.c[i], ordinary.c[i], 1e-11);
            }
        }
    }

    // Two s orbitals per atom distribute columns of the same atom over ranks.
    // At unit overlap the BB trace is real for this two-centre topology.
    // Off-diagonal imaginary DMK elements select two independent C contributions.
    const ModuleBase::Element_Basis_Index::Range two_s = {{{2, 1}}};
    const BasisFlattenedIndexing multi(ModuleBase::Element_Basis_Index::construct_index(two_s), {0, 0}, 1);
    Parallel_Blkcyclic distributed;
    ASSERT_EQ(distributed.init(4, 4, 1, world.communicator(), false), 0);
    hamilt::HContainer<double> pairs(multi, distributed, nullptr);
    pairs.insert_pair(0, 1);
    pairs.insert_pair(1, 0);
    output = gauge->prepare(multi, distributed);
    dsr.build(pairs, cell, multi, distributed, integrator, output);
    const int ld = distributed.nrloc();
    std::vector<Complex> identity(distributed.size());
    std::vector<Complex> density(distributed.size());
    std::vector<Complex> connection(distributed.size());
    gauge->get_P_k(&cell, gamma, connection.data(), connection.size(), ld, nullptr);
    double sum = 0.0;
    for (int orbital = 0; orbital < 2; ++orbital)
    {
        integrator.calculate(0, 0, orbital, 0, 0, 0, orbital, 0, atoms[0].tau[1], nullptr, gradient, hessian);
        const double weight = eta / (orbital + 1);
        EXPECT_GT(std::abs(hessian[0]), 1e-6);
        sum += weight * hessian[0];
        for (int iat = 0; iat < 2; ++iat)
        {
            const int global_col = 2 * iat + orbital;
            const int col = distributed.icloc(global_col);
            if (col < 0)
            {
                continue;
            }
            const int diag = distributed.irloc(global_col);
            if (diag >= 0)
            {
                identity[diag + col * ld] = 1.0;
                density[diag + col * ld] = 1.0;
            }
            const int row = distributed.irloc(2 * (1 - iat) + orbital);
            if (row >= 0)
            {
                const double sign = iat == 1 ? 1.0 : -1.0;
                const int index = row + col * ld;
                density[index] = Complex(0, -sign * weight);
                const double vx = atoms[0].vel[iat].x;
                EXPECT_NEAR(connection[index].imag(), -2.0 * vx * sign * gradient[0], 1e-12);
            }
        }
    }
    ModuleBase::matrix combined(2, 3);
    gauge->add_force_k(cell, gamma, distributed, identity.data(), density.data(), nullptr, combined);
    world.sum(combined.c, 6);
    EXPECT_NEAR(combined(0, 0), -0.3 * 4.0 * sum, 1e-11);
    EXPECT_NEAR(combined(1, 0), -0.7 * 4.0 * sum, 1e-11);
}
} // namespace
