#include "source_base/matrix.h"
#include "source_psi/psi.h"
#include "source_pw/module_rt/pt_cn_solver.h"
#include "source_pw/module_rt/td_orbital_ops.h"
#include "source_pw/module_rt/unittests/cn_test_utils.h"

#include <array>
#include <cmath>
#include <complex>
#include <gtest/gtest.h>
#include <sstream>
#include <string>

namespace
{
using Complex = std::complex<double>;
using Device = base_device::DEVICE_CPU;

cn_test::DenseHamiltonian<Complex> four_level_h()
{
    cn_test::DenseHamiltonian<Complex> op({4});
    // Column-major H in Ry. The imaginary coupling links the first and third orbitals.
    const Complex i(0, 1);
    op.matrices[0] = {1, 1, -i, 0, 1, 2, 0, 0, i, 0, 3, 2, 0, 0, 2, 4};
    return op;
}

TEST(PTCN, OccupationWeightedDerivatives)
{
    cn_test::DenseHamiltonian<Complex> op = four_level_h();
    psi::Psi<Complex> wave(1, 3, 4, op.dimensions, true);
    wave.zero_out();
    wave(0, 0) = wave(1, 1) = wave(2, 2) = 1.0;
    ModuleBase::matrix wg(1, 3);
    wg(0, 0) = wg(0, 2) = 1.0;
    wg(0, 1) = 0.5;

    std::ostringstream log;
    const hsolver::diag_comm_info comm = cn_test::self_comm();
    hsolver::TDOrbOps<Complex, Device> orbitals(1, hsolver::OrthMethod::none, false, {0}, comm, log);
    Complex *image = orbitals.cal_band_k(op, wave, 0, nullptr);
    std::array<double, 2> deriv{};
    orbitals.accum_deriv_k(wave, wg, image, &deriv);

    // Only the coupling across occupations and the component outside the orbital space survive.
    const Complex expected[] = {0, 1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 2};
    for (int j = 0; j < 12; ++j)
    {
        EXPECT_NEAR(std::abs(image[j] - expected[j]), 0.0, 1e-12);
    }
    // The squared column norms in Ry^2 are (3, 5, 14) before projection and (1, 1, 4) after it.
    EXPECT_NEAR(deriv[0], 4.875, 1e-12);
    EXPECT_NEAR(deriv[1], 1.375, 1e-12);
}

TEST(PTCN, PredictorAndCorrector)
{
    cn_test::DenseHamiltonian<Complex> op = four_level_h();
    ModulePW::PW_Basis_K basis;
    cn_test::initialize_basis(op.dimensions, &basis);
    psi::Psi<Complex> previous(1, 2, 4, op.dimensions, true);
    psi::Psi<Complex> current(1, 2, 4, op.dimensions, true);
    previous.zero_out();
    previous(0, 0) = previous(1, 2) = 1.0;
    ModuleBase::matrix wg(1, 2);
    wg(0, 0) = wg(0, 1) = 1.0;

    hsolver::CNControls ctrl;
    ctrl.linear.solver = hsolver::LinearMethod::gmres;
    ctrl.linear.tolerance = 1e-13;
    ctrl.preconditioner = hsolver::PWPreconditioner::kinetic_recycle;
    ctrl.cn_init = true;
    std::ostringstream log;
    const hsolver::diag_comm_info comm = cn_test::self_comm();
    hsolver::PTCNSolverPW<Complex, Device> solver(basis, ctrl, 1, wg, {0}, comm, log);
    const double dt = 0.2;
    solver.predict(op, previous, dt, &current);

    // The initial projected columns are e2 and 2 e4.
    const Complex i(0, 1);
    const Complex prediction[] = {1, -0.1 * i, 0, 0, 0, 0, 1, -0.2 * i};
    for (int j = 0; j < 8; ++j)
    {
        EXPECT_NEAR(std::abs(current.get_pointer()[j] - prediction[j]), 0.0, 1e-12);
    }

    const Complex rhs[] = {1, -0.05 * i, 0, 0, 0, 0, 1, -0.1 * i};
    Complex hx[8];
    op.hpsi(current.get_pointer(), hx, 4, 2);
    for (int iter = 2; iter <= 3; ++iter)
    {
        // Freeze E = X^H H X from the predictor or the preceding correction.
        Complex energy[2][2] = {};
        for (int band = 0; band < 2; ++band)
        {
            for (int row = 0; row < 4; ++row)
            {
                energy[0][band] += std::conj(current(0, row)) * hx[4 * band + row];
                energy[1][band] += std::conj(current(1, row)) * hx[4 * band + row];
            }
        }
        log.str("");
        solver.correct(op, {0.0, 0.0, 0.0}, 1, iter, true, &current);
        const char *expected = iter == 2 ? "cn_initial=1" : "coarse_rank=2";
        EXPECT_NE(log.str().find(expected), std::string::npos);
        EXPECT_NE(log.str().find("kinetic_retry=0"), std::string::npos);

        // Check X + i dt/4 (H X - X E) = B in the original band order.
        op.hpsi(current.get_pointer(), hx, 4, 2);
        double norm2 = 0.0;
        for (int band = 0; band < 2; ++band)
        {
            for (int row = 0; row < 4; ++row)
            {
                const int j = 4 * band + row;
                const Complex xe = current(0, row) * energy[0][band] + current(1, row) * energy[1][band];
                const Complex residual = current(band, row) + i * (dt / 4.0) * (hx[j] - xe) - rhs[j];
                norm2 += std::norm(residual);
            }
        }
        EXPECT_LT(std::sqrt(norm2), 1e-11);
    }
}
} // namespace
