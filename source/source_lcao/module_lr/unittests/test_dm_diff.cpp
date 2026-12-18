#include "source_lcao/module_lr/dm_trans/dm_diff.h"
#include "source_lcao/module_lr/exx_proj.h"

#include <gtest/gtest.h>
#include <cmath>
#include <complex>
#include <vector>

namespace
{
using Complex = std::complex<double>;
const Complex imag(0.0, 1.0);

TEST(LRDifferenceDensity, OccupiedOrbitalPhase)
{
    // C_o -> C_o U and X -> X U leave C_v X C_o^H and both densities unchanged.
    const double w = 1.0 / std::sqrt(2.0);
    const Complex expected[] = {-0.5, 0.5 * imag, 0.0, -0.5 * imag, -0.5, 0.0, 0.0, 0.0, 1.0};
    psi::Psi<Complex> c(1, 3, 3, {}, true);
    for (const Complex phase : {Complex(1.0), imag})
    {
        SCOPED_TRACE(phase);
        c.zero_out();
        c(0, 0, 0) = 1.0;
        c(0, 1, 1) = phase;
        c(0, 2, 2) = 1.0;
        const Complex x[] = {w, w * imag * phase};
        const std::vector<container::Tensor> loop = LR::cal_dm_diff_forloop(x, c, 3, 2, 1);
        const std::vector<container::Tensor> blas = LR::cal_dm_diff_blas(x, c, 3, 2, 1);
        for (int k = 0; k < 9; ++k)
        {
            SCOPED_TRACE(k);
            EXPECT_NEAR(std::abs(loop[0].data<Complex>()[k] - expected[k]), 0.0, 1e-13);
            EXPECT_NEAR(std::abs(blas[0].data<Complex>()[k] - expected[k]), 0.0, 1e-13);
        }
    }
}

TEST(LRDifferenceDensity, ExchangeProjectionStatePhase)
{
    // With C = I and X = (1,i), H_vv X - X H_oo = (4,-2+2i).
    // H = K[D^H] takes the opposite phase to X. All arrays are column-major.
    const Complex c[] = {1., 0., 0., 0., 1., 0., 0., 0., 1.};
    const Complex* cv = c + 6;
    for (const Complex phase : {Complex(1.0), imag})
    {
        SCOPED_TRACE(phase);
        const Complex p = std::conj(phase);
        const Complex x[] = {phase, imag * phase};
        const Complex h[] = {p, 0., 0., 2. * p, 3. * p, 0., 0., 0., 5. * p};
        Complex cvx[6];
        Complex coxt[3];
        Complex scratch[6];
        Complex result[2] = {};
        LR::CvX(c, x, 3, 2, 1, cvx);
        LR::CoXT(c, x, 3, 2, 1, coxt);
        LR::project_exx(h, cvx, cv, 3, 2, 1, 1.0, scratch, result);
        LR::project_exx(h, c, coxt, 3, 2, 1, -1.0, scratch, result);
        EXPECT_NEAR(std::abs(result[0] - 4.0), 0.0, 1e-13);
        EXPECT_NEAR(std::abs(result[1] - Complex(-2.0, 2.0)), 0.0, 1e-13);
    }
}
}
