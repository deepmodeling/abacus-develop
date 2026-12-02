#include "source_pw/module_pwdft/kernels/projector_fold.h"
#include "source_base/kernels/math_kernel_op.h"
#include "source_base/module_external/blas_connector.h"
#include "source_basis/module_pw/pw_basis_k.h"

#include <ATen/core/tensor.h>
#include <gtest/gtest.h>

#include <cmath>
#include <complex>
#include <numeric>
#include <vector>

TEST(ProjectorFold, ProjectAndAddMatchDenseGemm)
{
    using Complex = std::complex<double>;
    using Position = ModuleBase::Vector3<double>;
    constexpr int waves = 64;
    constexpr int atoms = 5;
    constexpr int fields = 2;
    const Position positions[atoms] = {{0, 0, 0}, {0, 0, 0.1}, {0, 0, 0.25}, {0, 0, 0.5}, {0, 0, 0.75}};

    // One FFT stick, four regular atoms and one off-grid atom.
    ModulePW::PW_Basis_K basis;
    basis.nks = 1;
    basis.nx = 1;
    basis.ny = 1;
    basis.fftny = 1;
    basis.nz = waves;
    basis.npwk_max = waves;
    basis.npwk = new int[1]{waves};
    basis.kvec_c = new Position[1]{{0, 0, 0.125}};
    basis.is2fftixy = new int[1]{0};
    basis.igl2isz_k = new int[waves];
    std::iota(basis.igl2isz_k, basis.igl2isz_k + waves, 0);

    const auto type = container::DataType::DT_COMPLEX_DOUBLE;
    container::Tensor projectors(type, {waves * atoms});
    container::Tensor psi(type, {waves * fields});
    container::Tensor coefficients(type, {fields * atoms});
    const double two_pi = 2 * std::acos(-1.0);
    for (int g = 0; g < waves; ++g)
    {
        const int gz = g <= waves / 2 ? g : g - waves;
        for (int a = 0; a < atoms; ++a)
        {
            const double angle = -two_pi * (gz + basis.kvec_c[0].z) * positions[a].z;
            projectors.data<Complex>()[a * waves + g] = Complex(1, g * 0.01) * std::polar(1.0, angle);
        }
    }
    for (int i = 0; i < waves * fields; ++i) { psi.data<Complex>()[i] = Complex(0.01 * i, 1); }
    for (int i = 0; i < fields * atoms; ++i) { coefficients.data<Complex>()[i] = Complex(0.1 * i, -0.5); }

    auto p = projectors.to_device<container::DEVICE_GPU>();
    auto x = psi.to_device<container::DEVICE_GPU>();
    auto c = coefficients.to_device<container::DEVICE_GPU>();
    auto projection = coefficients.to_device<container::DEVICE_GPU>();
    auto fold = hamilt::ProjectorFold::create(atoms, 1, positions, positions, basis);
    ASSERT_TRUE(fold);
    fold->prepare(0, p.data<Complex>(), waves);
    ModuleBase::createGpuBlasHandle();
    const bool projected = fold->project(fields, waves, x.data<Complex>(), projection.data<Complex>());
    const bool added = fold->add(fields, waves, c.data<Complex>(), x.data<Complex>());
    ModuleBase::destoryBLAShandle();
    ASSERT_TRUE(projected);
    ASSERT_TRUE(added);

    std::vector<Complex> expected(atoms * fields);
    BlasConnector::gemm_cm('C', 'N', atoms, fields, waves, 1.0, projectors.data<Complex>(), waves,
                           psi.data<Complex>(), waves, 0.0, expected.data(), atoms);
    BlasConnector::gemm_cm('N', 'T', waves, fields, atoms, 1.0, projectors.data<Complex>(), waves,
                           coefficients.data<Complex>(), fields, 1.0, psi.data<Complex>(), waves);
    auto projected_host = projection.to_device<container::DEVICE_CPU>();
    auto added_host = x.to_device<container::DEVICE_CPU>();
    for (int i = 0; i < atoms * fields; ++i)
    {
        EXPECT_NEAR(std::abs(projected_host.data<Complex>()[i] - expected[i]), 0.0, 1e-11) << i;
    }
    for (int i = 0; i < waves * fields; ++i)
    {
        EXPECT_NEAR(std::abs(added_host.data<Complex>()[i] - psi.data<Complex>()[i]), 0.0, 1e-11) << i;
    }
}
