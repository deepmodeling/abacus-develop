#include "source_pw/module_pwdft/vnl_pw_qrad.h"

#include <cmath>
#include <complex>
#include <gtest/gtest.h>

namespace
{
class AugmentationProjectors : public ::testing::Test
{
  protected:
    Atom atoms[2];
    UnitCell cell;
    ModulePW::PW_Basis_K waves;
    pseudopot_cell_vnl vnl;

    void SetUp() override
    {
        cell.omega = 8.0;
        cell.ntype = 2;
        cell.nat = 3;
        cell.atoms = atoms;
        cell.iat2it = {1, 0, 1};
        atoms[0].na = 1;
        atoms[1].na = 2;
        for (int type = 0; type < 2; ++type)
        {
            Atom_pseudo &pp = atoms[type].ncpp;
            pp.tvanp = type == 0;
            pp.has_so = false;
            pp.nbeta = 2;
            pp.nh = 4;
            pp.lll = {0, 1};
            pp.jjj = {0.5, 1.5};
            pp.r = {0.0, 0.5, 1.0, 1.5};
            pp.rab.assign(4, 0.5);
            pp.kkbeta = 4;
            pp.betar.create(2, 4);
            pp.dion.create(2, 2);
            pp.dion(0, 0) = 1.0;
            pp.dion(1, 1) = 3.0;
            pp.dion(0, 1) = 9.0;
        }
        Atom_pseudo &us = atoms[0].ncpp;
        us.nqlc = 5;
        us.qfuncl.create(5, 3, 4);
        for (int ir = 0; ir < 4; ++ir)
        {
            const double r = us.r[ir];
            us.qfuncl(0, 0, ir) = r * r;
            us.qfuncl(0, 2, ir) = 2.0 * r * r;
            us.qfuncl(1, 1, ir) = r * r * r;
        }
        waves.npwk_max = 1;
        vnl.init(cell, nullptr, &waves, false);
        vnl.init_vnl(cell, nullptr);
    }

    void TearDown() override { vnl.release_memory(); }
};

TEST_F(AugmentationProjectors, ShellLayoutAndMonopole)
{
    EXPECT_EQ(atoms[0].ncpp.nqlc, 3);
    EXPECT_EQ(vnl.indv_ijkb0[0], 4);
    EXPECT_EQ(vnl.indv_ijkb0[1], 0);
    EXPECT_EQ(vnl.indv_ijkb0[2], 8);
    EXPECT_EQ(vnl.indv(0, 3), 1);
    EXPECT_EQ(vnl.nhtolm(0, 3), 3);
    EXPECT_EQ(vnl.nhtoj(0, 2), 1.5);
    EXPECT_DOUBLE_EQ(vnl.dvan(0, 0, 1), 0.0);
    EXPECT_DOUBLE_EQ(vnl.dvan(0, 1, 2), 0.0);
    EXPECT_DOUBLE_EQ(vnl.dvan(1, 2, 2), 3.0);

    // Even support uses the odd Simpson prefix [0,1]. The s and p
    // monopoles integrate r^2 and 2r^2 respectively on that interval.
    const double third = 1.0 / 3.0;
    EXPECT_NEAR(vnl.qq_nt(0, 0, 0), third, 1e-14);
    const double two_thirds = 2.0 / 3.0;
    EXPECT_NEAR(vnl.qq_nt(0, 2, 2), two_thirds, 1e-14);
    EXPECT_DOUBLE_EQ(vnl.qq_nt(0, 1, 2), 0.0);
    EXPECT_DOUBLE_EQ(vnl.qq_nt(1, 1, 1), 0.0);
    EXPECT_DOUBLE_EQ(vnl.qrad(0, 0, 1, 0), 0.0);
    EXPECT_DOUBLE_EQ(vnl.qrad(0, 1, 1, 0), 0.0);
}

TEST_F(AugmentationProjectors, OddMultipolePhaseAndCartesianDerivative)
{
    // Isolate one s-p channel with Y = z/|g| and R(q) = q + q^3.
    vnl.lpx(0, 1) = 1;
    vnl.lpl(0, 1, 0) = 1;
    vnl.ap(1, 0, 1) = 1.0;
    const double spacing = vnl.table_dq();
    for (int k = 0; k < vnl.qrad.getBound4(); ++k)
    {
        const double q = k * spacing;
        vnl.qrad(0, 1, 1, k) = q + q * q * q;
    }

    const double scale = 2.0;
    const ModuleBase::Vector3<double> g(0.3, 0.0, 0.4);
    const double q = scale * g.norm();
    ModuleBase::matrix y(9, 2);
    ModuleBase::matrix dy(9, 1);
    y(1, 0) = 0.8;
    dy(1, 0) = -0.96;
    std::complex<double> value;
    vnl.radial_fft_q(1, 0, 1, 0, &q, y, &value);
    EXPECT_NEAR(value.real(), 0.0, 1e-14);
    EXPECT_NEAR(value.imag(), -1.6, 1e-14);
    std::complex<double> derivative;
    pw::uspp::gradient(vnl, 0, 0, 1, 0, 1, &g, &q, scale, y, dy, &derivative);
    EXPECT_NEAR(derivative.imag(), -0.96, 1e-12);

    const double h = 1e-5;
    const double x = g.x * scale;
    const double z = g.z * scale;
    const double xplus = x + h;
    const double xminus = x - h;
    const double plus = std::hypot(xplus, z);
    const double minus = std::hypot(xminus, z);
    y(1, 0) = z / plus;
    std::complex<double> upper;
    vnl.radial_fft_q(1, 0, 1, 0, &plus, y, &upper);
    y(1, 0) = z / minus;
    std::complex<double> lower;
    vnl.radial_fft_q(1, 0, 1, 0, &minus, y, &lower);
    const std::complex<double> fd = (upper - lower) / (2 * h);
    EXPECT_NEAR(derivative.imag(), fd.imag(), 1e-9);

    float harmonics[9] = {};
    harmonics[1] = 0.8f;
    const float length = 1.0f;
    std::complex<float> single;
    vnl.radial_fft_q<float, base_device::DEVICE_CPU>(nullptr, 1, 0, 1, 0, &length, harmonics, &single);
    EXPECT_NEAR(single.imag(), -1.6, 1e-6);
}
} // namespace
