#include "dfpt_test_tool.h"
#include "source_base/matrix3.h"
#include "source_cell/stru_fac.h"
#include "source_pw/module_dfpt/dfpt_pert.h"

#include "gtest/gtest.h"
#include <cmath>
#include <complex>
#include <iostream>
#include <vector>

namespace
{
using Vec = ModuleBase::Vector3<double>;
using Complex = std::complex<double>;
using Table = std::vector<std::vector<Complex>>;

class NonlocalPerturbation : public ::testing::Test
{
  protected:
    UnitCell cell;
    ModuleBase::Matrix3 lattice;
    ModulePW::PW_Basis rho;
    ModulePW::PW_Basis_K wfc;
    Structure_Factor sf;
    ModuleDFPT::DFPT_Pert pert;
    Vec qcart;
    std::vector<Vec> incoming;
    std::vector<Vec> outgoing;

    void SetUp() override
    {
        dfpt_test::setup_cell(cell, lattice);
        ModuleCell::QList qlist;
        ModuleDFPT::DFPT_PW_Data data;
        const Vec k(-.13, 0, -.07);
        const Vec q(.13, 0, .07);
        dfpt_test::setup_bases(rho, wfc, qlist, data, cell, k, q, 2, qcart);
        pert.init(cell, &rho, &wfc, sf);
        ModuleDFPT::DFPT_KQ_Basis shifted;
        shifted.init(&wfc, &rho, qcart, 0);
        incoming.resize(wfc.npwk[0]);
        for (int i = 0; i < wfc.npwk[0]; ++i)
        {
            incoming[i] = wfc.getgpluskcar(0, i);
        }
        const int n = shifted.get_npwk();
        outgoing.resize(n);
        for (int i = 0; i < n; ++i)
        {
            outgoing[i] = shifted.get_gpluskq(i);
        }
        ASSERT_FALSE(incoming.empty());
        ASSERT_FALSE(outgoing.empty());
    }

    void TearDown() override
    {
        delete[] cell.atoms;
        cell.atoms = nullptr;
    }

    // Build V_nl(tau) psi from the two projector tables and the full D matrix.
    Table displaced_operator(const psi::Psi<Complex> &wave, const Vec &tau)
    {
        const Vec original = cell.atoms[0].tau[0];
        cell.atoms[0].tau[0] = tau;
        Table in;
        Table out;
        pert.build_vkb(0, 0, incoming, in);
        pert.build_vkb(0, 0, outgoing, out);
        cell.atoms[0].tau[0] = original;

        const pseudo &p = cell.atoms[0].ncpp;
        std::vector<int> beta;
        std::vector<int> channel;
        for (int ib = 0; ib < p.nbeta; ++ib)
        {
            for (int m = 0; m <= 2 * p.lll[ib]; ++m)
            {
                beta.push_back(ib);
                channel.push_back(m);
            }
        }
        EXPECT_EQ(static_cast<int>(beta.size()), p.nh);
        const int nbands = wave.get_nbands();
        const size_t count = outgoing.size();
        const std::vector<Complex> zero(count);
        Table result(nbands, zero);
        for (int band = 0; band < nbands; ++band)
        {
            std::vector<Complex> projection(p.nh);
            for (int mu = 0; mu < p.nh; ++mu)
            {
                for (int i = 0; i < wfc.npwk[0]; ++i)
                {
                    projection[mu] += std::conj(in[mu][i]) * wave(0, band, i);
                }
            }
            for (int mu = 0; mu < p.nh; ++mu)
            {
                Complex coupled = 0.0;
                for (int nu = 0; nu < p.nh; ++nu)
                {
                    if (channel[mu] == channel[nu])
                    {
                        coupled += p.dion(beta[mu], beta[nu]) * projection[nu];
                    }
                }
                for (size_t i = 0; i < outgoing.size(); ++i)
                {
                    result[band][i] += out[mu][i] * coupled;
                }
            }
        }
        return result;
    }

    Table finite_difference(const psi::Psi<Complex> &wave, int dir)
    {
        const double h = 1e-5;
        Vec shift(0, 0, 0);
        shift[dir] = h;
        const Vec plus = cell.atoms[0].tau[0] + shift;
        const Vec minus = cell.atoms[0].tau[0] - shift;
        Table result = displaced_operator(wave, plus);
        const Table other = displaced_operator(wave, minus);
        for (size_t band = 0; band < result.size(); ++band)
        {
            for (size_t i = 0; i < outgoing.size(); ++i)
            {
                result[band][i] = (result[band][i] - other[band][i]) / (2 * h * cell.lat0);
            }
        }
        return result;
    }
};

double sample(unsigned &seed)
{
    seed = seed * 1664525u + 1013904223u;
    return ((seed >> 8) & 0xffffff) / 16777216.0 * 2.0 - 1.0;
}

TEST_F(NonlocalPerturbation, DVnlDtauMatchesOperatorFiniteDifference)
{
    dfpt_test::make_nc_atom(cell);
    const int n = wfc.npwk[0];
    psi::Psi<Complex> wave(1, 2, n, n, true);
    unsigned seed = 20260814u;
    for (int band = 0; band < 2; ++band)
    {
        double norm = 0.0;
        for (int i = 0; i < n; ++i)
        {
            const double imag = sample(seed);
            const double real = sample(seed);
            const Complex value(real, imag);
            wave(0, band, i) = value;
            norm += std::norm(value);
        }
        norm = std::sqrt(norm);
        for (int i = 0; i < n; ++i)
        {
            wave(0, band, i) /= norm;
        }
    }

    Table derivative;
    pert.dVnl_dtau(0, 1, qcart, wave, 0, derivative);
    const Table fd = finite_difference(wave, 1);
    ASSERT_EQ(derivative.size(), 2u);
    for (int band = 0; band < 2; ++band)
    {
        ASSERT_EQ(derivative[band].size(), outgoing.size());
        for (size_t i = 0; i < outgoing.size(); ++i)
        {
            EXPECT_NEAR(derivative[band][i].real(), fd[band][i].real(), 1e-7);
            EXPECT_NEAR(derivative[band][i].imag(), fd[band][i].imag(), 1e-7);
        }
    }
}

TEST_F(NonlocalPerturbation, CoupledFDisplacementMatchesTheDisplacedOperator)
{
    dfpt_test::make_nc_atom_with_f(cell);
    const int n = wfc.npwk[0];
    psi::Psi<Complex> wave(1, 1, n, n, true);
    for (int i = 0; i < n; ++i)
    {
        const double angle = 0.37 * i;
        wave(0, 0, i) = std::polar(1.0, angle) / std::sqrt(n);
    }
    for (int dir = 0; dir < 3; ++dir)
    {
        Table derivative;
        pert.dVnl_dtau(0, dir, qcart, wave, 0, derivative);
        const Table fd = finite_difference(wave, dir);
        ASSERT_EQ(derivative.size(), 1u);
        ASSERT_EQ(derivative[0].size(), outgoing.size());
        for (size_t i = 0; i < outgoing.size(); ++i)
        {
            const double error = std::abs(derivative[0][i] - fd[0][i]);
            EXPECT_NEAR(error, 0., 1e-7);
        }
    }
}

TEST_F(NonlocalPerturbation, NonlocalPathRejectsUltrasoft)
{
    ::testing::FLAGS_gtest_death_test_style = "threadsafe";
    dfpt_test::make_nc_atom(cell);
    cell.atoms[0].ncpp.tvanp = true;
    const int n = wfc.npwk[0];
    psi::Psi<Complex> wave(1, 1, n, n, true);
    wave.zero_out();
    Table derivative;
    EXPECT_EXIT(
        {
            std::cout.rdbuf(std::cerr.rdbuf());
            pert.dVnl_dtau(0, 0, qcart, wave, 0, derivative);
        },
        ::testing::ExitedWithCode(1), "separable pseudopotentials only");
}
} // namespace
