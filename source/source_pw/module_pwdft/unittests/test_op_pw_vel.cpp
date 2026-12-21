#include "source_base/constants.h"
#include "source_base/matrix3.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_global.h"
#include "source_base/vector3.h"
#include "source_cell/stru_fac.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_parameter/parameter.h"
#include "source_psi/psi.h"
#include "source_pw/module_pwdft/op_pw_ekin.h"
#include "source_pw/module_pwdft/op_pw_meta.h"
#include "source_pw/module_pwdft/op_pw_nl.h"
#include "source_pw/module_pwdft/op_pw_vel.h"
#include "source_pw/module_pwdft/vnl_pw.h"

#include <array>
#include <cmath>
#include <complex>
#include <gtest/gtest.h>
#include <vector>

int XC_Functional::func_type = 1;
bool XC_Functional::ked_flag = false;

class TestParameters
{
  public:
    static void set_nspin(const int nspin) { PARAM.input.nspin = nspin; PARAM.input.lspinorb = false; }
};

namespace vel_test
{
using Complex = std::complex<double>;
using Device = base_device::DEVICE_CPU;
using OpPw = hamilt::OperatorPW<Complex, Device>;
using Vector = ModuleBase::Vector3<double>;

constexpr double kLat0 = 6.0;
constexpr double kEcutWfc = 10.0;
constexpr double kEcutRho = 40.0;
constexpr int kNfft = 12;

ModuleBase::Matrix3 make_skew_lattice()
{
    return ModuleBase::Matrix3(1.00, 0.12, 0.04, 0.08, 1.06, -0.05, -0.03, 0.09, 0.95);
}

void init_cell_with_projectors(const bool single_origin_atom, UnitCell *cell)
{
    cell->lat0 = kLat0;
    cell->latvec = make_skew_lattice();
    cell->G = cell->latvec.Inverse().Transpose();
    cell->GT = cell->G.Transpose();
    cell->GGT = cell->G * cell->GT;
    cell->omega = kLat0 * kLat0 * kLat0 * cell->latvec.Det();
    cell->tpiba = ModuleBase::TWO_PI / kLat0;
    cell->tpiba2 = cell->tpiba * cell->tpiba;

    cell->ntype = 1;
    cell->atoms = new Atom[1];
    Atom &atom = cell->atoms[0];
    atom.label = "Sy";
    atom.na = single_origin_atom ? 1 : 2;
    cell->nat = atom.na;
    atom.taud.resize(atom.na);
    atom.tau.resize(atom.na);
    if (single_origin_atom)
    {
        atom.taud[0] = Vector(0.0, 0.0, 0.0);
    }
    else
    {
        atom.taud[0] = Vector(0.12, 0.23, 0.34);
        atom.taud[1] = Vector(0.58, 0.41, 0.72);
    }
    for (int ia = 0; ia < atom.na; ++ia)
    {
        atom.tau[ia] = atom.taud[ia] * cell->latvec;
    }
    cell->iat2it.assign(cell->nat, 0);
    cell->iat2ia.resize(cell->nat);
    for (int ia = 0; ia < cell->nat; ++ia)
    {
        cell->iat2ia[ia] = ia;
    }
    cell->set_iat2iwt(1);

    // Smooth analytic radial beta functions: two s-channels (with off-diagonal D)
    // and one p-channel (exercising spherical-harmonic momentum derivatives).
    const int nr = 151;
    const double dr = 0.02;
    Atom_pseudo &pp = atom.ncpp;
    pp.tvanp = false;
    pp.has_so = false;
    pp.nbeta = 3;
    pp.nchi = 0;
    pp.msh = nr;
    pp.kkbeta = nr;
    pp.r.resize(nr);
    pp.rab.resize(nr, dr);
    pp.lll = {0, 0, 1};
    pp.jjj = {0.5, 0.5, 1.5};
    pp.nh = 5;
    pp.betar.create(3, nr);
    for (int ir = 0; ir < nr; ++ir)
    {
        const double r = ir * dr;
        pp.r[ir] = r;
        const double s0 = r * std::exp(-1.2 * r * r);
        const double s1 = r * (1.0 - 0.5 * r * r) * std::exp(-1.0 * r * r);
        const double p0 = r * r * std::exp(-1.1 * r * r);
        pp.betar(0, ir) = s0;
        pp.betar(1, ir) = s1;
        pp.betar(2, ir) = p0;
    }
    // Symmetric bare D matrix in Rydberg units with nonzero off-diagonal s-s coupling.
    pp.dion.create(3, 3);
    pp.dion(0, 0) = 2.5;
    pp.dion(1, 1) = -1.7;
    pp.dion(0, 1) = 0.6;
    pp.dion(1, 0) = 0.6;
    pp.dion(2, 2) = 1.3;
}

void init_rho_basis(const UnitCell &cell, ModulePW::PW_Basis *rho_basis)
{
#ifdef __MPI
    rho_basis->initmpi(1, 0, POOL_WORLD);
#endif
    rho_basis->initgrids(cell.lat0, cell.latvec, kNfft, kNfft, kNfft);
    rho_basis->initparameters(false, kEcutRho);
    rho_basis->setuptransform();
    rho_basis->collect_local_pw();
}

void init_wfc_basis(const UnitCell &cell, const Vector &k_d, ModulePW::PW_Basis_K *wfc_basis)
{
#ifdef __MPI
    wfc_basis->initmpi(1, 0, POOL_WORLD);
#endif
    wfc_basis->initgrids(cell.lat0, cell.latvec, kNfft, kNfft, kNfft);
    wfc_basis->initparameters(false, kEcutWfc, 1, &k_d);
    wfc_basis->setuptransform();
    wfc_basis->collect_local_pw();
}

void setup_ppcell(UnitCell &cell, const ModulePW::PW_Basis &rho_basis, const ModulePW::PW_Basis_K &wfc_basis,
    Structure_Factor *sf, Parallel_Grid *pgrid, const int nspin, pseudopot_cell_vnl *ppcell)
{
    TestParameters::set_nspin(nspin);
    sf->set(&rho_basis, 0);
    sf->setup(&cell, *pgrid, &rho_basis, false);
    ppcell->init(cell, sf, &wfc_basis, true);
    ppcell->init_vnl(cell, &rho_basis);
    ppcell->multi_proj = true;
    const int nh = cell.atoms[0].ncpp.nh;
    for (int is = 0; is < nspin; ++is)
    {
        const double spin_scale = is == 0 ? 1.0 : -0.65;
        for (int ia = 0; ia < cell.nat; ++ia)
        {
            const double atom_scale = ia == 0 ? 1.0 : 0.8;
            for (int ih = 0; ih < nh; ++ih)
            {
                for (int jh = 0; jh < nh; ++jh)
                {
                    ppcell->deeq(is, ia, ih, jh) = spin_scale * atom_scale * ppcell->dvan(0, ih, jh);
                }
            }
        }
    }
    ppcell->d_deeq = ppcell->deeq.ptr;
}

int find_g_index(const ModulePW::PW_Basis_K &basis, const int ik, const Vector &miller)
{
    for (int ig = 0; ig < basis.npwk[ik]; ++ig)
    {
        const Vector g = basis.getgdirect(ik, ig);
        if ((g - miller).norm2() < 1.0e-12)
        {
            return ig;
        }
    }
    return -1;
}

// Fill two deterministic orthogonal-like wavefunctions on fixed low-G Miller indices.
void fill_wavefunctions(const ModulePW::PW_Basis_K &basis, psi::Psi<Complex, Device> *psi_out)
{
    psi_out->zero_out();
    const std::array<Vector, 4> support = {
        Vector(0.0, 0.0, 0.0), Vector(1.0, 0.0, 0.0), Vector(0.0, 1.0, 0.0), Vector(0.0, 0.0, 1.0)};
    for (int ib = 0; ib < psi_out->get_nbands(); ++ib)
    {
        for (std::size_t s = 0; s < support.size(); ++s)
        {
            Vector miller = support[s];
            if (ib == 1)
            {
                miller.x = -miller.x;
                miller.z += 1.0;
            }
            const int ig = find_g_index(basis, 0, miller);
            ASSERT_GE(ig, 0) << "band " << ib << " support " << s;
            const double mag = 0.7 - 0.12 * s + 0.08 * ib;
            const double phase = 0.25 + 0.41 * s + 0.33 * ib;
            (*psi_out)(0, ib, ig) = std::polar(mag, phase);
        }
    }
}

// Build a non-constant real-space v_tau(r) with distinct Fourier harmonics per spin.
std::vector<double> make_vtau(const ModulePW::PW_Basis_K &basis, const int nspin)
{
    const int nrxx = basis.nrxx;
    std::vector<double> vtau(static_cast<std::size_t>(nspin) * nrxx, 0.0);
    const int nx = basis.nx;
    const int ny = basis.ny;
    const int nz = basis.nz;
    for (int is = 0; is < nspin; ++is)
    {
        const double sign = is == 0 ? 1.0 : -0.7;
        for (int ix = 0; ix < nx; ++ix)
        {
            const double fx = ModuleBase::TWO_PI * ix / nx;
            for (int iy = 0; iy < ny; ++iy)
            {
                const double fy = ModuleBase::TWO_PI * iy / ny;
                for (int iz = 0; iz < nz; ++iz)
                {
                    const double fz = ModuleBase::TWO_PI * iz / nz;
                    const int idx = (ix * ny + iy) * nz + iz;
                    const double value =
                        0.45 + 0.22 * std::cos(fx) + 0.18 * std::sin(fy) - 0.14 * std::cos(fz + fx);
                    vtau[static_cast<std::size_t>(is) * nrxx + idx] = sign * value;
                }
            }
        }
    }
    return vtau;
}

void eval_hamilt_at_k(UnitCell &cell, const ModulePW::PW_Basis &rho_basis, Structure_Factor *sf,
    Parallel_Grid *pgrid, const int nspin, const int spin_idx, const Vector &k_d, const bool use_kin,
    const bool use_nl, const bool use_meta, ModulePW::PW_Basis_K *out_basis, std::vector<Complex> *out_hpsi)
{
    init_wfc_basis(cell, k_d, out_basis);
    const int npw = out_basis->npwk[0];
    const int npwx = out_basis->npwk_max;
    const std::vector<int> ngk = {npw};
    psi::Psi<Complex, Device> wave(1, 2, npwx, ngk, true);
    ASSERT_NO_FATAL_FAILURE(fill_wavefunctions(*out_basis, &wave));
    const std::vector<int> isk = {spin_idx};

    out_hpsi->assign(static_cast<std::size_t>(2) * npwx, Complex(0.0, 0.0));
    if (use_kin)
    {
        hamilt::Ekinetic<OpPw> kin(cell.tpiba2, out_basis->gk2, 1, npwx);
        kin.init(0);
        kin.act(2, npwx, 1, &wave(0, 0, 0), out_hpsi->data(), npw, false);
    }
    if (use_meta)
    {
        const std::vector<double> vtau = make_vtau(*out_basis, nspin);
        hamilt::Meta<OpPw> meta(cell.tpiba, isk.data(), vtau.data(), nspin, out_basis->nrxx, out_basis);
        meta.init(0);
        meta.act(2, npwx, 1, &wave(0, 0, 0), out_hpsi->data(), npw, false);
    }
    if (use_nl)
    {
        pseudopot_cell_vnl ppcell;
        setup_ppcell(cell, rho_basis, *out_basis, sf, pgrid, nspin, &ppcell);
        hamilt::Nonlocal<OpPw> nl(isk.data(), &ppcell, &cell, out_basis);
        nl.init(0);
        nl.act(2, npwx, 1, &wave(0, 0, 0), out_hpsi->data(), npw, false);
    }
}

void verify_fd(const bool single_origin_atom, const int nspin, const int spin_idx, const Vector &k0_d,
    const bool use_nl, const bool use_meta, const double h, const double rel_tol, const double abs_tol)
{
    UnitCell cell;
    init_cell_with_projectors(single_origin_atom, &cell);
    ModulePW::PW_Basis rho_basis("cpu", "double");
    init_rho_basis(cell, &rho_basis);
    Parallel_Grid pgrid;
    Structure_Factor sf;
    ModulePW::PW_Basis_K b0("cpu", "double");
    init_wfc_basis(cell, k0_d, &b0);

    const int npw0 = b0.npwk[0];
    const int npwx0 = b0.npwk_max;
    const std::vector<int> ngk0 = {npw0};
    psi::Psi<Complex, Device> wave0(1, 2, npwx0, ngk0, true);
    ASSERT_NO_FATAL_FAILURE(fill_wavefunctions(b0, &wave0));
    const std::vector<int> isk = {spin_idx};
    const std::vector<double> vtau = make_vtau(b0, nspin);

    pseudopot_cell_vnl ppcell;
    setup_ppcell(cell, rho_basis, b0, &sf, &pgrid, nspin, &ppcell);
    const double *vtau_ptr = use_meta ? vtau.data() : nullptr;
    const int vtau_col = use_meta ? b0.nrxx : 0;
    const int vtau_row = use_meta ? nspin : 0;
    XC_Functional::set_ked_flag(use_meta);
    hamilt::Velocity<double, Device> vel(&b0, isk.data(), &ppcell, &cell, use_nl, vtau_ptr, vtau_col, vtau_row);
    vel.init(0);
    std::vector<Complex> vpsi(static_cast<std::size_t>(3) * 2 * npwx0, Complex(0.0, 0.0));
    vel.act(&wave0, 2, &wave0(0, 0, 0), vpsi.data(), false);
    XC_Functional::set_ked_flag(false);

    const Vector k0_c = b0.kvec_c[0];
    const ModuleBase::Matrix3 lat_t = cell.latvec.Transpose();
    for (int dir = 0; dir < 3; ++dir)
    {
        Vector delta_c(0.0, 0.0, 0.0);
        delta_c[dir] = h / cell.tpiba;
        const Vector delta_d = delta_c * lat_t;
        ModulePW::PW_Basis_K bp("cpu", "double");
        ModulePW::PW_Basis_K bm("cpu", "double");
        std::vector<Complex> hp;
        std::vector<Complex> hm;
        XC_Functional::set_ked_flag(use_meta);
        ASSERT_NO_FATAL_FAILURE(eval_hamilt_at_k(cell, rho_basis, &sf, &pgrid, nspin, spin_idx, k0_d + delta_d, true, use_nl, use_meta, &bp, &hp));
        ASSERT_NO_FATAL_FAILURE(eval_hamilt_at_k(cell, rho_basis, &sf, &pgrid, nspin, spin_idx, k0_d - delta_d, true, use_nl, use_meta, &bm, &hm));
        XC_Functional::set_ked_flag(false);
        EXPECT_NEAR((bp.kvec_c[0] - (k0_c + delta_c)).norm(), 0.0, 1.0e-12);
        EXPECT_NEAR((bm.kvec_c[0] - (k0_c - delta_c)).norm(), 0.0, 1.0e-12);

        double max_err = 0.0;
        double ref_norm = 0.0;
        int matched = 0;
        for (int ig0 = 0; ig0 < npw0; ++ig0)
        {
            const Vector g = b0.getgdirect(0, ig0);
            const int igp = find_g_index(bp, 0, g);
            const int igm = find_g_index(bm, 0, g);
            if (igp < 0 || igm < 0)
            {
                continue;
            }
            ++matched;
            for (int ib = 0; ib < 2; ++ib)
            {
                const std::size_t off0 = static_cast<std::size_t>(dir) * 2 * npwx0 + ib * npwx0 + ig0;
                const std::size_t offp = static_cast<std::size_t>(ib) * bp.npwk_max + igp;
                const std::size_t offm = static_cast<std::size_t>(ib) * bm.npwk_max + igm;
                // Ekinetic, Meta, and Nonlocal return Ry units; Velocity returns Hartree atomic units.
                const Complex fd = ModuleBase::Ry_to_Hartree * (hp[offp] - hm[offm]) / (2.0 * h);
                max_err = std::max(max_err, std::abs(vpsi[off0] - fd));
                ref_norm = std::max(ref_norm, std::abs(fd));
            }
        }
        ASSERT_GT(matched, 10);
        ASSERT_GT(ref_norm, 1.0e-2);
        const double limit = std::max(abs_tol, rel_tol * ref_norm);
        SCOPED_TRACE(testing::Message() << "dir=" << dir << " spin=" << spin_idx << " ref=" << ref_norm);
        EXPECT_LE(max_err, limit);

        // Verify Hermiticity <psi_0 | v_dir | psi_1> == conj(<psi_1 | v_dir | psi_0>).
        Complex m01(0.0, 0.0);
        Complex m10(0.0, 0.0);
        for (int ig = 0; ig < npw0; ++ig)
        {
            const std::size_t base = static_cast<std::size_t>(dir) * 2 * npwx0;
            m01 += std::conj(wave0(0, 0, ig)) * vpsi[base + npwx0 + ig];
            m10 += std::conj(wave0(0, 1, ig)) * vpsi[base + ig];
        }
        EXPECT_NEAR(m01.real(), m10.real(), 1.0e-11);
        EXPECT_NEAR(m01.imag(), -m10.imag(), 1.0e-11);
    }
}
} // namespace vel_test

TEST(OpPwVel, KineticMatchesFiniteDifference)
{
    ASSERT_NO_FATAL_FAILURE(vel_test::verify_fd(false, 1, 0, vel_test::Vector(0.0, 0.0, 0.0), false, false, 1.0e-5, 1.0e-9, 1.0e-10));
    ASSERT_NO_FATAL_FAILURE(vel_test::verify_fd(false, 1, 0, vel_test::Vector(0.13, -0.21, 0.27), false, false, 1.0e-5, 1.0e-9, 1.0e-10));
}

TEST(OpPwVel, NonlocalProjectorMatchesFiniteDifference)
{
    ASSERT_NO_FATAL_FAILURE(vel_test::verify_fd(false, 1, 0, vel_test::Vector(0.0, 0.0, 0.0), true, false, 1.0e-5, 1.0e-5, 1.0e-6));
    ASSERT_NO_FATAL_FAILURE(vel_test::verify_fd(false, 1, 0, vel_test::Vector(0.13, -0.21, 0.27), true, false, 1.0e-5, 1.0e-5, 1.0e-6));
    // Single atom at the origin checks the bare commutator i[V_NL,Ha, r] directly without phase cancellation.
    ASSERT_NO_FATAL_FAILURE(vel_test::verify_fd(true, 1, 0, vel_test::Vector(0.13, -0.21, 0.27), true, false, 1.0e-5, 1.0e-5, 1.0e-6));
}

TEST(OpPwVel, NonlocalSpinPolarizedMatchesFiniteDifference)
{
    ASSERT_NO_FATAL_FAILURE(vel_test::verify_fd(false, 2, 0, vel_test::Vector(0.13, -0.21, 0.27), true, false, 1.0e-5, 1.0e-5, 1.0e-6));
    ASSERT_NO_FATAL_FAILURE(vel_test::verify_fd(false, 2, 1, vel_test::Vector(0.13, -0.21, 0.27), true, false, 1.0e-5, 1.0e-5, 1.0e-6));
}

TEST(OpPwVel, MetaGgaScanMatchesFiniteDifferenceAndSpinChannel)
{
    ASSERT_NO_FATAL_FAILURE(vel_test::verify_fd(false, 1, 0, vel_test::Vector(0.0, 0.0, 0.0), false, true, 1.0e-5, 1.0e-8, 1.0e-9));
    ASSERT_NO_FATAL_FAILURE(vel_test::verify_fd(false, 2, 0, vel_test::Vector(0.13, -0.21, 0.27), false, true, 1.0e-5, 1.0e-8, 1.0e-9));
    ASSERT_NO_FATAL_FAILURE(vel_test::verify_fd(false, 2, 1, vel_test::Vector(0.13, -0.21, 0.27), false, true, 1.0e-5, 1.0e-8, 1.0e-9));
}

TEST(OpPwVel, MetaGgaMatchesAnalyticCommutator)
{
    UnitCell cell;
    vel_test::init_cell_with_projectors(true, &cell);
    const vel_test::Vector k0_d(0.13, -0.21, 0.27);
    ModulePW::PW_Basis_K b0("cpu", "double");
    vel_test::init_wfc_basis(cell, k0_d, &b0);
    const int npw = b0.npwk[0];
    const int npwx = b0.npwk_max;
    const std::vector<int> isk = {0};
    const std::vector<double> vtau = vel_test::make_vtau(b0, 1);

    // Transform v_tau(r) to reciprocal space to verify 0.5 * v_tau(G-G') * (2k+G+G') * tpiba directly.
    std::vector<vel_test::Complex> vtau_c(b0.nrxx);
    for (int ir = 0; ir < b0.nrxx; ++ir)
    {
        vtau_c[ir] = vtau[ir];
    }
    std::vector<vel_test::Complex> vtau_g(npw * npw, vel_test::Complex(0.0, 0.0));
    const double inv_n = 1.0 / b0.nrxx;
    for (int ig = 0; ig < npw; ++ig)
    {
        const vel_test::Vector g1 = b0.getgdirect(0, ig);
        for (int jg = 0; jg < npw; ++jg)
        {
            const vel_test::Vector dg = g1 - b0.getgdirect(0, jg);
            vel_test::Complex sum(0.0, 0.0);
            for (int ix = 0; ix < b0.nx; ++ix)
                for (int iy = 0; iy < b0.ny; ++iy)
                    for (int iz = 0; iz < b0.nz; ++iz)
                    {
                        const double phase = -ModuleBase::TWO_PI * (dg.x * ix / b0.nx + dg.y * iy / b0.ny + dg.z * iz / b0.nz);
                        sum += vtau_c[(ix * b0.ny + iy) * b0.nz + iz] * std::polar(1.0, phase);
                    }
            vtau_g[ig * npw + jg] = sum * inv_n;
        }
    }

    psi::Psi<vel_test::Complex, vel_test::Device> wave0(1, 1, npwx, std::vector<int>{npw}, true);
    ASSERT_NO_FATAL_FAILURE(vel_test::fill_wavefunctions(b0, &wave0));
    pseudopot_cell_vnl ppcell;
    XC_Functional::set_ked_flag(true);
    hamilt::Velocity<double, vel_test::Device> vel(&b0, isk.data(), &ppcell, &cell, false, vtau.data(), b0.nrxx, 1);
    vel.init(0);
    std::vector<vel_test::Complex> vpsi(static_cast<std::size_t>(3) * npwx, vel_test::Complex(0.0, 0.0));
    vel.act(&wave0, 1, &wave0(0, 0, 0), vpsi.data(), false);
    XC_Functional::set_ked_flag(false);

    for (int dir = 0; dir < 3; ++dir)
    {
        for (int ig = 0; ig < npw; ++ig)
        {
            const double gk1 = b0.getgpluskcar(0, ig)[dir] * cell.tpiba;
            vel_test::Complex ref = gk1 * wave0(0, 0, ig);
            for (int jg = 0; jg < npw; ++jg)
            {
                const double gk2 = b0.getgpluskcar(0, jg)[dir] * cell.tpiba;
                ref += ModuleBase::Ry_to_Hartree * vtau_g[ig * npw + jg] * (gk1 + gk2) * wave0(0, 0, jg);
            }
            const vel_test::Complex got = vpsi[static_cast<std::size_t>(dir) * npwx + ig];
            EXPECT_NEAR(got.real(), ref.real(), 1.0e-11) << "dir=" << dir << " ig=" << ig;
            EXPECT_NEAR(got.imag(), ref.imag(), 1.0e-11) << "dir=" << dir << " ig=" << ig;
        }
    }
}

TEST(OpPwVel, CombinedVelocityMatchesTotalHamiltonianFD)
{
    ASSERT_NO_FATAL_FAILURE(vel_test::verify_fd(
        false, 1, 0, vel_test::Vector(0.13, -0.21, 0.27), true, true, 1.0e-5, 1.0e-5, 1.0e-6));
}

int main(int argc, char **argv)
{
    int nproc = 1;
    int rank = 0;
    int threads = 1;
    Parallel_Global::read_pal_param(argc, argv, nproc, threads, rank);
#ifdef __MPI
    int bsize = 1;
    int brank = 0;
    int bgrp = 0;
    int psize = 1;
    int prank = 0;
    int pool = 0;
    Parallel_Global::init_pools(nproc, rank, 1, 1, bsize, brank, bgrp, psize, prank, pool);
    GRID_WORLD = MPI_COMM_NULL;
    DIAG_WORLD = MPI_COMM_NULL;
#endif
    testing::InitGoogleTest(&argc, argv);
    const int result = RUN_ALL_TESTS();
#ifdef __MPI
    Parallel_Global::finalize_mpi();
#endif
    return result;
}
