#include "../psi_base.h"
#include "../psi_init_atom_rand.h"
#include "../psi_init_atomic.h"
#include "../psi_init_nao.h"
#include "../psi_init_nao_random.h"
#include "../psi_init_random.h"
#include "source_base/output.h"
#include "source_base/parallel_grid.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/atom_pseudo.h"
#include "source_cell/magnetism.h"
#include "source_cell/pseudo.h"
#include "source_cell/stru_fac.h"
#include "source_cell/unitcell.h"
#include "source_pw/module_pwdft/vl_pw.h"

#include <array>
#include <cmath>
#include <complex>
#include <map>
#include <gtest/gtest.h>

/*
=========================
psi base unit test
=========================
- Tested functions:
    - psi_init_random::psi_init_random
      - constructor of psi_init_random
    - psi_init_atomic::psi_init_atomic
      - constructor of psi_init_atomic
    - psi_init_atomic_random::psi_init_atomic_random
      - constructor of psi_init_atomic_random
    - psi_init_nao::psi_init_nao
      - constructor of psi_init_nao
    - psi_init_nao_random::psi_init_nao_random
      - constructor of psi_init_nao_random
    - psi_base::cast_to_T (psi_base specialized as random)
      - function cast std::complex<double> to float, double, std::complex<float>, std::complex<double>
    - psi_init_random::allocate
      - allocate wavefunctions with random-specific method
    - psi_init_atomic::allocate
      - allocate wavefunctions with atomic-specific method
    - psi_init_atomic_random::allocate
      - allocate wavefunctions with atomic-specific method
    - psi_init_nao::allocate
      - allocate wavefunctions with nao-specific method
    - psi_init_nao_random::allocate
      - allocate wavefunctions with nao-specific method
    - psi_init_random::proj_ao_onkG
      - calculate wavefunction initial guess (before diagonalization) by randomly generating numbers
    - psi_init_atomic::proj_ao_onkG
      - calculate wavefunction initial guess (before diagonalization) with atomic pseudo wavefunctions
      - nspin = 4 case
      - nspin = 4 with has_so case
    - psi_init_atomic_random::proj_ao_onkG
      - calculate wavefunction initial guess (before diagonalization) with atomic pseudo wavefunctions and random
numbers
    - psi_init_nao::proj_ao_onkG
      - calculate wavefunction initial guess (before diagonalization) with numerical atomic orbital wavefunctions
    - psi_init_nao_random::proj_ao_onkG
      - calculate wavefunction initial guess (before diagonalization) with numerical atomic orbital wavefunctions and
random numbers
*/

// here are many empty functions because we have included many headers in file to be tested
// but it does not mean all functions can only be defined for only once in those corresponding files
// so here we define them again to avoid undefined reference error
Atom_pseudo::Atom_pseudo()
{
}
Atom_pseudo::~Atom_pseudo()
{
}
#ifdef __MPI
void Atom_pseudo::bcast_atom_pseudo()
{
}
#endif
pseudo::pseudo()
{
}
pseudo::~pseudo()
{
}

pseudopot_cell_vl::pseudopot_cell_vl()
{
}
pseudopot_cell_vl::~pseudopot_cell_vl()
{
}
Magnetism::Magnetism()
{
}
Magnetism::~Magnetism()
{
}

#ifdef __LCAO
#include "source_basis/module_ao/orb_gaunt_table.h"
ORB_gaunt_table::ORB_gaunt_table()
{
}
ORB_gaunt_table::~ORB_gaunt_table()
{
}
#endif

Structure_Factor::Structure_Factor()
{
}
Structure_Factor::~Structure_Factor()
{
}
void Structure_Factor::setup(const UnitCell* Ucell,
                             const Parallel_Grid&,
                             const ModulePW::PW_Basis* rho_basis,
                             const bool)
{
}
std::complex<double>* Structure_Factor::get_sk(int ik, int it, int ia, ModulePW::PW_Basis_K const* wfc_basis) const
{
    int npw = wfc_basis->npwk[ik];
    std::complex<double>* sk = new std::complex<double>[npw];
    for (int ipw = 0; ipw < npw; ++ipw)
    {
        sk[ipw] = std::complex<double>(0.0, 0.0);
    }
    return sk;
}

namespace
{
// Independent oracle re-implementing the counter-based hash used by
// psi_base::random_t on the default pw_seed = 0 path, so tests can assert
// exact coefficient values and thereby prove each coefficient depends only
// on (seed, global k-point index, band, polarization, wrapped G-vector
// integer coordinates).
uint64_t oracle_mix64(uint64_t key)
{
    key += 0x9E3779B97F4A7C15ULL;
    key = (key ^ (key >> 30)) * 0xBF58476D1CE4E5B9ULL;
    key = (key ^ (key >> 27)) * 0x94D049BB133111EBULL;
    return key ^ (key >> 31);
}

uint64_t oracle_key(const int seed,
                    const int iktot,
                    const int iw,
                    const int ipol,
                    const int ix,
                    const int iy,
                    const int iz)
{
    uint64_t key = static_cast<uint32_t>(seed);
    key = key * 0x9E3779B97F4A7C15ULL + static_cast<uint32_t>(iktot);
    key = key * 0x9E3779B97F4A7C15ULL + static_cast<uint32_t>(iw);
    key = key * 0x9E3779B97F4A7C15ULL + static_cast<uint32_t>(ipol);
    key = key * 0x9E3779B97F4A7C15ULL + static_cast<uint32_t>(ix);
    key = key * 0x9E3779B97F4A7C15ULL + static_cast<uint32_t>(iy);
    key = key * 0x9E3779B97F4A7C15ULL + static_cast<uint32_t>(iz);
    return key;
}

double oracle_uniform01(const uint64_t key)
{
    return static_cast<double>(oracle_mix64(key) >> 11) * (1.0 / 9007199254740992.0);
}

std::complex<double> oracle_coeff(const int seed,
                                  const int iktot,
                                  const int iw,
                                  const int ipol,
                                  const int ix,
                                  const int iy,
                                  const int iz)
{
    const uint64_t key = oracle_key(seed, iktot, iw, ipol, ix, iy, iz);
    const double rr = oracle_uniform01(key);
    const uint64_t phase_key = key ^ 0xA0761D6478BD642FULL;
    const double arg = 2.0 * M_PI * oracle_uniform01(phase_key);
    return std::complex<double>(rr * std::cos(arg), rr * std::sin(arg));
}
} // namespace

class PsiIntializerUnitTest : public ::testing::Test
{
  public:
    Structure_Factor* p_sf = nullptr;
    ModulePW::PW_Basis_K* p_pw_wfc = nullptr;
    UnitCell* p_ucell = nullptr;
    int lmaxkb = 0;
    std::vector<int> ik2iktot_;
    int nkstot_ = 0;
    int random_seed = 1;

    psi_base<std::complex<double>>* psi_init = nullptr;

    int nbands_ = 1;
    int nspin_ = 1;
    int npol_ = 1;
    bool domag_ = false;
    bool domag_z_ = false;
    std::string orbital_dir_ = "./support/";
    int nqx_ = 100;
    double dq_ = 0.01;
    bool pseudo_mesh_ = false;

  protected:
    void SetUp() override
    {
        // allocate
        this->p_sf = new Structure_Factor();
        this->p_pw_wfc = new ModulePW::PW_Basis_K();
        this->p_ucell = new UnitCell();
        // lattice
        this->p_ucell->a1 = {10.0, 0.0, 0.0};
        this->p_ucell->a2 = {0.0, 10.0, 0.0};
        this->p_ucell->a3 = {0.0, 0.0, 10.0};
        this->p_ucell->lat0 = 1.0;
        this->p_ucell->omega = 1000.0;
        this->p_ucell->latvec.e11 = 10.0;
        this->p_ucell->latvec.e12 = 0.0;
        this->p_ucell->latvec.e13 = 0.0;
        this->p_ucell->latvec.e21 = 0.0;
        this->p_ucell->latvec.e22 = 10.0;
        this->p_ucell->latvec.e23 = 0.0;
        this->p_ucell->latvec.e31 = 0.0;
        this->p_ucell->latvec.e32 = 0.0;
        this->p_ucell->latvec.e33 = 10.0;
        this->p_ucell->GT = this->p_ucell->latvec.Inverse();
        this->p_ucell->G = this->p_ucell->GT.Transpose();
        this->p_ucell->GGT = this->p_ucell->G * this->p_ucell->GT;
        this->p_ucell->tpiba = 2.0 * M_PI / this->p_ucell->lat0;
        this->p_ucell->tpiba2 = this->p_ucell->tpiba * this->p_ucell->tpiba;
        // atom
        // atom properties
        this->p_ucell->nat = 1;
        this->p_ucell->ntype = 1;
        this->p_ucell->atoms = new Atom[1];
        this->p_ucell->set_atom_flag = true;
        this->p_ucell->atoms[0].label = "Si";
        this->p_ucell->atoms[0].mass = 28.0855;
        this->p_ucell->atoms[0].na = 1;
        this->p_ucell->atoms[0].angle1.resize(1, 0.0);
        this->p_ucell->atoms[0].angle2.resize(1, 0.0);
        // atom position
        this->p_ucell->atoms[0].tau.resize(1, {0.0, 0.0, 0.0});
        this->p_ucell->atoms[0].taud.resize(1, {0.25, 0.25, 0.25});
        this->p_ucell->atoms[0].mbl.resize(1, {0, 0, 0});
        // atom pseudopotential
        this->p_ucell->pseudo_fn.shrink_to_fit();
        this->p_ucell->pseudo_fn.resize(1);
        this->p_ucell->pseudo_fn[0] = "Si_NCSR_ONCVPSP_v0.5_dojo.upf";
        this->p_ucell->natomwfc = 4;
        this->p_ucell->atoms[0].ncpp.nchi = 2;
        this->p_ucell->atoms[0].ncpp.els = std::vector<std::string>(2, "");
        this->p_ucell->atoms[0].ncpp.mesh = 11;
        this->p_ucell->atoms[0].ncpp.msh = 11;
        this->p_ucell->atoms[0].ncpp.lmax = 2;

        this->p_ucell->atoms[0].ncpp.rab = std::vector<double>(11, 0.0);
        for (int i = 0; i < 11; ++i)
        {
            this->p_ucell->atoms[0].ncpp.rab[i] = 0.01;
        }

        this->p_ucell->atoms[0].ncpp.r = std::vector<double>(11, 0.0);
        for (int i = 0; i < 11; ++i)
        {
            this->p_ucell->atoms[0].ncpp.r[i] = 0.01 * i;
        }

        this->p_ucell->atoms[0].ncpp.chi.create(2, 11);
        for (int i = 0; i < 2; ++i)
        {
            for (int j = 0; j < 11; ++j)
            {
                this->p_ucell->atoms[0].ncpp.chi(i, j) = 0.01;
            }
        }

        this->p_ucell->atoms[0].ncpp.lchi = std::vector<int>(2, 0);
        this->p_ucell->atoms[0].ncpp.lchi[0] = 0;
        this->p_ucell->atoms[0].ncpp.lchi[1] = 1;
        this->p_ucell->lmax_ppwf = 1;
        this->p_ucell->atoms[0].ncpp.oc = std::vector<double>(2, 0.0);
        this->p_ucell->atoms[0].ncpp.oc[0] = 1.0;
        this->p_ucell->atoms[0].ncpp.oc[1] = 1.0;

        this->p_ucell->atoms[0].ncpp.has_so = false;
        this->p_ucell->atoms[0].ncpp.jchi = std::vector<double>(2, 0.0);
        this->p_ucell->atoms[0].ncpp.jchi[0] = 0.5;
        this->p_ucell->atoms[0].ncpp.jchi[1] = 1.5;

        // atom numerical orbital
        this->p_ucell->lmax = 2;
        p_ucell->orbital_fn.shrink_to_fit();
        p_ucell->orbital_fn.resize(1);
        this->p_ucell->orbital_fn[0] = "Si_gga_8au_60Ry_2s2p1d.orb";
        this->p_ucell->atoms[0].nwl = 2;
        this->p_ucell->atoms[0].l_nchi.resize(3);
        this->p_ucell->atoms[0].l_nchi[0] = 2;
        this->p_ucell->atoms[0].l_nchi[1] = 2;
        this->p_ucell->atoms[0].l_nchi[2] = 1;

        // can support function PW_Basis::getfftixy2is
        this->p_pw_wfc->nks = 1;
        this->p_pw_wfc->npwk_max = 1;
        if (this->p_pw_wfc->npwk != nullptr)
        {
            delete[] this->p_pw_wfc->npwk;
        }

        this->p_pw_wfc->npwk = new int[1];
        this->p_pw_wfc->npwk[0] = 1;
        this->p_pw_wfc->fftnxy = 1;
        this->p_pw_wfc->fftnz = 1;
        this->p_pw_wfc->nst = 1;
        this->p_pw_wfc->nz = 1;
        this->p_pw_wfc->fftny = 1;
        if (this->p_pw_wfc->is2fftixy != nullptr)
        {
            delete[] this->p_pw_wfc->is2fftixy;
        }

        this->p_pw_wfc->is2fftixy = new int[1];
        this->p_pw_wfc->is2fftixy[0] = 0;

        if (this->p_pw_wfc->fftixy2ip != nullptr)
        {
            delete[] this->p_pw_wfc->fftixy2ip;
        }

        this->p_pw_wfc->fftixy2ip = new int[1];
        this->p_pw_wfc->fftixy2ip[0] = 0;
        if (this->p_pw_wfc->igl2isz_k != nullptr)
        {
            delete[] this->p_pw_wfc->igl2isz_k;
        }
        this->p_pw_wfc->igl2isz_k = new int[1];
        this->p_pw_wfc->igl2isz_k[0] = 0;
        if (this->p_pw_wfc->igl2ig_k != nullptr)
        {
            delete[] this->p_pw_wfc->igl2ig_k;
        }
        this->p_pw_wfc->igl2ig_k = new int[1];
        this->p_pw_wfc->igl2ig_k[0] = 0;
        if (this->p_pw_wfc->gcar != nullptr)
        {
            delete[] this->p_pw_wfc->gcar;
        }
        this->p_pw_wfc->gcar = new ModuleBase::Vector3<double>[1];
        this->p_pw_wfc->gcar[0] = {0.0, 0.0, 0.0};
        if (this->p_pw_wfc->gk2 != nullptr)
        {
            delete[] this->p_pw_wfc->gk2;
        }
        this->p_pw_wfc->gk2 = new double[1];
        this->p_pw_wfc->gk2[0] = 0.0;
        this->p_pw_wfc->latvec.e11 = this->p_ucell->latvec.e11;
        this->p_pw_wfc->latvec.e12 = this->p_ucell->latvec.e12;
        this->p_pw_wfc->latvec.e13 = this->p_ucell->latvec.e13;
        this->p_pw_wfc->latvec.e21 = this->p_ucell->latvec.e21;
        this->p_pw_wfc->latvec.e22 = this->p_ucell->latvec.e22;
        this->p_pw_wfc->latvec.e23 = this->p_ucell->latvec.e23;
        this->p_pw_wfc->latvec.e31 = this->p_ucell->latvec.e31;
        this->p_pw_wfc->latvec.e32 = this->p_ucell->latvec.e32;
        this->p_pw_wfc->latvec.e33 = this->p_ucell->latvec.e33;
        this->p_pw_wfc->G = this->p_ucell->G;
        this->p_pw_wfc->GT = this->p_ucell->GT;
        this->p_pw_wfc->GGT = this->p_ucell->GGT;
        this->p_pw_wfc->lat0 = this->p_ucell->lat0;
        this->p_pw_wfc->tpiba = 2.0 * M_PI / this->p_ucell->lat0;
        this->p_pw_wfc->tpiba2 = this->p_pw_wfc->tpiba * this->p_pw_wfc->tpiba;
        if (this->p_pw_wfc->kvec_c != nullptr)
        {
            delete[] this->p_pw_wfc->kvec_c;
        }
        this->p_pw_wfc->kvec_c = new ModuleBase::Vector3<double>[1];
        this->p_pw_wfc->kvec_c[0] = {0.0, 0.0, 0.0};
        if (this->p_pw_wfc->kvec_d != nullptr)
        {
            delete[] this->p_pw_wfc->kvec_d;
        }
        this->p_pw_wfc->kvec_d = new ModuleBase::Vector3<double>[1];
        this->p_pw_wfc->kvec_d[0] = {0.0, 0.0, 0.0};

        this->lmaxkb = 1;

        this->ik2iktot_.resize(1);
        this->ik2iktot_[0] = 0;
        this->nkstot_ = 1;
    }
    void TearDown() override
    {
        delete this->psi_init;
        delete this->p_sf;
        delete this->p_pw_wfc;
        delete this->p_ucell;
    }

    // Rebuild p_pw_wfc with an arbitrary set of plane waves given by their
    // physical (possibly negative) integer Miller coordinates on a 4x4x4
    // grid, so wrap cases (index ngrid/2 + 1 .. ngrid - 1 -> negative) can be
    // exercised. Stick indices are assigned in order of first appearance.
    void setup_pw_grid(const std::vector<std::array<int, 3>>& coords)
    {
        const int ng = static_cast<int>(coords.size());
        const int ngrid = 4;
        delete[] this->p_pw_wfc->npwk;
        delete[] this->p_pw_wfc->is2fftixy;
        delete[] this->p_pw_wfc->fftixy2ip;
        delete[] this->p_pw_wfc->igl2isz_k;
        delete[] this->p_pw_wfc->igl2ig_k;
        delete[] this->p_pw_wfc->gcar;
        delete[] this->p_pw_wfc->gk2;
        this->p_pw_wfc->nx = ngrid;
        this->p_pw_wfc->ny = ngrid;
        this->p_pw_wfc->nz = ngrid;
        this->p_pw_wfc->fftny = ngrid;
        this->p_pw_wfc->fftnxy = ngrid * ngrid;
        this->p_pw_wfc->fftnz = ngrid;
        this->p_pw_wfc->npwk_max = ng;
        this->p_pw_wfc->npwk = new int[1];
        this->p_pw_wfc->npwk[0] = ng;
        this->p_pw_wfc->igl2isz_k = new int[ng];
        this->p_pw_wfc->igl2ig_k = new int[ng];
        this->p_pw_wfc->gcar = new ModuleBase::Vector3<double>[ng];
        this->p_pw_wfc->gk2 = new double[ng];
        std::map<int, int> stick_of_ixy;
        std::vector<int> ixy_of_stick;
        for (int ig = 0; ig < ng; ++ig)
        {
            const int ix = coords[ig][0] < 0 ? coords[ig][0] + ngrid : coords[ig][0];
            const int iy = coords[ig][1] < 0 ? coords[ig][1] + ngrid : coords[ig][1];
            const int iz = coords[ig][2] < 0 ? coords[ig][2] + ngrid : coords[ig][2];
            const int ixy = ix * ngrid + iy;
            if (stick_of_ixy.count(ixy) == 0)
            {
                stick_of_ixy[ixy] = static_cast<int>(ixy_of_stick.size());
                ixy_of_stick.push_back(ixy);
            }
            const int is = stick_of_ixy[ixy];
            this->p_pw_wfc->igl2isz_k[ig] = is * ngrid + iz;
            this->p_pw_wfc->igl2ig_k[ig] = ig;
            this->p_pw_wfc->gcar[ig] = ModuleBase::Vector3<double>(coords[ig][0], coords[ig][1], coords[ig][2]);
            this->p_pw_wfc->gk2[ig] = 0.0;
        }
        const int nst = static_cast<int>(ixy_of_stick.size());
        this->p_pw_wfc->nst = nst;
        this->p_pw_wfc->is2fftixy = new int[nst];
        this->p_pw_wfc->fftixy2ip = new int[nst];
        for (int is = 0; is < nst; ++is)
        {
            this->p_pw_wfc->is2fftixy[is] = ixy_of_stick[is];
            this->p_pw_wfc->fftixy2ip[is] = 0;
        }
    }
};

TEST_F(PsiIntializerUnitTest, ConstructorRandom)
{
    this->psi_init = new psi_init_random<std::complex<double>>();
    EXPECT_EQ("random", this->psi_init->method());
}

TEST_F(PsiIntializerUnitTest, ConstructorAtomic)
{
    this->psi_init = new psi_init_atomic<std::complex<double>>();
    EXPECT_EQ("atomic", this->psi_init->method());
}

TEST_F(PsiIntializerUnitTest, ConstructorAtomicRandom)
{
    this->psi_init = new psi_init_atomic_random<std::complex<double>>();
    EXPECT_EQ("atomic+random", this->psi_init->method());
}

TEST_F(PsiIntializerUnitTest, ConstructorNao)
{
    this->psi_init = new psi_init_nao<std::complex<double>>();
    EXPECT_EQ("nao", this->psi_init->method());
}

TEST_F(PsiIntializerUnitTest, ConstructorNaoRandom)
{
    this->psi_init = new psi_init_nao_random<std::complex<double>>();
    EXPECT_EQ("nao+random", this->psi_init->method());
}

TEST_F(PsiIntializerUnitTest, CastToT)
{
    this->psi_init = new psi_init_random<std::complex<double>>();
    std::complex<double> cd = {1.0, 2.0};
    std::complex<float> cf = {1.0, 2.0};
    double d = 1.0;
    float f = 1.0;
    EXPECT_EQ(this->psi_init->template cast_to_T<std::complex<double>>(cd), cd);
    EXPECT_EQ(this->psi_init->template cast_to_T<std::complex<float>>(cd), cf);
    EXPECT_EQ(this->psi_init->template cast_to_T<double>(cd), d);
    EXPECT_EQ(this->psi_init->template cast_to_T<float>(cd), f);
}

TEST_F(PsiIntializerUnitTest, CalPsigRandom)
{
    // the counter-based (hash) generator is used for the default pw_seed = 0
    this->random_seed = 0;
    this->psi_init = new psi_init_random<std::complex<double>>();
    this->psi_init->initialize(this->p_sf,
                               this->p_pw_wfc,
                               this->p_ucell,
                               this->ik2iktot_,
                               this->random_seed,
                               GlobalV::MY_RANK,
                               this->npol_,
                               this->nbands_);
    this->psi_init->tabulate();
    const int nbands_start = this->psi_init->nbands_start();
    const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
    psi::Psi<std::complex<double>>* psi = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi->get_pointer(), 0);
    // reference value produced by the counter-based (hash) random generator:
    // coefficient of (pw_seed=0, iktot=0, band=0, ipol=0, G=(0,0,0)), gk2=0
    EXPECT_NEAR(-0.07771228930698396, psi->operator()(0, 0, 0).real(), 1e-12);
    delete psi;
}

TEST_F(PsiIntializerUnitTest, CalPsigRandomSeedOneLegacy)
{
    // an explicit pw_seed > 0 keeps the legacy seeded generator: results must
    // be deterministic across calls and non-zero (regression coverage for the
    // byte-compatible legacy path; exact values are covered by the
    // integration reference data of seeded tests)
    this->random_seed = 1;
    this->psi_init = new psi_init_random<std::complex<double>>();
    this->psi_init->initialize(this->p_sf,
                               this->p_pw_wfc,
                               this->p_ucell,
                               this->ik2iktot_,
                               this->random_seed,
                               0,
                               this->npol_,
                               this->nbands_);
    this->psi_init->tabulate();
    const int nbands_start = this->psi_init->nbands_start();
    const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
    psi::Psi<std::complex<double>>* psi_first
        = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi_first->get_pointer(), 0);
    psi::Psi<std::complex<double>>* psi_second
        = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi_second->get_pointer(), 0);
    bool all_equal = true;
    bool any_nonzero = false;
    for (int ib = 0; ib < nbasis; ++ib)
    {
        all_equal = all_equal && (psi_first->operator()(0, 0, ib) == psi_second->operator()(0, 0, ib));
        any_nonzero = any_nonzero || (std::abs(psi_first->operator()(0, 0, ib)) > 0.0);
    }
    EXPECT_TRUE(all_equal);
    EXPECT_TRUE(any_nonzero);
    delete psi_first;
    delete psi_second;
}

TEST_F(PsiIntializerUnitTest, CalPsigRandomWrappedCoordinates)
{
    // Physical integer coordinates on the 4x4x4 grid set up by setup_pw_grid.
    // Entries with a coordinate of -1 exercise the wrap path: the stored
    // non-negative index 3 must be wrapped back to -1 before hashing.
    const std::vector<std::array<int, 3>> coords = {{{0, 0, 0},
                                                     {0, 0, 1},
                                                     {0, 0, 2},
                                                     {0, 0, -1},
                                                     {0, 1, 0},
                                                     {1, 0, 0},
                                                     {-1, 0, 0},
                                                     {0, -1, 0},
                                                     {0, -1, -1}}};
    // the hash oracle below describes the default pw_seed = 0 generator
    this->random_seed = 0;
    this->setup_pw_grid(coords);
    this->psi_init = new psi_init_random<std::complex<double>>();
    this->psi_init->initialize(this->p_sf,
                               this->p_pw_wfc,
                               this->p_ucell,
                               this->ik2iktot_,
                               this->random_seed,
                               GlobalV::MY_RANK,
                               this->npol_,
                               this->nbands_);
    this->psi_init->tabulate();
    const int nbands_start = this->psi_init->nbands_start();
    const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
    psi::Psi<std::complex<double>>* psi = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi->get_pointer(), 0);
    for (int ig = 0; ig < static_cast<int>(coords.size()); ++ig)
    {
        const std::complex<double> expect = oracle_coeff(this->random_seed,
                                                         0,
                                                         0,
                                                         0,
                                                         coords[ig][0],
                                                         coords[ig][1],
                                                         coords[ig][2]);
        EXPECT_NEAR(expect.real(), psi->operator()(0, 0, ig).real(), 1e-12);
        EXPECT_NEAR(expect.imag(), psi->operator()(0, 0, ig).imag(), 1e-12);
    }
    delete psi;
}

TEST_F(PsiIntializerUnitTest, CalPsigRandomOrderingInvariant)
{
    // Two bases holding the same global G-vector set in different storage
    // orders (as different MPI partitions would) must produce identical
    // coefficients for identical coordinates.
    const std::vector<std::array<int, 3>> coords_a = {{{0, 0, 0}, {0, 0, 1}, {0, 0, -1}}};
    const std::vector<std::array<int, 3>> coords_b = {{{0, 0, -1}, {0, 0, 1}, {0, 0, 0}}};
    // the layout-invariant hash generator is the default pw_seed = 0 path
    this->random_seed = 0;
    std::vector<std::complex<double>> coeff_a;
    std::vector<std::complex<double>> coeff_b;
    const std::vector<std::array<int, 3>>* grids[2] = {&coords_a, &coords_b};
    std::vector<std::complex<double>>* results[2] = {&coeff_a, &coeff_b};
    for (int igrid = 0; igrid < 2; ++igrid)
    {
        this->setup_pw_grid(*grids[igrid]);
        delete this->psi_init;
        this->psi_init = new psi_init_random<std::complex<double>>();
        this->psi_init->initialize(this->p_sf,
                                   this->p_pw_wfc,
                                   this->p_ucell,
                                   this->ik2iktot_,
                                   this->random_seed,
                                   GlobalV::MY_RANK,
                                   this->npol_,
                                   this->nbands_);
        this->psi_init->tabulate();
        const int nbands_start = this->psi_init->nbands_start();
        const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
        psi::Psi<std::complex<double>>* psi
            = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
        this->psi_init->init_psig(psi->get_pointer(), 0);
        results[igrid]->resize(grids[igrid]->size());
        for (int ig = 0; ig < static_cast<int>(grids[igrid]->size()); ++ig)
        {
            results[igrid]->at(ig) = psi->operator()(0, 0, ig);
        }
        delete psi;
    }
    // coords_b is the reverse of coords_a: element i in b pairs with
    // element (size-1-i) in a when the physical coordinates match.
    for (int i = 0; i < static_cast<int>(coords_a.size()); ++i)
    {
        const int j = static_cast<int>(coords_a.size()) - 1 - i;
        EXPECT_EQ(coeff_a[i], coeff_b[j]);
    }
}

TEST_F(PsiIntializerUnitTest, CalPsigRandomSeedZero)
{
    this->random_seed = 0;
    this->psi_init = new psi_init_random<std::complex<double>>();
    this->psi_init->initialize(this->p_sf,
                               this->p_pw_wfc,
                               this->p_ucell,
                               this->ik2iktot_,
                               this->random_seed,
                               GlobalV::MY_RANK,
                               this->npol_,
                               this->nbands_);
    this->psi_init->tabulate();
    const int nbands_start = this->psi_init->nbands_start();
    const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
    psi::Psi<std::complex<double>>* psi_first
        = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi_first->get_pointer(), 0);
    psi::Psi<std::complex<double>>* psi_second
        = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi_second->get_pointer(), 0);
    // The default seed 0 must be a plain deterministic seed: bitwise
    // reproducible across calls and equal to the hash oracle at seed 0,
    // distinct from the seed-1 stream.
    EXPECT_EQ(psi_first->operator()(0, 0, 0), psi_second->operator()(0, 0, 0));
    const std::complex<double> expect0 = oracle_coeff(0, 0, 0, 0, 0, 0, 0);
    const std::complex<double> expect1 = oracle_coeff(1, 0, 0, 0, 0, 0, 0);
    EXPECT_NEAR(expect0.real(), psi_first->operator()(0, 0, 0).real(), 1e-12);
    EXPECT_NEAR(expect0.imag(), psi_first->operator()(0, 0, 0).imag(), 1e-12);
    EXPECT_NE(expect0, expect1);
    EXPECT_NE(expect1.real(), psi_first->operator()(0, 0, 0).real());
    delete psi_first;
    delete psi_second;
}

TEST_F(PsiIntializerUnitTest, CalPsigRandomNpol2)
{
    // npol = 2 must draw independent hashes for the two polarization
    // components of the same band.
    this->random_seed = 0;
    this->nspin_ = 4;
    this->npol_ = 2;
    this->psi_init = new psi_init_random<std::complex<double>>();
    this->psi_init->initialize(this->p_sf,
                               this->p_pw_wfc,
                               this->p_ucell,
                               this->ik2iktot_,
                               this->random_seed,
                               GlobalV::MY_RANK,
                               this->npol_,
                               this->nbands_);
    this->psi_init->tabulate();
    const int nbands_start = this->psi_init->nbands_start();
    const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
    psi::Psi<std::complex<double>>* psi = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi->get_pointer(), 0);
    const std::complex<double> expect_ipol0 = oracle_coeff(this->random_seed, 0, 0, 0, 0, 0, 0);
    const std::complex<double> expect_ipol1 = oracle_coeff(this->random_seed, 0, 0, 1, 0, 0, 0);
    EXPECT_NEAR(expect_ipol0.real(), psi->operator()(0, 0, 0).real(), 1e-12);
    EXPECT_NEAR(expect_ipol0.imag(), psi->operator()(0, 0, 0).imag(), 1e-12);
    EXPECT_NEAR(expect_ipol1.real(), psi->operator()(0, 0, 1).real(), 1e-12);
    EXPECT_NEAR(expect_ipol1.imag(), psi->operator()(0, 0, 1).imag(), 1e-12);
    EXPECT_NE(psi->operator()(0, 0, 0), psi->operator()(0, 0, 1));
    delete psi;
}

TEST_F(PsiIntializerUnitTest, CalPsigAtomic)
{
    psi_init_atomic<std::complex<double>>* atomic_initer = new psi_init_atomic<std::complex<double>>();
    atomic_initer->prepare_params(this->nqx_,
                                  this->dq_,
                                  this->nspin_,
                                  this->domag_,
                                  this->domag_z_,
                                  this->pseudo_mesh_,
                                  this->lmaxkb);
    this->psi_init = atomic_initer;
    this->psi_init->initialize(this->p_sf,
                               this->p_pw_wfc,
                               this->p_ucell,
                               this->ik2iktot_,
                               this->random_seed,
                               GlobalV::MY_RANK,
                               this->npol_,
                               this->nbands_);
    this->psi_init->tabulate();
    const int nbands_start = this->psi_init->nbands_start();
    const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
    psi::Psi<std::complex<double>>* psi = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi->get_pointer(), 0);
    EXPECT_NEAR(0, psi->operator()(0, 0, 0).real(), 1e-12);
    delete psi;
}

TEST_F(PsiIntializerUnitTest, CalPsigAtomicSoc)
{
    int nspin_save = this->nspin_;
    int npol_save = this->npol_;
    this->nspin_ = 4;
    this->npol_ = 2;
    this->p_ucell->atoms[0].ncpp.has_so = false;
    this->p_ucell->natomwfc *= 2;
    psi_init_atomic<std::complex<double>>* atomic_initer = new psi_init_atomic<std::complex<double>>();
    atomic_initer->prepare_params(this->nqx_,
                                  this->dq_,
                                  this->nspin_,
                                  this->domag_,
                                  this->domag_z_,
                                  this->pseudo_mesh_,
                                  this->lmaxkb);
    this->psi_init = atomic_initer;
    this->psi_init->initialize(this->p_sf,
                               this->p_pw_wfc,
                               this->p_ucell,
                               this->ik2iktot_,
                               this->random_seed,
                               GlobalV::MY_RANK,
                               this->npol_,
                               this->nbands_);
    this->psi_init->tabulate();
    const int nbands_start = this->psi_init->nbands_start();
    const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
    psi::Psi<std::complex<double>>* psi = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi->get_pointer(), 0);
    EXPECT_NEAR(0, psi->operator()(0, 0, 0).real(), 1e-12);
    this->nspin_ = nspin_save;
    this->npol_ = npol_save;
    this->p_ucell->atoms[0].ncpp.has_so = false;
    this->p_ucell->natomwfc /= 2;
    delete psi;
}

TEST_F(PsiIntializerUnitTest, CalPsigAtomicSocHasSo)
{
    int nspin_save = this->nspin_;
    int npol_save = this->npol_;
    this->nspin_ = 4;
    this->npol_ = 2;
    this->p_ucell->atoms[0].ncpp.has_so = true;
    this->p_ucell->natomwfc *= 2;
    psi_init_atomic<std::complex<double>>* atomic_initer = new psi_init_atomic<std::complex<double>>();
    atomic_initer->prepare_params(this->nqx_,
                                  this->dq_,
                                  this->nspin_,
                                  this->domag_,
                                  this->domag_z_,
                                  this->pseudo_mesh_,
                                  this->lmaxkb);
    this->psi_init = atomic_initer;
    this->psi_init->initialize(this->p_sf,
                               this->p_pw_wfc,
                               this->p_ucell,
                               this->ik2iktot_,
                               this->random_seed,
                               GlobalV::MY_RANK,
                               this->npol_,
                               this->nbands_);
    this->psi_init->tabulate();
    const int nbands_start = this->psi_init->nbands_start();
    const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
    psi::Psi<std::complex<double>>* psi = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi->get_pointer(), 0);
    EXPECT_NEAR(0, psi->operator()(0, 0, 0).real(), 1e-12);
    this->nspin_ = nspin_save;
    this->npol_ = npol_save;
    this->p_ucell->atoms[0].ncpp.has_so = false;
    this->p_ucell->natomwfc /= 2;
    delete psi;
}

TEST_F(PsiIntializerUnitTest, CalPsigAtomicRandom)
{
    psi_init_atomic_random<std::complex<double>>* atomic_rand_initer
        = new psi_init_atomic_random<std::complex<double>>();
    atomic_rand_initer->prepare_params(this->nqx_,
                                       this->dq_,
                                       this->nspin_,
                                       this->domag_,
                                       this->domag_z_,
                                       this->pseudo_mesh_,
                                       this->lmaxkb);
    this->psi_init = atomic_rand_initer;
    this->psi_init->initialize(this->p_sf,
                               this->p_pw_wfc,
                               this->p_ucell,
                               this->ik2iktot_,
                               this->random_seed,
                               GlobalV::MY_RANK,
                               this->npol_,
                               this->nbands_);
    this->psi_init->tabulate();
    const int nbands_start = this->psi_init->nbands_start();
    const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
    psi::Psi<std::complex<double>>* psi = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi->get_pointer(), 0);
    EXPECT_NEAR(0, psi->operator()(0, 0, 0).real(), 1e-12);
    delete psi;
}

TEST_F(PsiIntializerUnitTest, CalPsigNao)
{
    psi_init_nao<std::complex<double>>* nao_initer = new psi_init_nao<std::complex<double>>();
    nao_initer->prepare_params(this->nqx_, this->dq_, this->nspin_, this->orbital_dir_);
    this->psi_init = nao_initer;
    this->psi_init->initialize(this->p_sf,
                               this->p_pw_wfc,
                               this->p_ucell,
                               this->ik2iktot_,
                               this->random_seed,
                               GlobalV::MY_RANK,
                               this->npol_,
                               this->nbands_);
    this->psi_init->tabulate();
    const int nbands_start = this->psi_init->nbands_start();
    const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
    psi::Psi<std::complex<double>>* psi = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi->get_pointer(), 0);
    EXPECT_NEAR(0, psi->operator()(0, 0, 0).real(), 1e-12);
    delete psi;
}

TEST_F(PsiIntializerUnitTest, CalPsigNaoRandom)
{
    psi_init_nao_random<std::complex<double>>* nao_rand_initer = new psi_init_nao_random<std::complex<double>>();
    nao_rand_initer->prepare_params(this->nqx_, this->dq_, this->nspin_, this->orbital_dir_);
    this->psi_init = nao_rand_initer;
    this->psi_init->initialize(this->p_sf,
                               this->p_pw_wfc,
                               this->p_ucell,
                               this->ik2iktot_,
                               this->random_seed,
                               GlobalV::MY_RANK,
                               this->npol_,
                               this->nbands_);
    this->psi_init->tabulate();
    const int nbands_start = this->psi_init->nbands_start();
    const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
    psi::Psi<std::complex<double>>* psi = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi->get_pointer(), 0);
    EXPECT_NEAR(0, psi->operator()(0, 0, 0).real(), 1e-12);
    delete psi;
}

TEST_F(PsiIntializerUnitTest, CalPsigNaoSoc)
{
    int nspin_save = this->nspin_;
    int npol_save = this->npol_;
    this->nspin_ = 4;
    this->npol_ = 2;
    this->p_ucell->atoms[0].ncpp.has_so = false;
    psi_init_nao<std::complex<double>>* nao_initer = new psi_init_nao<std::complex<double>>();
    nao_initer->prepare_params(this->nqx_, this->dq_, this->nspin_, this->orbital_dir_);
    this->psi_init = nao_initer;
    this->psi_init->initialize(this->p_sf,
                               this->p_pw_wfc,
                               this->p_ucell,
                               this->ik2iktot_,
                               this->random_seed,
                               GlobalV::MY_RANK,
                               this->npol_,
                               this->nbands_);
    this->psi_init->tabulate();
    const int nbands_start = this->psi_init->nbands_start();
    const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
    psi::Psi<std::complex<double>>* psi = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi->get_pointer(), 0);
    EXPECT_NEAR(0, psi->operator()(0, 0, 0).real(), 1e-12);
    this->nspin_ = nspin_save;
    this->npol_ = npol_save;
    delete psi;
}

TEST_F(PsiIntializerUnitTest, CalPsigNaoSocHasSo)
{
    int nspin_save = this->nspin_;
    int npol_save = this->npol_;
    this->nspin_ = 4;
    this->npol_ = 2;
    this->p_ucell->atoms[0].ncpp.has_so = true;
    psi_init_nao<std::complex<double>>* nao_initer = new psi_init_nao<std::complex<double>>();
    nao_initer->prepare_params(this->nqx_, this->dq_, this->nspin_, this->orbital_dir_);
    this->psi_init = nao_initer;
    this->psi_init->initialize(this->p_sf,
                               this->p_pw_wfc,
                               this->p_ucell,
                               this->ik2iktot_,
                               this->random_seed,
                               GlobalV::MY_RANK,
                               this->npol_,
                               this->nbands_);
    this->psi_init->tabulate();
    const int nbands_start = this->psi_init->nbands_start();
    const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
    psi::Psi<std::complex<double>>* psi = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi->get_pointer(), 0);
    EXPECT_NEAR(0, psi->operator()(0, 0, 0).real(), 1e-12);
    this->nspin_ = nspin_save;
    this->npol_ = npol_save;
    delete psi;
}

TEST_F(PsiIntializerUnitTest, CalPsigNaoSocHasSoDOMAG)
{
    int nspin_save = this->nspin_;
    int npol_save = this->npol_;
    this->nspin_ = 4;
    this->npol_ = 2;
    this->p_ucell->atoms[0].ncpp.has_so = true;
    psi_init_nao<std::complex<double>>* nao_initer = new psi_init_nao<std::complex<double>>();
    nao_initer->prepare_params(this->nqx_, this->dq_, this->nspin_, this->orbital_dir_);
    this->psi_init = nao_initer;
    this->psi_init->initialize(this->p_sf,
                               this->p_pw_wfc,
                               this->p_ucell,
                               this->ik2iktot_,
                               this->random_seed,
                               GlobalV::MY_RANK,
                               this->npol_,
                               this->nbands_);
    this->psi_init->tabulate();
    const int nbands_start = this->psi_init->nbands_start();
    const int nbasis = this->p_pw_wfc->npwk_max * this->npol_;
    psi::Psi<std::complex<double>>* psi = new psi::Psi<std::complex<double>>(1, nbands_start, nbasis, nbasis, true);
    this->psi_init->init_psig(psi->get_pointer(), 0);
    EXPECT_NEAR(0, psi->operator()(0, 0, 0).real(), 1e-12);
    this->nspin_ = nspin_save;
    this->npol_ = npol_save;
    delete psi;
}

int main(int argc, char** argv)
{

#ifdef __MPI
    MPI_Init(&argc, &argv);
    MPI_Comm_size(MPI_COMM_WORLD, &GlobalV::NPROC);
    MPI_Comm_rank(MPI_COMM_WORLD, &GlobalV::MY_RANK);
#endif

    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();

#ifdef __MPI
    MPI_Finalize();
#endif

    return result;
}
