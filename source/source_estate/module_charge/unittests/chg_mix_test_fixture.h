#ifndef ABACUS_CHG_MIX_TEST_FIXTURE_H
#define ABACUS_CHG_MIX_TEST_FIXTURE_H

#include "source_basis/module_pw/pw_basis_sup.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_mix.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "gtest/gtest.h"

#include <complex>
#include <vector>

class ChargeMixingTest : public ::testing::Test
{
  public:
    UnitCell ucell;
    ChargeMixingTest()
    {
        // Init pw_basis
        const ModuleBase::Matrix3 lattice(1, 0, 0, 0, 1, 0, 0, 0, 1);
        pw_basis.initgrids(4, lattice, 20);
        pw_basis.initparameters(false, 20);
        pw_basis.setuptransform();
        pw_basis.collect_local_pw();
        pw_dbasis.initgrids(4, lattice, 40);
        pw_dbasis.initparameters(false, 40);
        pw_dbasis.setuptransform(&pw_basis);
        pw_dbasis.collect_local_pw();
        // default mixing parameters
        cfg.mixing_mode = "broyden";
        cfg.mixing_beta = 0.8;
        cfg.mixing_ndim = 8;
        cfg.mixing_gg0 = 1.0;
        cfg.mixing_tau = false;
        cfg.mixing_beta_mag = 1.6;
        cfg.mixing_gg0_mag = 0.0;
        cfg.mixing_gg0_min = 0.1;
        cfg.mixing_angle = -10.0;
        cfg.mixing_dmr = false;
        // the remaining fields are runtime globals the tests steer per case;
        // seed them with the Input_para / System_para defaults
        cfg.nspin = 1;
        cfg.scf_thr_type = -1;
        cfg.double_grid = false;
        cfg.gamma_only_pw = false;
        cfg.domag = false;
        cfg.domag_z = false;
        cfg.scf_nmax = 100;
        ucell.omega = 1.0;
        ucell.tpiba = 1.0;
    }
    ModulePW::PW_Basis pw_basis;
    ModulePW::PW_Basis_Sup pw_dbasis;
    Charge charge;

    /// The mixing configuration under test. The production mixing code takes
    /// this snapshot explicitly rather than reading any global, so the fixture
    /// owns it outright instead of staging values in the parameter singleton;
    /// each case amends the fields it cares about and hands it to set_mixing().
    MixingConfig cfg{};

    /// Backing storage for the Charge views under test. charge.cpp is not one
    /// of this target's sources, so Charge::allocate() is unavailable here and
    /// the fixture supplies the buffers itself, pointing the public
    /// rho/rhog/kin_r views at them with the same is*nrxx (resp. is*npw)
    /// stride allocate() would lay out. Owning them as vectors also means the
    /// fixture cleans up after itself.
    std::vector<double> buf_rho;
    std::vector<double> buf_rho_save;
    std::vector<double> buf_kin_r;
    std::vector<double> buf_kin_r_save;
    std::vector<std::complex<double>> buf_rhog;
    std::vector<std::complex<double>> buf_rhog_save;
    std::vector<double *> ptr_rho;
    std::vector<double *> ptr_rho_save;
    std::vector<double *> ptr_kin_r;
    std::vector<double *> ptr_kin_r_save;
    std::vector<std::complex<double> *> ptr_rhog;
    std::vector<std::complex<double> *> ptr_rhog_save;

    void wire_charge(
        const int nspin,
        const int nrxx,
        const int npw,
        const bool kin_den)
    {
        buf_rho.assign(nspin * nrxx, 0.0);
        buf_rho_save.assign(nspin * nrxx, 0.0);
        buf_rhog.assign(nspin * npw, std::complex<double>(0.0, 0.0));
        buf_rhog_save.assign(nspin * npw, std::complex<double>(0.0, 0.0));
        ptr_rho.resize(nspin);
        ptr_rho_save.resize(nspin);
        ptr_rhog.resize(nspin);
        ptr_rhog_save.resize(nspin);
        for (int is = 0; is < nspin; is++)
        {
            ptr_rho[is] = buf_rho.data() + is * nrxx;
            ptr_rho_save[is] = buf_rho_save.data() + is * nrxx;
            ptr_rhog[is] = buf_rhog.data() + is * npw;
            ptr_rhog_save[is] = buf_rhog_save.data() + is * npw;
        }
        charge.rho = ptr_rho.data();
        charge.rho_save = ptr_rho_save.data();
        charge.rhog = ptr_rhog.data();
        charge.rhog_save = ptr_rhog_save.data();
        if (kin_den)
        {
            buf_kin_r.assign(nspin * nrxx, 0.0);
            buf_kin_r_save.assign(nspin * nrxx, 0.0);
            ptr_kin_r.resize(nspin);
            ptr_kin_r_save.resize(nspin);
            for (int is = 0; is < nspin; is++)
            {
                ptr_kin_r[is] = buf_kin_r.data() + is * nrxx;
                ptr_kin_r_save[is] = buf_kin_r_save.data() + is * nrxx;
            }
            charge.kin_r = ptr_kin_r.data();
            charge.kin_r_save = ptr_kin_r_save.data();
        }
    }

    // mixing_tau is only honoured when the functional actually carries a
    // kinetic energy density, which set_mixing's callers fold in. Cases flip
    // XC_Functional::set_ked_flag() around, so apply it at hand-off time.
    MixingConfig make_cfg()
    {
        MixingConfig out = cfg;
        out.mixing_tau = cfg.mixing_tau && XC_Functional::get_ked_flag();
        return out;
    }

    // Re-sync the runtime globals (nspin/scf_thr_type/gamma_only_pw/domag/domag_z)
    // into an already-configured Charge_Mixing. Cases mutate them after
    // set_mixing to steer the residual/inner-product branches, and the object
    // reads them from its own snapshot, so the test must push the new values in
    // without disturbing the mixing history that init_mixing() built.
    void sync_cfg(Charge_Mixing &cm)
    {
        MixingConfig cur = cm.get_mixing_config();
        cur.nspin = cfg.nspin;
        cur.scf_thr_type = cfg.scf_thr_type;
        cur.gamma_only_pw = cfg.gamma_only_pw;
        cur.domag = cfg.domag;
        cur.domag_z = cfg.domag_z;
        cm.set_mixing_config(cur);
    }
};

#endif // ABACUS_CHG_MIX_TEST_FIXTURE_H
