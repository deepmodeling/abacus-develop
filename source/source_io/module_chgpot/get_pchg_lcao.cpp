#include "get_pchg_lcao.h"

#include "source_estate/module_charge/chg_symm.h"
#include "source_estate/module_dm/dm_from_psi.h"
#include "source_hamilt/module_gint/gint_interface.h"
#include "source_io/module_output/cube_io.h"

#include <algorithm>
#include <cassert>

Get_pchg_lcao::Get_pchg_lcao(const psi::Psi<double>& psi, const Parallel_Orbitals& para_orb, const int nspin)
    : psi_gamma_(&psi), psi_k_(nullptr), para_orb_(para_orb), nspin_(nspin), nbands_(para_orb.get_wfc_global_nbands())
{
}

Get_pchg_lcao::Get_pchg_lcao(const psi::Psi<std::complex<double>>& psi, const Parallel_Orbitals& para_orb, const int nspin)
    : psi_gamma_(nullptr), psi_k_(&psi), para_orb_(para_orb), nspin_(nspin), nbands_(para_orb.get_wfc_global_nbands())
{
}

// For gamma_only
void Get_pchg_lcao::begin_gamma(const UnitCell& ucell,
                                const Parallel_Grid& pgrid,
                                const Grid_Driver& grid_driver,
                                const std::vector<int>& out_pchg,
                                const int istep,
                                const std::string& global_out_dir,
                                std::ofstream& ofs_running)
{
    ModuleBase::TITLE("Get_pchg_lcao", "begin");

    std::cout << " Calculate |psi(i)|^2 for selected electronic states (gamma only)." << std::endl;

    prepare_get_pchg(ofs_running);

    assert(psi_gamma_ != nullptr);
    const int nrxx = pgrid.get_nrxx();
    const int precision = 11;
    const std::vector<int> bands_picked = select_bands(out_pchg);

    // LCAO output uses one global process pool after diagonalization.
    // Each spin component is accumulated independently on the distributed real-space grid.
    std::vector<std::vector<double>> rho(nspin_, std::vector<double>(nrxx));
    std::vector<double*> rho_pointers(nspin_);
    for (int is = 0; is < nspin_; ++is)
    {
        rho_pointers[is] = rho[is].data();
    }
    for (int ib = 0; ib < nbands_; ++ib)
    {
        if (!bands_picked[ib])
        {
            continue;
        }

        // Build a complete one-particle state instead of reusing its SCF occupation.
        ModuleBase::matrix state_weights(nspin_, nbands_);
        const double spin_degeneracy = nspin_ == 1 ? 2.0 : 1.0;
        for (int is = 0; is < nspin_; ++is)
        {
            state_weights(is, ib) = spin_degeneracy;
        }

        // Construct a band-resolved density matrix before evaluating its density on the grid.
        module_dm::DensityMatrix<double, double> DM(&para_orb_, nspin_);
        module_dm::dm_from_psi(&para_orb_, state_weights, *psi_gamma_, DM);

        for (int is = 0; is < nspin_; ++is)
        {
            std::fill(rho[is].begin(), rho[is].end(), 0.0);
        }

        DM.init_dmr(&grid_driver, &ucell);
        DM.cal_dmr(-1);
        ModuleGint::cal_gint_rho(DM.get_dmr_vec(), nspin_, rho_pointers.data());

        for (int is = 0; is < nspin_; ++is)
        {
            std::stringstream ssc;
            ssc << global_out_dir << "pchgi" << ib + 1 << "s" << is + 1 << ".cube";

            const std::string desc_pchg = ModuleIO::make_data_desc("Partial charge", "Partial magnetization m", is, nspin_);

            ModuleIO::write_vdata_palgrid(pgrid, rho[is].data(), is, nspin_, istep, ssc.str(), 0.0, &ucell, precision, 0, false, false, false, ofs_running, desc_pchg);
        }
    }
}

// For multi-k
void Get_pchg_lcao::begin_k(const ModulePW::PW_Basis& rho_pw,
                            UnitCell& ucell,
                            const Parallel_Grid& pgrid,
                            const Grid_Driver& grid_driver,
                            const K_Vectors& kv,
                            const std::vector<int>& out_pchg,
                            const bool if_separate_k,
                            const int istep,
                            const std::string& global_out_dir,
                            std::ofstream& ofs_running)
{
    ModuleBase::TITLE("Get_pchg_lcao", "begin");

    std::cout << " Calculate |psi(i)|^2 for selected electronic states (multi-k)." << std::endl;

    prepare_get_pchg(ofs_running);

    assert(psi_k_ != nullptr);
    assert(pgrid.get_nrxx() == rho_pw.nrxx);
    const int nrxx = pgrid.get_nrxx();
    const int precision = 11;
    const std::vector<int> bands_picked = select_bands(out_pchg);

    // LCAO k-point parallelism is temporary; output uses the restored global layout.
    std::vector<std::vector<double>> rho(nspin_, std::vector<double>(nrxx));
    std::vector<double*> rho_pointers(nspin_);
    for (int is = 0; is < nspin_; ++is)
    {
        rho_pointers[is] = rho[is].data();
    }

    // A single-k density is not generally invariant under the full crystal symmetry group.
    const bool needs_symmetry = !if_separate_k && ModuleSymmetry::Symmetry::symm_flag == 1;
    std::vector<std::vector<std::complex<double>>> rhog;
    std::vector<std::complex<double>*> rhog_pointers;
    if (needs_symmetry)
    {
        rhog.resize(nspin_, std::vector<std::complex<double>>(rho_pw.npw));
        rhog_pointers.resize(nspin_);
        for (int is = 0; is < nspin_; ++is)
        {
            rhog_pointers[is] = rhog[is].data();
        }
    }
    for (int ib = 0; ib < nbands_; ++ib)
    {
        if (!bands_picked[ib])
        {
            continue;
        }

        // Separate-k output uses a full state, while merged output retains Brillouin-zone weights.
        ModuleBase::matrix state_weights(kv.get_nks(), nbands_);
        const double spin_degeneracy = nspin_ == 1 ? 2.0 : 1.0;
        for (int ik = 0; ik < kv.get_nks(); ++ik)
        {
            state_weights(ik, ib) = if_separate_k ? spin_degeneracy : kv.wk[ik];
        }

        // Collinear spin channels are stored as two k blocks; spinors use one block per k point.
        const int nspin_dm = nspin_ == 2 ? 2 : 1;
        const int nk_output = kv.get_nks() / nspin_dm;
        module_dm::DensityMatrix<std::complex<double>, double> DM(&para_orb_, nspin_dm, kv.kvec_d, nk_output, nspin_);
        module_dm::dm_from_psi(&para_orb_, state_weights, *psi_k_, DM);

        if (if_separate_k)
        {
            // Write each physical k point separately.
            for (int ik = 0; ik < nk_output; ++ik)
            {
                for (int is = 0; is < nspin_; ++is)
                {
                    std::fill(rho[is].begin(), rho[is].end(), 0.0);
                }

                DM.init_dmr(&grid_driver, &ucell);
                // Transform only the requested real k point to avoid summing different k contributions.
                DM.cal_dmr(ik);
                ModuleGint::cal_gint_rho(DM.get_dmr_vec(), nspin_, rho_pointers.data());

                for (int is = 0; is < nspin_; ++is)
                {
                    std::stringstream ssc;
                    ssc << global_out_dir << "pchgi" << ib + 1 << "s" << is + 1 << "k" << ik + 1 << ".cube";

                    const std::string desc_pchg = ModuleIO::make_data_desc("Partial charge", "Partial magnetization m", is, nspin_);

                    ModuleIO::write_vdata_palgrid(pgrid, rho[is].data(), is, nspin_, istep, ssc.str(), 0.0, &ucell, precision, 0, false, false, false, ofs_running, desc_pchg);
                }
            }
        }
        else
        {
            for (int is = 0; is < nspin_; ++is)
            {
                std::fill(rho[is].begin(), rho[is].end(), 0.0);
            }

            DM.init_dmr(&grid_driver, &ucell);
            // The no-argument transform sums all local k-point contributions into one density.
            DM.cal_dmr(-1);
            ModuleGint::cal_gint_rho(DM.get_dmr_vec(), nspin_, rho_pointers.data());

            // Symmetrize only the merged density, using coupled spin rotations for nspin=4.
            if (needs_symmetry)
            {
                if (nspin_ == 4)
                {
                    module_charge::cal_rhog_symm(0, rho_pointers.data(), rhog_pointers.data(), rho_pw.npw, nullptr, &rho_pw, ucell.symm);
                    module_charge::cal_rhog_symm_soc(rho_pointers.data(), rhog_pointers.data(), &rho_pw, ucell.symm);
                }
                else
                {
                    for (int is = 0; is < nspin_; ++is)
                    {
                        module_charge::cal_rhog_symm(is, rho_pointers.data(), rhog_pointers.data(), rho_pw.npw, nullptr, &rho_pw, ucell.symm);
                    }
                }
            }

            for (int is = 0; is < nspin_; ++is)
            {
                std::stringstream ssc;
                ssc << global_out_dir << "pchgi" << ib + 1 << "s" << is + 1 << ".cube";

                const std::string desc_pchg = ModuleIO::make_data_desc("Partial charge", "Partial magnetization m", is, nspin_);

                ModuleIO::write_vdata_palgrid(pgrid, rho[is].data(), is, nspin_, istep, ssc.str(), 0.0, &ucell, precision, 0, false, false, false, ofs_running, desc_pchg);
            }
        }
    }
}

std::vector<int> Get_pchg_lcao::select_bands(const std::vector<int>& out_pchg) const
{
    ModuleBase::TITLE("Get_pchg_lcao", "select_bands");

    std::vector<int> bands_picked(nbands_, 0);

    // Select bands directly using parameter `out_pchg`
    // Check if length of out_pchg is valid
    if (static_cast<int>(out_pchg.size()) > nbands_)
    {
        ModuleBase::WARNING_QUIT("Get_pchg_lcao::select_bands",
                                 "The number of bands specified by `out_pchg` in the INPUT file exceeds `nbands`!");
    }
    // Check if all elements in out_pchg are 0 or 1
    for (int value: out_pchg)
    {
        if (value != 0 && value != 1)
        {
            ModuleBase::WARNING_QUIT("Get_pchg_lcao::select_bands",
                                     "The elements of `out_pchg` must be either 0 or 1. Invalid values found!");
        }
    }
    // Fill the selected-band mask with values from out_pchg
    // Remaining bands are already set to 0
    const int length = std::min(static_cast<int>(out_pchg.size()), nbands_);
    std::copy(out_pchg.begin(), out_pchg.begin() + length, bands_picked.begin());

    return bands_picked;
}

void Get_pchg_lcao::prepare_get_pchg(std::ofstream& ofs_running)
{
    ofs_running << "\n\n";
    ofs_running << " GET_PCHG CALCULATION BEGINS" << std::endl;

    ofs_running << " >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>" << std::endl;
    ofs_running << " |                                                                    |" << std::endl;
    ofs_running << " |  Here we use real-space (r) grid integral technique to calculate   |" << std::endl;
    ofs_running << " |  the decomposed charge density |psi(i,r)|^2 for each electronic    |" << std::endl;
    ofs_running << " |  state i. The |psi(i,r)|^2 is printed out using numerical atomic   |" << std::endl;
    ofs_running << " |  orbitals as basis set.                                            |" << std::endl;
    ofs_running << " |                                                                    |" << std::endl;
    ofs_running << " <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<" << std::endl;

    ofs_running << "\n\n";

    ofs_running << std::setprecision(6);
}
