#include "elecstate.h"
#include "source_base/global_variable.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"
#include "makov_payne.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_estate/module_pot/h_hartree_pw.h"
#include "source_io/module_parameter/parameter.h"

#include <cmath>
#include <limits>

namespace elecstate
{
/// @brief calculate band gap
void ElecState::cal_bandgap()
{
    if (this->ekb.nr == 0 || this->ekb.nc == 0)
    { // which means no vbm and no cbm
        this->bandgap = 0.0;
        return;
    }

    int nbands = this->ekb.nc;
    int nks = this->klist->get_nks();
    double vbm = -std::numeric_limits<double>::infinity(); // Valence Band Maximum
    double cbm = std::numeric_limits<double>::infinity(); // Conduction Band Minimum
    const double threshold = 1.0e-5; // threshold to avoid E_gap(k) = 0
    for (int ib = 0; ib < nbands; ib++)
    {
        for (int ik = 0; ik < nks; ik++)
        {
            if (this->ekb(ik, ib) <= this->eferm.ef + threshold && this->ekb(ik, ib) > vbm)
            {
                vbm = this->ekb(ik, ib);
            }
            if (this->ekb(ik, ib) > this->eferm.ef + threshold && this->ekb(ik, ib) < cbm)
            {
                cbm = this->ekb(ik, ib);
            }
        }
    }
    // Assign fermi level to CBM if it's still infinity
    if(cbm == std::numeric_limits<double>::infinity())
    { 
        cbm =this->eferm.ef;
    }
    // Assign fermi level to VBM if it's still negative infinity
    if(vbm ==-std::numeric_limits<double>::infinity())
    { 
        vbm =this->eferm.ef;
    }
    #ifdef __MPI
    Parallel_Reduce::reduce_max(vbm);
    Parallel_Reduce::reduce_min(cbm);
    #endif
    this->bandgap = cbm - vbm;
}

/// @brief calculate spin up & down band gap
/// @todo add isk[ik] so as to discriminate different spins
void ElecState::cal_bandgap_updw()
{
    if (this->ekb.nr == 0 || this->ekb.nc == 0)
    { // which means no vbm and no cbm
        this->bandgap_up = 0.0;
        this->bandgap_dw = 0.0;
        return;
    }
    // int nbands = PARAM.inp.nbands;
    int nbands = this->ekb.nc;
    int nks = this->klist->get_nks();
    double vbm_up = -std::numeric_limits<double>::infinity();
    double cbm_up = std::numeric_limits<double>::infinity();
    double vbm_dw = -std::numeric_limits<double>::infinity();
    double cbm_dw = std::numeric_limits<double>::infinity();
    const double threshold = 1.0e-5;
    for (int ib = 0; ib < nbands; ib++)
    {
        for (int ik = 0; ik < nks; ik++)
        {
            if (this->klist->isk[ik] == 0)
            {
                if (this->ekb(ik, ib) <= this->eferm.ef_up + threshold && this->ekb(ik, ib) > vbm_up)
                {
                    vbm_up = this->ekb(ik, ib);
                }
                if (this->ekb(ik, ib) > this->eferm.ef_up + threshold && this->ekb(ik, ib) < cbm_up)
                {
                    cbm_up = this->ekb(ik, ib);
                }
            }
            if (this->klist->isk[ik] == 1)
            {
                if (this->ekb(ik, ib) <= this->eferm.ef_dw + threshold && this->ekb(ik, ib) > vbm_dw)
                {
                    vbm_dw = this->ekb(ik, ib);
                }
                if (this->ekb(ik, ib) > this->eferm.ef_dw + threshold && this->ekb(ik, ib) < cbm_dw)
                {
                    cbm_dw = this->ekb(ik, ib);
                }
            }
        }
    }
        // Assign fermi level to CBM if it's still infinity
    if (cbm_up == std::numeric_limits<double>::infinity())
    { 
        cbm_up =this->eferm.ef_up;
    }
    if (cbm_dw == std::numeric_limits<double>::infinity())
    { 
        cbm_dw =this->eferm.ef_dw;
    }
    // Assign fermi level to VBM if it's still negative infinity
    if(vbm_up ==-std::numeric_limits<double>::infinity())
    { 
        vbm_up =this->eferm.ef_up;
    }
    if(vbm_dw ==-std::numeric_limits<double>::infinity())
    { 
        vbm_dw =this->eferm.ef_dw;
    }
    #ifdef __MPI
    Parallel_Reduce::reduce_max(vbm_up);
    Parallel_Reduce::reduce_min(cbm_up);
    Parallel_Reduce::reduce_max(vbm_dw);
    Parallel_Reduce::reduce_min(cbm_dw);
    #endif
    this->bandgap_up = cbm_up - vbm_up;
    this->bandgap_dw = cbm_dw - vbm_dw;
}

/// @brief calculate deband
double ElecState::cal_delta_eband(const UnitCell& ucell) const
{
	ModuleBase::timer::start("ElecState", "cal_delta_eband");
	// out potentials from potential mixing
	// total energy and band energy corrections
    double deband0 = 0.0;
    double deband_aux = 0.0;

    // only potential related with charge is used here for energy correction
    // on the fly calculate it here by v_eff - v_fixed
    const double* v_eff = this->pot->get_eff_v(0);
    const double* v_fixed = this->pot->get_fixed_v();
    const double* v_ofk = nullptr;
    const bool v_ofk_flag = (XC_Functional::get_ked_flag());

    for (int ir = 0; ir < this->charge->rhopw->nrxx; ir++)
    {
        deband_aux -= this->charge->rho[0][ir] * (v_eff[ir] - v_fixed[ir]);
    }

    if (v_ofk_flag)
    {
        v_ofk = this->pot->get_eff_vofk(0);
        // cause in the get_eff_vofk, the func will return nullptr
        if (v_ofk == nullptr && this->charge->rhopw->nrxx > 0)
        {
            ModuleBase::WARNING_QUIT("ElecState::cal_delta_eband", "v_ofk is nullptr");
        }
        for (int ir = 0; ir < this->charge->rhopw->nrxx; ir++)
        {
            deband_aux -= this->charge->kin_r[0][ir] * v_ofk[ir];
        }
    }

    if (this->charge->nspin == 2)
    {
        v_eff = this->pot->get_eff_v(1);
        for (int ir = 0; ir < this->charge->rhopw->nrxx; ir++)
        {
            deband_aux -= this->charge->rho[1][ir] * (v_eff[ir] - v_fixed[ir]);
        }
        if (v_ofk_flag)
        {
            v_ofk = this->pot->get_eff_vofk(1);
            if (v_ofk == nullptr && this->charge->rhopw->nrxx > 0)
            {
                ModuleBase::WARNING_QUIT("ElecState::cal_delta_eband", "v_ofk is nullptr");
            }
            for (int ir = 0; ir < this->charge->rhopw->nrxx; ir++)
            {
                deband_aux -= this->charge->kin_r[1][ir] * v_ofk[ir];
            }
        }
    }
    else if (this->charge->nspin == 4)
    {
        for (int is = 1; is < 4; is++)
        {
            v_eff = this->pot->get_eff_v(is);
            for (int ir = 0; ir < this->charge->rhopw->nrxx; ir++)
            {
                deband_aux -= this->charge->rho[is][ir] * v_eff[ir];
            }
            if (v_ofk_flag)
            {
                v_ofk = this->pot->get_eff_vofk(is);
                for (int ir = 0; ir < this->charge->rhopw->nrxx; ++ir)
                {
                    deband_aux -= this->charge->kin_r[is][ir] * v_ofk[ir];
                }
            }
        }
    }

#ifdef __MPI
    MPI_Allreduce(&deband_aux, &deband0, 1, MPI_DOUBLE, MPI_SUM, POOL_WORLD);
#else
    deband0 = deband_aux;
#endif

    deband0 *= ucell.omega / this->charge->rhopw->nxyz;

    // \int rho(r) v_{exx}(r) dr = 2 E_{exx}[rho]
    deband0 -= 2 * this->f_en.exx; // Peize Lin add 2017-10-16

	ModuleBase::timer::end("ElecState", "cal_delta_eband");
    return deband0;
}

/// @brief calculate descf
double ElecState::cal_delta_escf() const
{
    ModuleBase::TITLE("ElecState", "cal_delta_escf");
	ModuleBase::timer::start("ElecState", "cal_delta_escf");
    double descf = 0.0;

    // now rho1 is "mixed" charge density
    // and rho1_save is "output" charge density
    // because in "deband" the energy is calculated from "output" charge density,
    // so here is the correction.
    // only potential related with charge is used here for energy correction
    // on the fly calculate it here by v_eff - v_fixed
    const double* v_eff = this->pot->get_eff_v(0);
    const double* v_fixed = this->pot->get_fixed_v();
    const double* v_ofk = nullptr;

    if (XC_Functional::get_ked_flag())
    {
        v_ofk = this->pot->get_eff_vofk(0);
    }
    for (int ir = 0; ir < this->charge->rhopw->nrxx; ir++)
    {
        descf -= (this->charge->rho[0][ir] - this->charge->rho_save[0][ir]) * (v_eff[ir] - v_fixed[ir]);
        if (XC_Functional::get_ked_flag())
        {
            // cause in the get_eff_vofk, the func will return nullptr
            assert(v_ofk != nullptr);
            descf -= (this->charge->kin_r[0][ir] - this->charge->kin_r_save[0][ir]) * v_ofk[ir];
        }
    }

    if (this->charge->nspin == 2)
    {
        v_eff = this->pot->get_eff_v(1);
        if (XC_Functional::get_ked_flag())
        {
            v_ofk = this->pot->get_eff_vofk(1);
        }
        for (int ir = 0; ir < this->charge->rhopw->nrxx; ir++)
        {
            descf -= (this->charge->rho[1][ir] - this->charge->rho_save[1][ir]) * (v_eff[ir] - v_fixed[ir]);
            if (XC_Functional::get_ked_flag())
            {
                descf -= (this->charge->kin_r[1][ir] - this->charge->kin_r_save[1][ir]) * v_ofk[ir];
            }
        }
    }
    if (this->charge->nspin == 4)
    {
        for (int is = 1; is < 4; is++)
        {
            v_eff = this->pot->get_eff_v(is);
            for (int ir = 0; ir < this->charge->rhopw->nrxx; ir++)
            {
                descf -= (this->charge->rho[is][ir] - this->charge->rho_save[is][ir]) * v_eff[ir];
            }
            if (XC_Functional::get_ked_flag())
            {
                v_ofk = this->pot->get_eff_vofk(is);
                for (int ir = 0; ir < this->charge->rhopw->nrxx; ++ir)
                {
                    descf -= (this->charge->kin_r[is][ir] - this->charge->kin_r_save[is][ir]) * v_ofk[ir];
                }
            }
        }
    }

#ifdef __MPI
    Parallel_Reduce::reduce_pool(descf);
#endif

    assert(this->charge->rhopw->nxyz > 0);

    // BUG(investigate): rhopw->omega is stale in variable-cell calculations
    // (NPT): pw_rho/pw_rhod are not rebuilt on cell change, so this uses the
    // initial cell volume. Should use ucell.omega instead. The descf term is
    // typically small, so the impact may be minor, but it should be verified
    // for NPT calculations.
    descf *= this->charge->rhopw->omega / this->charge->rhopw->nxyz;

// mohan move the code here, 2025-11-28
#ifdef __MPI
        MPI_Bcast(&descf, 1, MPI_DOUBLE, 0, BP_WORLD);
#endif


	ModuleBase::timer::end("ElecState", "cal_delta_escf");
    return descf;
}

/// @brief calculation if converged
void ElecState::cal_converged()
{
    // update etxc and vtxc
    // allocate vnew in get_vnew()
    this->pot->get_vnew(this->charge, this->vnew);
    this->vnew_exist = true;
    // vnew will be used in force_scc()

    // set descf to 0
    this->f_en.descf = 0.0;
}

/**
 * @brief calculate energies
 *
 * @param type: 1 means Harris-Foulkes functinoal;
 * @param type: 2 means Kohn-Sham functional;
 */
void ElecState::cal_energies(const int type,
                             const int imp_sol,
                             const bool sc_mag_switch,
                             const int dft_plus_u,
                             const std::string& assume_isolated)
{
    //! Hartree energy
    this->f_en.hartree_energy = get_hartree_energy();

    //! energy from E-field
    this->f_en.efield = get_etot_efield();

    // Refresh both scalar-field terms at the current electronic and ionic state.
    this->f_en.td_elec = 0.0;
    this->f_en.td_ion = 0.0;
    if (this->pot != nullptr && this->pot->td_field_manager() != nullptr)
    {
        this->pot->td_field_energy(*this->charge, &this->f_en.td_elec, &this->f_en.td_ion);
    }

    //! energy from gate-field
    this->f_en.gatefield = get_etot_gatefield();

    //! energy from implicit solvation model
    if (imp_sol == 1)
    {
        this->f_en.esol_el = get_solvent_model_Ael();
        this->f_en.esol_cav = get_solvent_model_Acav();
    }
    else if (imp_sol == 2)
    {
        this->pot->sum_sol_energy(this->f_en.esol_el, this->f_en.esol_cav);
    }
    else
    {
        this->f_en.esol_el = 0.0;
        this->f_en.esol_cav = 0.0;
    }

    // The solver supplies the constraint energy before energy convergence and mixing.
    if (!sc_mag_switch)
    {
        this->f_en.escon = 0.0;
    }

    // energy from DFT+U
    if (dft_plus_u)
    {
        this->f_en.edftu = get_dftu_energy();
    }

    this->f_en.e_local_pp = get_local_pp_energy();

    if (assume_isolated == "makov-payne")
    {
        const UnitCell* ucell = this->pot->get_ucell();
        if (ucell == nullptr || this->charge == nullptr || this->charge->rhopw == nullptr)
        {
            ModuleBase::WARNING_QUIT("ElecState::cal_energies",
                                     "Makov-Payne correction requires an initialized unit cell and charge density.");
        }
        std::vector<double> v_elecstat;
        const double* v_elecstat_ptr = nullptr;
        {
            ModuleBase::matrix vh(this->charge->nspin, this->charge->rhopw->nrxx);
            vh = elecstate::H_Hartree_pw::v_hartree(*ucell, this->charge->rhopw, this->charge->nspin, this->charge->rho);
            v_elecstat.assign(this->charge->rhopw->nrxx, 0.0);
            const double* v_fixed = this->pot->get_fixed_v();
            for (int ir = 0; ir < this->charge->rhopw->nrxx; ++ir)
            {
                v_elecstat[ir] = vh(0, ir) + v_fixed[ir];
            }
            v_elecstat_ptr = v_elecstat.data();
        }
        this->f_en.correction_el = makov_payne_correction(*ucell, *this->charge, v_elecstat_ptr).total;
    }
    else if (assume_isolated == "pcc_0d" || assume_isolated == "pcc_2d")
    {
        this->f_en.correction_el = this->pot->pcc_energy_rydberg();
    }
    else
    {
        this->f_en.correction_el = 0.0;
    }

#ifdef __MLALGO
    this->f_en.ml_exx = this->pot->get_ml_exx_energy();
#endif

    if (type == 1) // Harris-Foulkes functional
    {
        this->f_en.calculate_harris();
    }
    else if (type == 2) // Kohn-Sham functional
    {
        this->f_en.calculate_etot();
    }
    else
    {
        ModuleBase::WARNING_QUIT("ElecState::cal_energies", "The form of total energy functional is unknown!");
    }
}

} // namespace elecstate
