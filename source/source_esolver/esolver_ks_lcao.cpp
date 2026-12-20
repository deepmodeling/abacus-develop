#include "esolver_ks_lcao.h"

#include "source_base/basis_flattened_indexing.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/tool_quit.h"
#include "source_basis/module_ao/elem_basis_idx_orb.h"
#include "source_basis/module_pw/pw_basis_big.h" // use PW_Basis_Big
#include "source_cell/klist.h"
#include "source_cell/module_neighbor/sltk_atom_arrange.h"
#include "source_estate/elecstate_lcao.h"
#include "source_estate/elecstate_tools.h"
#include "source_estate/module_charge/chg_symm.h"
#include "source_hamilt/module_gint/gint.h"
#include "source_lcao/force_stress_lcao.h"
#include "source_lcao/hamilt_lcao.h"
#include "source_lcao/lcao_domain.h" // use init_basis_lcao
#include "source_lcao/module_deltaspin/deltaspin_lcao.h"
#include "source_pw/module_pwdft/dftu_base.h"    // Plus_U_Base (PW and LCAO share it)
#ifdef __EXX
#include "source_lcao/module_ri/exx_lri_interface.h"
#include "source_lcao/module_ri/exx_opt_orb.h"
#endif
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_ctrl/ctrl_runner_lcao.h" // use ctrl_runner_lcao()
#include "source_io/module_ctrl/ctrl_scf_lcao.h"    // use ctrl_scf_lcao()
#include "source_io/module_output/print_info.h"
#include "source_io/module_output/write_orb_info.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_lcao/lcao_set.h" // mohan add 20251111
#include "source_lcao/module_rdmft/rdmft.h"
#include "source_lcao/module_rt/td_info.h" // TD_info for init_dm config
#include "source_lcao/rho_tau_lcao.h"      // mohan add 20251024
#include "source_psi/setup_psi.h"          // use Setup_Psi for deallocate_psi

#include <limits>

namespace ModuleESolver
{

namespace
{
std::unique_ptr<BasisFlattenedIndexing> make_basis_flattened_indexing(const UnitCell &ucell, const LCAO_Orbitals &orb)
{
    const ModuleBase::Element_Basis_Index::Range range = ModuleBase::Element_Basis_Index::construct_range(orb);
    const ModuleBase::Element_Basis_Index::IndexLNM hierarchy = ModuleBase::Element_Basis_Index::construct_index(range);
    std::unique_ptr<BasisFlattenedIndexing> indexing(
        new BasisFlattenedIndexing(hierarchy, ucell.iat2it, ucell.get_npol()));
    return indexing;
}

#ifdef __EXX
void validate_librpa_v1_kpoints(const Input_para &input, const K_Vectors &kv)
{
    // Reader-v1 writes the complete Monkhorst-Pack mesh for LibRPA.
    if (input.rpa && input.out_librpa_ver == 1 && !kv.is_uniform_mp())
    {
        ModuleBase::WARNING_QUIT(
            "ESolver_KS_LCAO::before_all_runners", "out_librpa_ver=1 requires a uniform Monkhorst-Pack k-point grid.");
    }
}
#endif
} // namespace

template <typename TK, typename TR>
ESolver_KS_LCAO<TK, TR>::ESolver_KS_LCAO()
{
    this->classname = "ESolver_KS_LCAO";
    this->basisname = "LCAO";
    this->dftu_.reset(new Plus_U_Base());
}

template <typename TK, typename TR>
ESolver_KS_LCAO<TK, TR>::~ESolver_KS_LCAO()
{
    // Release the electronic wave functions owned by this solver.
    Setup_Psi<TK>::deallocate_psi(this->psi);
}

template <typename TK, typename TR>
void ESolver_KS_LCAO<TK, TR>::before_all_runners(BaseCell &basecell, const Input_para &inp)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    ModuleBase::TITLE("ESolver_KS_LCAO", "before_all_runners");
    ModuleBase::timer::start("ESolver_KS_LCAO", "before_all_runners");

    // 1) before_all_runners in ESolver_KS (includes init_general_exx_info)
    ESolver_KS::before_all_runners(ucell, inp);

#ifdef __EXX
    validate_librpa_v1_kpoints(inp, this->kv);
#endif

    // 2) init full Exx_Info for LCAO (includes info_ri, info_opt_abfs, info_lip)
    init_exx_info(this->exx_info_, inp);

    // 3) init EXX NAO - must be after init_exx_info
    this->exx_nao.init(ucell, this->exx_info_);

    // 4) initialize the electronic state before init_basis
    if (this->pelec == nullptr)
    {
        // TK is double or std::complex<double>.
        this->pelec = new elecstate::ElecStateLCAO<TK>(&(this->chr), &(this->kv), this->kv.get_nks(), this->pw_big);
    }

    // 5) read LCAO orbitals/projectors and construct the interpolation tables.
    LCAO_domain::init_basis_lcao(
        this->pv, inp.onsite_radius, inp.lcao_ecut, inp.lcao_dk, inp.lcao_dr, inp.lcao_rmax, ucell, two_center_bundle_,
        orb_);
    this->basis_index_ = make_basis_flattened_indexing(ucell, this->orb_);

    // 6) write the NAO orbital table once; it depends only on the basis set and
    // is shared by the PDOS, projected-band and Mulliken population outputs.
    const bool need_orb_info = inp.out_dos[0] > 0 || inp.out_mul || inp.out_proj_band;
    if (need_orb_info && GlobalV::MY_RANK == 0)
    {
        ModuleIO::write_orb_info(&ucell, GlobalV::ofs_running);
    }

    // 7) generate matrices for optimized auxiliary basis functions when requested
    if (inp.calculation == "gen_opt_abfs")
    {
#ifdef __EXX
        Exx_Opt_Orb exx_opt_orb;
        exx_opt_orb.generate_matrix(exx_info_.info_opt_abfs, this->kv, ucell, this->orb_);
#else
        ModuleBase::WARNING_QUIT("ESolver_KS_LCAO::before_all_runners", "calculation=gen_opt_abfs must compile __EXX");
#endif
        return;
    }

    LCAO_domain::set_psi_occ_dm_chg<TK>(this->kv, this->psi, this->pv, this->pelec, this->dmat, this->chr, inp);

    LCAO_domain::set_pot<TK>(
        ucell, this->kv, this->sf, *this->pw_rho, *this->pw_rhod, this->pelec, this->orb_, this->pv, this->locpp,
        *this->dftu_, this->solvent, this->exx_nao, this->deepks, inp, this->exx_info_);

    //! if nks is not divisible by kpar, print a warning
    ModuleIO::print_kpar(this->kv.get_nks(), PARAM.globalv.kpar_lcao);

    //! init rdmft, added by jghan
    if (inp.rdmft == true)
    {
        rdmft_solver.init(
            this->pv, ucell, this->gd, this->kv, *(this->pelec), this->orb_, two_center_bundle_, inp.dft_functional,
            inp.rdmft_power_alpha, this->exx_info_);
    }

    ModuleBase::timer::end("ESolver_KS_LCAO", "before_all_runners");
    return;
}

template <typename TK, typename TR>
void ESolver_KS_LCAO<TK, TR>::before_scf(UnitCell &ucell, const int istep)
{
    this->before_scf(ucell, istep, istep);
}

template <typename TK, typename TR>
void ESolver_KS_LCAO<TK, TR>::before_scf(UnitCell &ucell, const int istep, const int output_step)
{
    ModuleBase::TITLE("ESolver_KS_LCAO", "before_scf");
    ModuleBase::timer::start("ESolver_KS_LCAO", "before_scf");

    //! 1) call before_scf() of ESolver_KS.
    // The base preparation uses this index only for initial charge output.
    ESolver_KS::before_scf(ucell, output_step);

    //! 2) find search radius
    double search_radius = atom_arrange::set_sr_NL(
        GlobalV::ofs_running, this->inp_->out_level, orb_.get_rcutmax_Phi(), ucell.infoNL->get_rcutmax_Beta(),
        PARAM.globalv.gamma_only_local);

    //! 3) use search_radius to search adj atoms
    atom_arrange::search(
        PARAM.globalv.search_pbc, GlobalV::ofs_running, this->gd, ucell, search_radius, this->inp_->test_atom_input);

    //! 4) initialize grid-integration information
    // The unique pointer owns the grid-integration information.
    gint_info_.reset(new ModuleGint::GintInfo(
        this->pw_big->nbx, this->pw_big->nby, this->pw_big->nbz, this->pw_rho->nx, this->pw_rho->ny, this->pw_rho->nz,
        0, 0, this->pw_big->nbzp_start, this->pw_big->nbx, this->pw_big->nby, this->pw_big->nbzp, orb_.Phi, ucell,
        this->gd, this->inp_->nspin, PARAM.globalv.gamma_only_local, PARAM.globalv.domag, this->inp_->device == "gpu",
        this->inp_->nstream));
    ModuleGint::Gint::set_gint_info(gint_info_.get());

    // 5) For each atom, record the adjacent atoms in different cells
    // and determine the local real-space matrix layout for multi-k calculations.
    this->RA.for_2d(ucell, this->gd, this->pv, PARAM.globalv.gamma_only_local, PARAM.globalv.npol, orb_.cutoffs());
    std::ofstream &running_log = GlobalV::ofs_running;
    if (this->inp_->out_level != "m" && !PARAM.globalv.gamma_only_local)
    {
        ModuleBase::GlobalFunc::OUT(running_log, "ParaV.nnr", this->pv.nnr);
    }

    // 6) initialize the Hamiltonian operators
    // Rebuild the Hamiltonian on each call to before_scf.
    if (this->p_hamilt != nullptr)
    {
        delete this->p_hamilt;
        this->p_hamilt = nullptr;
    }
    if (this->p_hamilt == nullptr)
    {
        const bool load_exx_flag = this->exx_nao.need_load_hexx(*this->inp_);
        this->p_hamilt = new hamilt::HamiltLCAO<TK, TR>(
            ucell, this->gd, &this->pv, *(this->basis_index_), this->pv.para_2d(), this->pelec->pot, this->kv,
            two_center_bundle_, orb_, this->dmat.dm, this->dftu_.get(), this->deepks, istep, exx_nao, this->exx_info_,
            *this->inp_, load_exx_flag, this->get_td_info());
    }

    // 7) for each ionic step, the overlap <phi|alpha> must be rebuilt
    // since it depends on ionic positions.
    // overlap_orb_alpha is only built when DeePKS is enabled (descriptor
    // orbitals); guard the dereference so non-DeePKS runs don't form a
    // reference from a null unique_ptr (undefined behaviour).
    if (two_center_bundle_.overlap_orb_alpha)
    {
        this->deepks.build_overlap(ucell, orb_, pv, gd, *(two_center_bundle_.overlap_orb_alpha), *this->inp_);
    }

    // 8) prepare the DeltaSpin spin-constrained calculation
    init_deltaspin_lcao<TK>(
        ucell, *this->inp_, &(this->pv), this->kv, this->p_hamilt, this->psi, this->dmat.dm, this->pelec);

    // 9) set the XC type before the first XC calculation in elecstate::init_scf, Peize Lin add 2016-12-03
    this->exx_nao.before_scf(ucell, this->kv, orb_, this->pv, this->p_chgmix, istep, *this->inp_, this->exx_info_);

    // 10) initialize DM(R) with the sparsity pattern of H(R)
    hamilt::HamiltLCAO<TK, TR> *hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<TK, TR> *>(this->p_hamilt);

    if (!hamilt_lcao)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_LCAO::before_scf", "p_hamilt does not exist");
    }
    this->dmat.dm->init_dmr(*hamilt_lcao->getHR());

    // 11) decide the strategy for initializing the charge density and DMR
    if (istep == 0) // at the first SCF step, initialize from files when requested
    {
        // calculate or read in the density matrix DMR
        if (this->inp_->init_chg == "dmk" || this->inp_->init_chg == "dmr")
        {
            //! 11.1) init charge density from density matrix file
            LCAO_domain::init_chg_dm<TK>(
                PARAM.globalv.global_readin_dir, this->inp_->nspin, this->dmat, ucell, &(this->pv), this->pelec->charge,
                this->kv, istep, this->inp_->out_app_flag, this->inp_->ks_solver, this->inp_->init_chg);
        }
        if (this->inp_->init_chg == "hr")
        {
            //! 11.2) init charge density from Hamiltonian matrix file
            LCAO_domain::init_chg_hr<TK, TR>(
                PARAM.globalv.global_readin_dir, this->inp_->nspin, static_cast<hamilt::Hamilt<TK> *>(this->p_hamilt),
                ucell, &(this->pv), this->psi[0], this->pelec, *this->dmat.dm, this->chr, this->inp_->ks_solver);
        }
    }
    else if (this->inp_->esolver_type != "tddft") // for later non-TDDFT steps, reuse the previous DMK
    {
        // 11.3) rebuild DMR from the existing DMK
        this->dmat.dm->cal_dmr(-1);
    }
    // 12) initialize core charge and potential, and write the initial potential using output_step, mohan add 2025-03-10
    const bool tb09 = XC_Functional::is_tb09();
    if (tb09)
    {
        hamilt_lcao->setup_tb09_augmentation(*this->inp_, this->chr, running_log);
        const hamilt::HContainer<double> &density = *this->dmat.dm->get_dmr_ptr(1);
        const hamilt::HContainer<double> *down_density =
            this->inp_->nspin == 2 ? this->dmat.dm->get_dmr_ptr(2) : nullptr;
        hamilt_lcao->update_tb09_density(density, down_density, 1.0, 1.0, false);
        module_charge::symmetrize_rho(this->inp_->nspin, this->chr, this->pw_rho, ucell.symm);
    }
    elecstate::init_scf(
        ucell, this->Pgrid, this->sf.strucFac, this->locpp.numeric, output_step, PARAM.globalv.global_out_dir,
        *this->inp_, this->pelec);

#ifdef __MLALGO
    // 13) initialize the DeePKS density-matrix storage with its own adjacency pattern
    this->deepks.ld.init_dmr(ucell, orb_, this->pv, this->gd);
#endif

    // 14) the electron charge density should be symmetrized
    if (!tb09)
    {
        module_charge::symmetrize_rho(this->inp_->nspin, this->chr, this->pw_rho, ucell.symm);
    }

    // 15) update of RDMFT, added by jghan
    if (this->inp_->rdmft == true)
    {
        rdmft_solver.update_ion(ucell, *(this->pw_rho), this->locpp.vloc, this->sf.strucFac);
    }

    ModuleBase::timer::end("ESolver_KS_LCAO", "before_scf");
    return;
}

template <typename TK, typename TR>
double ESolver_KS_LCAO<TK, TR>::cal_energy()
{
    if (XC_Functional::is_tb09())
    {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return this->pelec->f_en.etot;
}

template <typename TK, typename TR>
void ESolver_KS_LCAO<TK, TR>::cal_force(BaseCell &basecell, ModuleBase::matrix &force)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    ModuleBase::TITLE("ESolver_KS_LCAO", "cal_force");
    ModuleBase::timer::start("ESolver_KS_LCAO", "cal_force");

    Force_Stress_LCAO<TK> fsl(this->RA, ucell.nat);

    const FSCalcConfig fs_cfg{this->inp_->nspin, this->inp_->nbands, this->inp_->t_in_h, this->inp_->sc_mag_switch,
        this->inp_->device, PARAM.globalv.domag, PARAM.globalv.domag_z, this->inp_->gga_grad,
        PARAM.globalv.gamma_only_pw, this->inp_->imp_sol};

    const vdw::VdwResult *vdw_result = this->get_vdw_result();
    fsl.getForceStress(
        ucell, vdw_result, this->inp_->cal_force, this->inp_->cal_stress, this->gd, this->pv, *(this->basis_index_),
        this->pelec, this->dmat, this->psi, two_center_bundle_, orb_, force, this->scs, this->locpp, this->sf, this->kv,
        this->pw_rho, this->solvent, *this->dftu_, this->deepks, this->exx_nao, &ucell.symm, this->exx_info_, fs_cfg,
        this->get_td_info(), static_cast<hamilt::Hamilt<TK> *>(this->p_hamilt));

    fsl.printForceStress(
        ucell, vdw_result, this->inp_->cal_force, this->inp_->cal_stress, this->inp_->test_force,
        this->inp_->test_stress, this->exx_info_, this->deepks.force_stress_labels(), force);

    // Release the adjacency records after the force/stress calculation.
    this->RA.delete_grid();

    this->have_force = true;

    ModuleBase::timer::end("ESolver_KS_LCAO", "cal_force");
}

template <typename TK, typename TR>
void ESolver_KS_LCAO<TK, TR>::cal_stress(BaseCell &basecell, ModuleBase::matrix &stress)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    ModuleBase::TITLE("ESolver_KS_LCAO", "cal_stress");
    ModuleBase::timer::start("ESolver_KS_LCAO", "cal_stress");

    if (!this->have_force)
    {
        ModuleBase::matrix fcs;
        this->cal_force(ucell, fcs);
    }

    // the stress has been calculated in 'cal_force'
    stress = this->scs;
    this->have_force = false;

    ModuleBase::timer::end("ESolver_KS_LCAO", "cal_stress");
}

template <typename TK, typename TR>
void ESolver_KS_LCAO<TK, TR>::after_all_runners(BaseCell &basecell)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    ModuleBase::TITLE("ESolver_KS_LCAO", "after_all_runners");
    ModuleBase::timer::start("ESolver_KS_LCAO", "after_all_runners");

    ESolver_KS::after_all_runners(ucell);

    hamilt::HamiltLCAO<TK, TR> *hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<TK, TR> *>(this->p_hamilt);
    if (!hamilt_lcao)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_LCAO::after_all_runners", "p_hamilt does not exist");
    }

    ModuleIO::ctrl_runner_lcao<TK, TR>(
        ucell, *this->inp_, this->istep_, this->kv, this->pelec, this->dmat, this->pv, this->Pgrid, this->gd, this->psi,
        this->chr, hamilt_lcao, this->two_center_bundle_, this->orb_, this->pw_rho, this->pw_rhod, this->sf,
        this->locpp.vloc, this->exx_nao, this->exx_info_, this->solvent, GlobalV::ofs_running);

#ifdef __EXX
    if (this->exx_nao.exd)
    {
        this->exx_nao.exd->exx_ptr->finish_cuda_pool();
    }
    if (this->exx_nao.exc)
    {
        this->exx_nao.exc->exx_ptr->finish_cuda_pool();
    }
#endif
    ModuleBase::timer::end("ESolver_KS_LCAO", "after_all_runners");
}

template <typename TK, typename TR>
void ESolver_KS_LCAO<TK, TR>::after_scf(UnitCell &ucell, const int istep, const bool conv_esolver)
{
    ModuleBase::TITLE("ESolver_KS_LCAO", "after_scf");
    ModuleBase::timer::start("ESolver_KS_LCAO", "after_scf");
    this->istep_ = istep;

    hamilt::HamiltLCAO<TK, TR> *hamilt_lcao = dynamic_cast<hamilt::HamiltLCAO<TK, TR> *>(this->p_hamilt);

    if (!hamilt_lcao)
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_LCAO::after_scf", "p_hamilt does not exist");
    }

    if (this->inp_->out_elf[0] > 0)
    {
        LCAO_domain::dm2tau(this->dmat.dm->get_dmr_vec(), this->inp_->nspin, this->pelec->charge);
    }

    //! 1) call after_scf() of ESolver_KS
    ESolver_KS::after_scf(ucell, istep, conv_esolver);

    //! 2) write LCAO output using the applicable ionic or RT-TDDFT electronic step
    //! The outer ionic driver marks the final ionic step on the cell so the
    //! output gate can always persist the final snapshot. In RT-TDDFT one ionic
    //! step spans several electronic substeps, so the override is limited to the
    //! substep the solver flagged as the final one; otherwise every substep of
    //! the final ionic step would bypass out_freq_ion.
    const bool is_final_step = ucell.last_ion_step && this->final_electronic_step_;
    ModuleIO::ctrl_scf_lcao<TK, TR>(
        ucell, *this->inp_, this->kv, this->pelec, this->dmat.dm, this->pv, this->gd, this->psi, hamilt_lcao,
        *this->dftu_, this->two_center_bundle_, this->orb_, this->pw_wfc, this->pw_rho, this->pw_big, this->sf,
        this->pw_rhod, this->locpp.vloc, this->solvent, this->rdmft_solver, this->deepks, this->exx_nao,
        this->exx_info_, conv_esolver, this->scf_nmax_flag, is_final_step, istep, GlobalV::ofs_running);

    //! 3) Clean up the adjacency records in RA when forces and stress are not needed
    if (!this->inp_->cal_force && !this->inp_->cal_stress)
    {
        this->RA.delete_grid();
    }

    ModuleBase::timer::end("ESolver_KS_LCAO", "after_scf");
}

template class ESolver_KS_LCAO<double, double>;
template class ESolver_KS_LCAO<std::complex<double>, double>;
template class ESolver_KS_LCAO<std::complex<double>, std::complex<double>>;
} // namespace ModuleESolver
