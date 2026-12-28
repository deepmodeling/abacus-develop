#include "exx_lri_interface.h"
#ifdef __CUDA
#include "ri_rs/gamma_exchange.h"
#include "ri_rs/bloch_exchange.h"
#endif
#include "hybrid_image_domain.h"
#include "source_base/parallel_common.h"
#include "source_base/tool_quit.h"
#include "source_base/timer.h"
#include "source_base/global_variable.h"
#include "source_cell/unitcell.h"
#include "source_estate/elecstate_lcao.h"
#include "source_estate/module_pot/td_field_manager.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_parameter/parameter.h"
#include "source_lcao/module_ri/ri_2d_comm.h"
#include "source_lcao/module_ri/ri_util.h"

#include <algorithm>
#include <complex>
#include <stdexcept>
#include <string>
#include <type_traits>

template <typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::init(
    const MPI_Comm &mpi_comm,
    const UnitCell &ucell,
    const K_Vectors &kv,
    const LCAO_Orbitals &orb,
    const bool use_gpu)
{
    ModuleBase::TITLE("Exx_LRI_Interface","init");
#ifdef __CUDA
    ri_rs.reset();
    ri_rs_config.reset();
#endif
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> abfs;
    this->exx_ptr->init(mpi_comm, ucell, kv, orb, abfs, use_gpu);
    this->flag_finish.init = true;
}

template <typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::refresh_kernels(const UnitCell& ucell, const K_Vectors& kv,
                                                const LCAO_Orbitals& orb, bool use_gpu)
{
    // Spencer's cutoff changes with volume. Keep the basis and Gaunt table,
    // but rebuild convolved orbitals and integral tables for changed kernels.
    const typename Exx_LRI<Tdata>::CoulombSettings settings =
        RI_Util::update_coulomb_settings(this->exx_ptr->get_info_ri().coulomb_param, ucell, &kv);
    if (settings != this->exx_ptr->coulomb_settings)
        this->exx_ptr->refresh_coulomb(ucell, orb, settings, use_gpu);
}

template <typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::prepare_exx_geometry(
    const Exx_LRI_Interface *source,
    const UnitCell &ucell,
    const K_Vectors &kv,
    const LCAO_Orbitals &orb,
    const Parallel_Blkcyclic &pv,
    const bool use_gpu,
    const bool use_gpu_tables)
{
    const bool unfold = this->exx_ptr->get_info_ri().unfold_hybrid_images;
    const Input_para& input = PARAM.inp;
    const bool shared = source && source->flag_finish.ions && !unfold
                        && !source->exx_ptr->get_info_ri().unfold_hybrid_images;
    // LibRI shares only C/V packs. RI-RS requires a complete private orbital workspace.
    const bool share_geometry = shared && input.exx_rirs == "off";
    if (share_geometry)
    {
#ifdef __CUDA
        ri_rs.reset();
        ri_rs_config.reset();
#endif
        this->exx_ptr = source->exx_ptr->make_lr_workspace(ucell, kv);
        this->flag_finish.init = true;
        this->flag_finish.ions = true;
    }
    else if (this->flag_finish.init && this->exx_ptr->orb_cutoff_.empty())
    {
        // Leaving a pack-only workspace requires rebuilding the basis and tables.
        this->exx_ptr = std::make_shared<Exx_LRI<Tdata>>(this->exx_ptr->get_info_ri());
        this->flag_finish.init = false;
    }
    this->set_gpu(use_gpu);
    if (!share_geometry)
    {
        if (!this->flag_finish.init)
            this->init(MPI_COMM_WORLD, ucell, kv, orb, use_gpu_tables);
        else
            this->refresh_kernels(ucell, kv, orb, use_gpu_tables);
#ifdef __CUDA
        if (shared) ri_rs_config = source->ri_rs_config;
#endif
        if (unfold && this->exx_ptr->coulomb_settings.count(Conv_Coulomb_Pot_K::Coulomb_Method::Ewald))
        {
            ModuleBase::WARNING_QUIT(
                "Exx_LRI_Interface", "Ewald integrals are already periodized. Use exx_singularity_correction spencer "
                                     "for image-resolved exact exchange.");
        }
        this->cal_exx_ions(ucell, input, false);
    }
    this->flag_finish.elec = false;
    this->flag_finish.force = false;
    this->flag_finish.stress = false;
    this->refresh_symmetry(kv, ucell, pv);
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::cal_exx_ions(const UnitCell& ucell, const Input_para& input, const bool write_cv)
{
    ModuleBase::TITLE("Exx_LRI_Interface","cal_exx_ions");
    ModuleBase::timer::Scope timer("Exx_LRI_Interface", "cal_exx_ions");
    if(!this->flag_finish.init)
        { throw std::runtime_error("Exx init unfinished when "+std::string(__FILE__)+" line "+std::to_string(__LINE__)); }
#ifdef __CUDA
    if (input.exx_rirs != "off")
    {
        Exx_LRI<Tdata>& ex = *this->exx_ptr;
        try
        {
            if (!ri_rs_config) ri_rs_config = std::make_shared<const rirs::RirsConfig>(input.exx_rirs);
            if (ri_rs_config->linear.mix_operator && (!info_global.separate_loop || info_global.mixing_beta_for_loop1 != 1.))
                throw std::invalid_argument("RI-RS linear operator mixing requires a separate loop and exx_mixing_beta=1");
            const size_t kernels = ex.exx_objs.size();
            rirs::check_exchange(input, kernels, write_cv);
            const bool real = std::is_same<Tdata, double>::value;
            const double cutoff = *std::max_element(ex.orb_cutoff_.begin(), ex.orb_cutoff_.end());
            ri_rs = rirs::prepare_kernel(ex.exx_objs.begin()->second.cv, ucell, ex.lcaos, ex.abfs_Lmax_, cutoff,
                                         ex.mpi_comm, *ex.p_kv, ex.coulomb_settings, input, real, ri_rs, *ri_rs_config);
            if (!GlobalV::MY_RANK)
            {
                const char* mode = ri_rs->bloch ? "Bloch" : (ri_rs->linear ? "local" : "Gamma");
                const rirs::RirsConfig& fit = ri_rs->config;
                GlobalV::ofs_running << " RI-RS " << mode << ", alpha " << fit.alpha << ", gamma " << fit.gamma
                                     << ", tail " << fit.grid.tail << ", grid " << fit.grid.nr << "x" << fit.grid.na
                                     << ". For HSE gaps and empty bands use out_dmr 1, then NSCF with init_chg dmr.\n";
                if (ri_rs->linear && fit.linear.cluster)
                {
                    const rirs::LinearLayout& layout = ri_rs->linear->layout;
                    const char* method = layout.clustered ? "spatial RCB" : "atom (no repeated grouping)";
                    GlobalV::ofs_running << " RI-RS cell/cluster uses " << method << ", blocks " << layout.nblocks << '\n';
                }
            }
        }
        catch (const std::exception& error)
        {
            ModuleBase::WARNING_QUIT("RI-RS", error.what());
        }
    }
    else { ri_rs.reset(); ri_rs_config.reset(); }
    if (!ri_rs)
#endif
        this->exx_ptr->cal_exx_ions(ucell, input, write_cv);
    this->flag_finish.ions = true;
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::cal_exx_elec(const std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>>& Ds,
                                               const UnitCell& ucell,
                                               const Parallel_Orbitals& pv,
                                               const ModuleSymmetry::Symmetry_rotation* p_symrot)
{
    ModuleBase::TITLE("Exx_LRI_Interface","cal_exx_elec");
    ModuleBase::timer::Scope timer("Exx_LRI_Interface", "cal_exx_elec");
    this->flag_finish.require_ions();
#ifdef __CUDA
    if (ri_rs)
    {
        try
        {
            Exx_LRI<Tdata>& ex=*this->exx_ptr;
            if (ri_rs->bloch) ri_rs->bloch->update(ex.exx_objs.begin()->second.cv,ex.lcaos,Ds,ex);
            else rirs::update_gamma(*ri_rs, Ds, ex, info_global.separate_loop);
        }
        catch (const std::exception& error)
        {
            ModuleBase::WARNING_QUIT("RI-RS", error.what());
        }
    }
    else
#endif
    this->exx_ptr->cal_exx_elec(Ds, ucell, pv, p_symrot);
    this->flag_finish.elec = true;
}

template <typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::cal_exx_fixed_density(
    const module_dm::DensityMatrix<T, double> &dm,
    const UnitCell &ucell,
    const K_Vectors &kv,
    const Parallel_Orbitals &pv,
    const int nspin)
{
    const bool flag_restart = false;
    const bool mix_density = false;
    const std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>> Ds =
        this->prepare_exx_density(dm.get_dmk_vec(), ucell, kv, pv, nspin, flag_restart, nullptr, mix_density);
    const ModuleSymmetry::Symmetry_rotation *rotation =
        this->exx_spacegroup_symmetry && this->exx_ptr->get_info_ri().exx_symmetry_realspace ? &this->symrot_ : nullptr;
    this->cal_exx_elec(Ds, ucell, pv, rotation);
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::cal_exx_force(const int& nat)
{
    ModuleBase::TITLE("Exx_LRI_Interface","cal_exx_force");
    ModuleBase::timer::Scope timer("Exx_LRI_Interface", "cal_exx_force");
    this->flag_finish.require_electrons();
#ifdef __CUDA
    if (ri_rs)
    {
        try
        {
            Exx_LRI<Tdata>& ex=*this->exx_ptr;
            const double cutoff=*std::max_element(ex.orb_cutoff_.begin(),ex.orb_cutoff_.end());
            if (ri_rs->bloch) ri_rs->bloch->differentiate(ex.exx_objs.begin()->second.cv,ex.lcaos,ri_rs->strain,ex);
            else rirs::differentiate(*ri_rs,ex.exx_objs.begin()->second.cv,*ri_rs->cell,ex.lcaos,cutoff,ex);
        }
        catch (const std::exception& error)
        {
            ModuleBase::WARNING_QUIT("RI-RS", error.what());
        }
    }
    else
#endif
    this->exx_ptr->cal_exx_force(nat);
    this->flag_finish.force = true;
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::cal_exx_stress(const double& omega, const double& lat0)
{
    ModuleBase::TITLE("Exx_LRI_Interface","cal_exx_stress");
    this->flag_finish.require_electrons();
#ifdef __CUDA
    if (ri_rs) this->cal_exx_force(ri_rs->cell->nat);
    else
#endif
    this->exx_ptr->cal_exx_stress(omega, lat0);
    this->flag_finish.stress = true;
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::mix_common_density(
    RI_2D_Comm::HybridGaugeComplexDensity& density,
    const UnitCell& ucell,
    const ModuleBase::Vector3<double>& source_A,
    const bool restart)
{
    if (this->exx_ptr->get_info_ri().unfold_hybrid_images)
    {
        if (this->exx_spacegroup_symmetry)
        {
            throw std::invalid_argument("Unfolded hybrid RI requires a full k mesh without space-group reconstruction");
        }
        const K_Vectors& kv = *this->exx_ptr->p_kv;
        const std::array<int, 3> physical_period{{kv.nmp[0], kv.nmp[1], kv.nmp[2]}};
        const ModuleBase::Vector3<double>& k0 = kv.kvec_d.at(0);
        const std::array<double, 3> mesh_origin{{k0.x, k0.y, k0.z}};
        const std::array<double, 3> input_phase = RI_2D_Comm::hybrid_input_phase_per_cell(ucell.latvec, ucell.lat0, source_A);
        RI_2D_Comm::unfold_hybrid_images(density, physical_period,
                                        this->exx_ptr->hybrid_images_period(), mesh_origin, input_phase);
        RI_2D_Comm::mix_common_frame_density(restart, this->mix_common_density_,
                                            this->common_density_layout_, density);
    }
    else
    {
        RI_2D_Comm::mix_hybrid_density(ucell.latvec, ucell.lat0, source_A, restart,
                                     this->mix_common_density_, this->common_density_layout_, density);
    }
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::mix_common_density(
    std::vector<std::map<TA, std::map<TAC, RI::Tensor<double>>>>& density,
    const UnitCell& ucell,
    const ModuleBase::Vector3<double>& source_A,
    const bool restart)
{
    throw std::invalid_argument("sHG EXX density requires complex RI tensors (exx_real_number 0)");
}

template <typename T, typename Tdata>
std::vector<std::map<
    typename Exx_LRI_Interface<T, Tdata>::TA, std::map<typename Exx_LRI_Interface<T, Tdata>::TAC, RI::Tensor<Tdata>>>>
Exx_LRI_Interface<T, Tdata>::prepare_exx_density(
    const std::vector<std::vector<T>> &dmk,
    const UnitCell &ucell,
    const K_Vectors &kv,
    const Parallel_Orbitals &pv,
    const int nspin,
    const bool restart,
    const ModuleBase::Vector3<double> *source_A,
    const bool mix_density)
{
#ifdef __CUDA
    if (ri_rs && (ri_rs->bloch || (ri_rs->linear && !info_global.separate_loop)))
        return rirs::occupied_density<Tdata>(ri_rs->bloch.get(), ucell, kv, dmk, pv, nspin);
#endif
    std::vector<std::vector<T>> restored_storage;
    const std::vector<std::vector<T>>* restored = &dmk;
    if (this->exx_spacegroup_symmetry)
    {
        restored_storage = this->symrot_.restore_dm(kv, dmk, pv.para_2d());
        restored = &restored_storage;
    }
    std::vector<const std::vector<T> *> matrices;
    if (source_A == nullptr && mix_density)
    {
        this->mix_DMk_2D.mix(*restored, restart);
        matrices = this->mix_DMk_2D.get_DMk_out();
    }
    else
    {
        for (const std::vector<T> &block : *restored) matrices.push_back(&block);
    }
#ifdef __CUDA
    if (ri_rs) return RI_2D_Comm::split_m2D_ktoR_gamma<Tdata>(ucell,matrices,pv.para_2d(),nspin);
#endif
    std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>> density = RI_2D_Comm::split_m2D_ktoR<Tdata>(
        ucell, *this->exx_ptr->p_kv, matrices, pv.para_2d(), nspin, this->exx_spacegroup_symmetry);
    if (source_A == nullptr)
    {
        if (this->exx_ptr->get_info_ri().unfold_hybrid_images)
        {
            if (mix_density && this->exx_spacegroup_symmetry)
            {
                throw std::invalid_argument("Unfolded hybrid RI requires a full k mesh");
            }
            const std::array<int, 3> physical_period{{kv.nmp[0], kv.nmp[1], kv.nmp[2]}};
            const ModuleBase::Vector3<double>& k0 = this->exx_ptr->p_kv->kvec_d.at(0);
            const std::array<double, 3> mesh_origin{{k0.x, k0.y, k0.z}};
            const std::array<double, 3> input_phase{{0.0, 0.0, 0.0}};
            RI_2D_Comm::unfold_hybrid_images(density, physical_period,
                                            this->exx_ptr->hybrid_images_period(), mesh_origin, input_phase);
        }
    }
    else if (mix_density)
    {
        this->mix_common_density(density, ucell, *source_A, restart);
    }
    return density;
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::exx_before_all_runners(
    const K_Vectors& kv,
    const UnitCell& ucell,
    const Parallel_Blkcyclic& pv)
{
    ModuleBase::TITLE("Exx_LRI_Interface","exx_before_all_runners");
    this->refresh_symmetry(kv, ucell, pv);
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::refresh_symmetry(
    const K_Vectors& kv, const UnitCell& ucell, const Parallel_Blkcyclic& pv)
{
    ModuleBase::TITLE("Exx_LRI_Interface", "refresh_symmetry");
    this->symrot_.reset_symmetry();
    // initialize the rotation matrix in AO representation
    this->exx_spacegroup_symmetry = (ModuleSymmetry::Symmetry::symm_flag == 1);
    if (this->exx_spacegroup_symmetry)
    {
        const std::array<int, 3>& period = RI_Util::get_Born_vonKarmen_period(kv);
        this->symrot_.find_irred_sector(
            ucell.symm, ucell.atoms,
            ucell.nat, ucell.ntype, ucell.iat2it, ucell.iat2ia,
            RI_Util::get_Born_von_Karmen_cells(period), period, ucell.lat, PARAM.globalv.global_out_dir);
        this->symrot_.set_abfs_Lmax(this->exx_ptr->abfs_Lmax());
        this->symrot_.cal_Ms(kv, ucell.symm, ucell.atoms, ucell.latvec, ucell.lmax,
            ucell.nat, ucell.iat2it, ucell.iat2ia, pv, PARAM.inp.nspin);
    }
}

template <typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::exx_beforescf(
    const int istep,
    const K_Vectors &kv,
    const Charge_Mixing &chgmix,
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Blkcyclic &pv,
    const bool update_symmetry,
    const bool use_gpu)
{
    ModuleBase::TITLE("Exx_LRI_Interface","exx_beforescf");
#ifdef __MPI
    if (this->info_global.cal_exx)
    {
        if (update_symmetry)
        {
            this->refresh_symmetry(kv, ucell, pv);
        }

        if ((this->hexx_loaded_ && !this->restart_exx_)
            || (istep > 0)
            || (PARAM.inp.init_wfc == "file"))
        {
            XC_Functional::set_xc_type(ucell.atoms[0].ncpp.xc_func);
        }
        else
        {
            XC_Functional::set_xc_first_loop(ucell);
        }

        this->refresh_kernels(ucell, kv, orb, use_gpu);
        this->cal_exx_ions(ucell, PARAM.inp);

        if (this->exx_spacegroup_symmetry)
            { this->mix_DMk_2D.set_nks(kv.get_nkstot_nospin() * (PARAM.inp.nspin == 2 ? 2 : 1)); }
        else
            { this->mix_DMk_2D.set_nks(kv.get_nks()); }

        if (this->info_global.separate_loop)
        {
            this->mix_DMk_2D.set_mixing_plain(this->info_global.mixing_beta_for_loop1);
            this->mix_common_density_.set_mixing_plain(this->info_global.mixing_beta_for_loop1);
        }
        else
        {
            this->mix_DMk_2D.set_mixing(chgmix.get_mixing());
            this->mix_common_density_.set_mixing(chgmix.get_mixing());
        }

        // Re-borrow the mixer after mixing_restart reallocates it.
        this->p_chgmix_ = &chgmix;

        // for exx two_level scf
        this->two_level_step = 0;
    }
#endif // __MPI
}

template<typename T, typename Tdata>
void Exx_LRI_Interface<T, Tdata>::exx_eachiterinit(const int istep,
                                                   const UnitCell& ucell,
                                                   const module_dm::DensityMatrix<T, double>& dm,
                                                   const K_Vectors& kv,
                                                   const Parallel_Orbitals& pv,
                                                   const int& iter,
                                                   const elecstate::ElecState& elec)
{
    ModuleBase::TITLE("Exx_LRI_Interface","exx_eachiterinit");
    if (this->info_global.cal_exx)
    {
        if (!this->info_global.separate_loop
            && (this->two_level_step
                || istep > 0
                || PARAM.inp.init_wfc == "file") // non separate loop case
            || (this->info_global.separate_loop
                && (istep > 0 || PARAM.inp.init_wfc == "file")
                && this->two_level_step == 0
                && iter == 1)
           )  // refresh the initial hybrid Hamiltonian for the current geometry
        {
            bool flag_restart = (iter == 1) ? true : false;

            // Re-borrow after mixing_restart reallocates the engine. Restart
            // the DM mixer too if the borrowed history has been discarded.
            if (!this->info_global.separate_loop && this->p_chgmix_ != nullptr)
            {
                const void* cur_mixing = static_cast<const void*>(this->p_chgmix_->get_mixing());
                if (this->last_borrowed_mixing_ != nullptr && cur_mixing != this->last_borrowed_mixing_)
                    { flag_restart = true; }   
                this->last_borrowed_mixing_ = cur_mixing;
                this->mix_DMk_2D.set_mixing(this->p_chgmix_->get_mixing());
                this->mix_common_density_.set_mixing(this->p_chgmix_->get_mixing());
            }

            const elecstate::TDFieldManager* field = elec.pot->td_field_manager();
            const RI_2D_Comm::HybridDensityTime density_time = RI_2D_Comm::hybrid_density_time(istep, iter);
            const bool use_left_density = density_time == RI_2D_Comm::HybridDensityTime::Left;
            const module_dm::DensityMatrix<T, double>& source_density = use_left_density ? *this->dm_last_step : dm;
            const ModuleBase::Vector3<double>* source_A = nullptr;
            if (field != nullptr && field->gauge() == 2)
            {
                source_A = use_left_density ? &field->A_left_ha() : &field->A_right_ha();
            }
            const bool mix_density = true;
            const std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>> Ds = this->prepare_exx_density(
                source_density.get_dmk_vec(), ucell, kv, pv, PARAM.inp.nspin, flag_restart, source_A, mix_density);
            if (this->exx_spacegroup_symmetry && this->exx_ptr->info.exx_symmetry_realspace)
                { this->cal_exx_elec(Ds, ucell, pv, &this->symrot_); }
            else
                { this->cal_exx_elec(Ds, ucell, pv); }
        }
    }
}

template class Exx_LRI_Interface<double, double>;
template class Exx_LRI_Interface<double, std::complex<double>>;
template class Exx_LRI_Interface<std::complex<double>, double>;
template class Exx_LRI_Interface<std::complex<double>, std::complex<double>>;
