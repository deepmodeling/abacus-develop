//=======================
// AUTHOR : Peize Lin
// DATE :   2022-08-17
//=======================

#ifndef EXX_LRI_HPP
#define EXX_LRI_HPP
#include "lri_cv_tools.h"
#include "exx_lri.h"
#include "hybrid_image_domain.h"
#include "source_base/parallel_common.h"
#include "source_base/parallel_reduce.h"
#include "source_base/sph_bessel_recursive.h"
#include "source_cell/unitcell.h"
#include "ri_2d_comm.h"
#include "ri_util.h"
#include "source_lcao/module_ri/exx_abfs_ctor_orbs.h"
#include "source_lcao/module_ri/exx_abfs_io.h"
#include "source_lcao/module_ri/conv_coulomb_pot_k.h"
#include "source_base/tool_title.h"
#include "source_base/timer.h"
#include "source_lcao/module_ri/mix_dmk_2d.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_io/module_parameter/parameter.h"

#include <RI/distribute/Distribute_Equally.h>
#include <RI/global/Map_Operator-3.h>

#include <fstream>
#include <stdexcept>
#include <string>

#if defined(__GLIBC__)
#include <malloc.h>
#endif

template<typename Tdata>
void Exx_LRI<Tdata>::init(const MPI_Comm &mpi_comm_in,
                          const UnitCell &ucell,
                          const K_Vectors &kv_in,
                          const LCAO_Orbitals& orb,
                          const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& abfs_in)
{
    this->init(
        mpi_comm_in,
        ucell,
        kv_in,
        orb,
        abfs_in,
        false);
}

template <typename Tdata>
void Exx_LRI<Tdata>::init(
    const MPI_Comm &mpi_comm_in,
    const UnitCell &ucell,
    const K_Vectors &kv_in,
    const LCAO_Orbitals &orb,
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> &abfs_in,
    const bool use_gpu)
{
    ModuleBase::TITLE("Exx_LRI","init");
    ModuleBase::timer::start("Exx_LRI", "init");

    ion_cache_.clear();
    this->mpi_comm = mpi_comm_in;
    this->p_kv = &kv_in;
    this->orb_cutoff_ = orb.cutoffs();
#ifdef __GPU_RI
    track_b.reset();
    if(use_gpu && std::getenv("S2_DIAG")) diag_orb=&orb;
    const char* opt=std::getenv("ABACUS_TRACK_B");
    if(use_gpu && opt && (std::string(opt)=="6" || std::string(opt)=="8"))
    {
        if (!std::is_same<Tdata,double>::value || PARAM.inp.nspin>2 ||
            Parallel_Common::comm_size(mpi_comm_in)!=1 ||
            kv_in.get_nkstot_nospin()!=1 || kv_in.kvec_d[0].norm()>1e-12 ||
            PARAM.inp.dft_functional!="hse" || PARAM.inp.calculation!="scf" ||
            ((PARAM.inp.cal_force || PARAM.inp.cal_stress) &&
             (!std::getenv("DERIVATIVES") || PARAM.inp.nspin!=1 || !std::getenv("NORMALIZE") ||
              !std::getenv("DOMAIN") || !(std::atof(std::getenv("DOMAIN"))>0))) ||
            fabs(std::stod(PARAM.inp.exx_erfc_omega.at(0))-.11)>1e-10)
            throw std::invalid_argument("Track B requires single-rank real Gamma HSE06 SCF with nspin=1/2. Derivatives require nspin=1, DERIVATIVES, NORMALIZE and positive DOMAIN.");
        track_b=s2::prepare(ucell,orb,mpi_comm_in,std::atoi(opt));
        ModuleBase::timer::end("Exx_LRI","init");
        return;
    }
#endif

    this->lcaos = Exx_Abfs::Construct_Orbs::change_orbs( orb, this->info.kmesh_times );
    Exx_Abfs::Construct_Orbs::filter_empty_orbs(this->lcaos);

    if(abfs_in.empty())
    {
        const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>
            abfs_same_atom = Exx_Abfs::Construct_Orbs::abfs_same_atom(ucell, orb, this->lcaos, this->info.kmesh_times, this->info.pca_threshold );
        if(this->info.files_abfs.empty())
            { this->abfs = abfs_same_atom;}
        else
            { this->abfs = Exx_Abfs::IO::construct_abfs( abfs_same_atom, orb, this->info.files_abfs, this->info.kmesh_times ); 	}
    }
    else
    {
        this->abfs = abfs_in;
    }
    Exx_Abfs::Construct_Orbs::filter_empty_orbs(this->abfs);
    Exx_Abfs::Construct_Orbs::print_orbs_size(ucell, this->abfs, GlobalV::ofs_running);

    for( size_t T=0; T!=this->abfs.size(); ++T )
    {
        this->abfs_Lmax_ = std::max(this->abfs_Lmax_, static_cast<int>(this->abfs[T].size())-1);
    }

    this->exx_objs.clear();
    const auto settings = RI_Util::update_coulomb_settings(this->info.coulomb_param, ucell, this->p_kv);
    this->MGT = std::make_shared<ORB_gaunt_table>();
    this->refresh_coulomb(
        ucell,
        orb,
        settings,
        use_gpu);

    // The radial interpolation tables now own the integrals used by EXX.
    // Retain the Bessel objects for existing consumers, but release their cache.
    std::size_t workspace_bytes = 0;
    for (ModuleBase::Sph_Bessel_Recursive::D2& table : ModuleBase::Sph_Bessel_Recursive_Pool::D2::sb_pool)
    {
        workspace_bytes += table.release_workspace();
    }
    std::cout << " Bessel table workspace released (bytes): " << workspace_bytes << std::endl;

    ModuleBase::timer::end("Exx_LRI", "init");
}

template<typename Tdata>
void Exx_LRI<Tdata>::rebuild_coulomb(const UnitCell& ucell, const LCAO_Orbitals& orb,
                                     const CoulombSettings& settings, bool use_gpu)
{
#ifdef __MPI
    const Parallel_Common::SharedMemoryContext sharing(this->mpi_comm);
#else
    const Parallel_Common::SharedMemoryContext sharing;
#endif

    for (auto object = this->exx_objs.begin(); object != this->exx_objs.end();)
    {
        if (settings.count(object->first) == 0)
        {
            object = this->exx_objs.erase(object);
        }
        else
        {
            ++object;
        }
    }
    for (const auto& settings_list : settings)
    {
        const auto previous = this->coulomb_settings.find(settings_list.first);
        const bool unchanged = previous != this->coulomb_settings.end()
                               && previous->second == settings_list.second;
        if (unchanged && this->exx_objs.count(settings_list.first) != 0)
        {
            continue;
        }

        // Discard interpolation and point-value caches belonging to the old kernel.
        // In particular, reusing Matrix_Orbs maps would retain old entries inserted by init().
        this->exx_objs.erase(settings_list.first);
        auto& object = this->exx_objs[settings_list.first];
        object.abfs_ccp = Conv_Coulomb_Pot_K::cal_orbs_ccp(
            this->abfs, settings_list.second.second, this->info.ccp_rmesh_times);
        const double kernel_support = Conv_Coulomb_Pot_K::spencer_support_radius(settings_list.second.second);
        object.cv.set_orbitals(
            ucell,
            orb,
            this->lcaos,
            this->abfs,
            object.abfs_ccp,
            this->info.kmesh_times,
            this->MGT,
            settings_list.second.first,
            use_gpu,
            sharing,
            kernel_support);
        object.cv.set_info_ri(&this->info);
        if (settings_list.first == Conv_Coulomb_Pot_K::Coulomb_Method::Ewald)
        {
            const int evq_abfs_Lmax = this->abfs_Lmax_;
            object.evq.init(ucell, orb, this->mpi_comm, this->p_kv, this->lcaos, this->abfs,
                            settings_list.second.second, this->MGT, this->info.ccp_rmesh_times,
                            this->info.kmesh_times, evq_abfs_Lmax);
        }
    }
}

template <typename Tdata>
void Exx_LRI<Tdata>::init_spencer(
    const MPI_Comm& mpi_comm_in,
    const UnitCell& ucell,
    const K_Vectors& kv_in,
    const LCAO_Orbitals& orb,
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& abfs_in)
{
    ModuleBase::TITLE("Exx_LRI", "init_spencer");
    ModuleBase::timer::start("Exx_LRI", "init_spencer");

    ion_cache_.clear();
    this->mpi_comm = mpi_comm_in;
    this->p_kv = &kv_in;
    this->orb_cutoff_ = orb.cutoffs();

    this->lcaos = Exx_Abfs::Construct_Orbs::change_orbs(orb, this->info.kmesh_times);
    Exx_Abfs::Construct_Orbs::filter_empty_orbs(this->lcaos);

    if (abfs_in.empty())
    {
        const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> abfs_same_atom
            = Exx_Abfs::Construct_Orbs::abfs_same_atom(
                ucell, orb, this->lcaos, this->info.kmesh_times, this->info.pca_threshold);
        if (this->info.files_abfs.empty())
            { this->abfs = abfs_same_atom; }
        else
            { this->abfs = Exx_Abfs::IO::construct_abfs(abfs_same_atom, orb, this->info.files_abfs, this->info.kmesh_times); }
    }
    else
    {
        this->abfs = abfs_in;
    }
    Exx_Abfs::Construct_Orbs::filter_empty_orbs(this->abfs);
    Exx_Abfs::Construct_Orbs::print_orbs_size(ucell, this->abfs, GlobalV::ofs_running);

    for (size_t T = 0; T != this->abfs.size(); ++T)
    {
        this->abfs_Lmax_ = std::max(this->abfs_Lmax_, static_cast<int>(this->abfs[T].size()) - 1);
    }

    this->exx_objs.clear();
    this->coulomb_settings.clear();
    this->coulomb_settings[Conv_Coulomb_Pot_K::Coulomb_Method::Center2] = std::make_pair(
            true, ExxLriDetail::build_center2_cut_coulomb_param(this->info.coulomb_param, ucell, kv_in));

    this->MGT = std::make_shared<ORB_gaunt_table>();
    const auto center2_settings = this->coulomb_settings.find(Conv_Coulomb_Pot_K::Coulomb_Method::Center2);
    if (center2_settings == this->coulomb_settings.end())
        { throw std::invalid_argument("Exx_LRI::init_spencer failed to prepare Center2 settings."); }

    this->exx_objs[Conv_Coulomb_Pot_K::Coulomb_Method::Center2].abfs_ccp = Conv_Coulomb_Pot_K::cal_orbs_ccp_spencer(
        this->abfs,
        center2_settings->second.second,
        this->info.ccp_rmesh_times);
    this->exx_objs[Conv_Coulomb_Pot_K::Coulomb_Method::Center2].cv.set_orbitals(
        ucell,
        orb,
        this->lcaos,
        this->abfs,
        this->exx_objs[Conv_Coulomb_Pot_K::Coulomb_Method::Center2].abfs_ccp,
        this->info.kmesh_times,
        this->MGT,
        center2_settings->second.first,
        false);
    this->exx_objs[Conv_Coulomb_Pot_K::Coulomb_Method::Center2].cv.set_info_ri(&this->info);

    ModuleBase::timer::end("Exx_LRI", "init_spencer");
}


template<typename Tdata>
void Exx_LRI<Tdata>::cal_exx_ions(const UnitCell& ucell, const bool write_cv,
                                  const bool calculate_force, const bool calculate_stress, const bool unfolded_td)
{
    ModuleBase::TITLE("Exx_LRI","cal_exx_ions");
    ModuleBase::timer::start("Exx_LRI", "cal_exx_ions");
    const std::string& output_dir = PARAM.globalv.global_out_dir;

    // init_radial_table_ions( cal_atom_centres_core(atom_pairs_core_origin), atom_pairs_core_origin );

    // this->m_abfsabfs.init_radial_table(Rradial);
    // this->m_abfslcaos_lcaos.init_radial_table(Rradial);

    std::vector<TA> atoms(ucell.nat);
    for(int iat=0; iat<ucell.nat; ++iat)
        { atoms[iat] = iat; }
    std::map<TA,TatomR> atoms_pos;
    for(int iat=0; iat<ucell.nat; ++iat)
        { atoms_pos[iat] = RI_Util::Vector3_to_array3( ucell.atoms[ ucell.iat2it[iat] ].tau[ ucell.iat2ia[iat] ] ); }
    const std::array<TatomR,Ndim> latvec
        = {RI_Util::Vector3_to_array3(ucell.a1),
           RI_Util::Vector3_to_array3(ucell.a2),
           RI_Util::Vector3_to_array3(ucell.a3)};
    const std::array<Tcell,Ndim> period = {this->p_kv->nmp[0], this->p_kv->nmp[1], this->p_kv->nmp[2]};

    // std::max(3) for gamma_only, list_A2 should contain cell {-1,0,1}. In the future distribute will be neighbour.
    const std::array<Tcell,Ndim> period_Vs = LRI_CV_Tools::cal_latvec_range<Tcell>(1+this->info.ccp_rmesh_times, ucell, orb_cutoff_);
    const std::array<Tcell, Ndim> period_Cs = LRI_CV_Tools::cal_latvec_range<Tcell>(2, ucell, orb_cutoff_);
    const bool cal_dCV = (calculate_force || calculate_stress) && !unfolded_td;
    if (unfolded_td && calculate_stress)
    {
        throw std::invalid_argument("Unfolded hybrid RI stress is not yet implemented");
    }
    const bool use_retained_images = this->info.unfold_hybrid_images && !cal_dCV;
    if (this->info.unfold_hybrid_images && cal_dCV)
    {
        // Derivatives have independent thresholds. Cover their full integration range before storing dV.
        RI_2D_Comm::ImageCell c_extent;
        RI_2D_Comm::ImageCell v_extent;
        for (int d = 0; d < 3; ++d)
        {
            c_extent[d] = period_Cs[d] / 2;
            v_extent[d] = period_Vs[d] / 2;
        }
        this->hybrid_images_period_ = RI_2D_Comm::hybrid_image_period(c_extent, v_extent);
        this->exx_lri.set_parallel(this->mpi_comm, atoms_pos, latvec, this->hybrid_images_period_);
    }
    else
    {
        this->exx_lri.set_parallel(this->mpi_comm, atoms_pos, latvec, period);
    }
    const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA,std::array<Tcell,Ndim>>>>>
        list_As_Vs = RI::Distribute_Equally::distribute_atoms_periods(this->mpi_comm, atoms, period_Vs, 2, false);

    std::map<TA,std::map<TAC,RI::Tensor<Tdata>>> Vs;
    std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>> dVs;
    for(const auto &settings_list : this->coulomb_settings)
    {
        std::map<TA,std::map<TAC,RI::Tensor<Tdata>>>
            Vs_temp = this->exx_objs[settings_list.first].cv.cal_Vs(ucell,
                list_As_Vs.first, list_As_Vs.second[0],
                {{"writable_Vws",true}});
        this->exx_objs[settings_list.first].cv.Vws = LRI_CV_Tools::get_CVws(ucell,Vs_temp);
        if (settings_list.first == Conv_Coulomb_Pot_K::Coulomb_Method::Ewald)
        {
            this->exx_objs[settings_list.first].evq.init_ions(ucell, period_Vs);
            const auto &coulomb_param = settings_list.second.second;
            std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_ewald;
            for(const auto &param_list : coulomb_param)
            {
                std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_ewald_temp;
                switch(param_list.first)
                {
                    case Conv_Coulomb_Pot_K::Coulomb_Type::Fock:
                    {
                        double chi = this->exx_objs[settings_list.first].evq.get_singular_chi(ucell, param_list.second, 2.0);
                        Vs_ewald_temp =  this->exx_objs[settings_list.first].evq.cal_Vs(ucell, chi, Vs_temp);
                        break;
                    }
                    default:
                    {
                        throw std::invalid_argument( std::string(__FILE__) + " line " + std::to_string(__LINE__) );
                    }
                }
                // Vs_temp cannot be covered here
                Vs_ewald = Vs_ewald.empty() ? Vs_ewald_temp : LRI_CV_Tools::add(Vs_ewald, Vs_ewald_temp);
            }
            Vs_temp = Vs_ewald;
        }
        Vs = Vs.empty() ? Vs_temp : LRI_CV_Tools::add(Vs, Vs_temp);

        if (cal_dCV)
        {
            std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>>
                dVs_temp = this->exx_objs[settings_list.first].cv.cal_dVs(ucell,
                    list_As_Vs.first, list_As_Vs.second[0],
                    {{"writable_dVws",true}});
            this->exx_objs[settings_list.first].cv.dVws = LRI_CV_Tools::get_dCVws(ucell,dVs_temp);
            dVs = dVs.empty() ? dVs_temp : LRI_CV_Tools::add(dVs, dVs_temp);
        }
    }
    if (write_cv && GlobalV::MY_RANK == 0)
    {
        LRI_CV_Tools::write_Vs_abf(Vs, output_dir + "Vs");
    }
    if (!use_retained_images)
    {
        this->exx_lri.set_Vs(std::move(Vs), this->info.V_threshold);
    }

    if (cal_dCV)
    {
        std::array<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>, Ndim>
            dVs_order = LRI_CV_Tools::change_order(std::move(dVs));
        this->exx_lri.set_dVs(std::move(dVs_order), this->info.V_grad_threshold);
        if(calculate_stress)
        {
            std::array<std::array<std::map<TA,std::map<TAC,RI::Tensor<Tdata>>>,3>,3> dVRs = LRI_CV_Tools::cal_dMRs(ucell,dVs_order);
            this->exx_lri.set_dVRs(std::move(dVRs), this->info.V_grad_R_threshold);
        }
    }

    const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA,std::array<Tcell,Ndim>>>>>
        list_As_Cs = RI::Distribute_Equally::distribute_atoms_periods(this->mpi_comm, atoms, period_Cs, 2, false);

    std::map<TA,std::map<TAC,RI::Tensor<Tdata>>> Cs;
    std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, 3>>> dCs;
    for(const auto &settings_list : this->coulomb_settings)
    {
        if(settings_list.second.first)
        {
            std::pair<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>,
                std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, 3>>>>
                    Cs_dCs = this->exx_objs[settings_list.first].cv.cal_Cs_dCs(
                        ucell,
                        list_As_Cs.first, list_As_Cs.second[0],
                        { {"cal_dC",cal_dCV},
                        {"writable_Cws",true}, {"writable_dCws",true}, {"writable_Vws",false}, {"writable_dVws",false}});
            std::map<TA,std::map<TAC,RI::Tensor<Tdata>>> &Cs_temp = std::get<0>(Cs_dCs);
            this->exx_objs[settings_list.first].cv.Cws = LRI_CV_Tools::get_CVws(ucell,Cs_temp);
            Cs = Cs.empty() ? Cs_temp : LRI_CV_Tools::add(Cs, Cs_temp);

            if (cal_dCV)
            {
                std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, 3>>> &dCs_temp = std::get<1>(Cs_dCs);
                this->exx_objs[settings_list.first].cv.dCws = LRI_CV_Tools::get_dCVws(ucell,dCs_temp);
                dCs = dCs.empty() ? dCs_temp : LRI_CV_Tools::add(dCs, dCs_temp);
            }
        }
    }
    if (write_cv && GlobalV::MY_RANK == 0)
    {
        LRI_CV_Tools::write_Cs_ao(Cs, output_dir + "Cs");
    }
    if (use_retained_images)
    {
        RI_2D_Comm::ImageCell c_extent = RI_2D_Comm::retained_image_extent(Cs, this->info.C_threshold);
        RI_2D_Comm::ImageCell v_extent = RI_2D_Comm::retained_image_extent(Vs, this->info.V_threshold);
        for (int d = 0; d < 3; ++d)
        {
            Parallel_Reduce::reduce_max(c_extent[d]);
            Parallel_Reduce::reduce_max(v_extent[d]);
        }
        const RI_2D_Comm::ImageCell image_period = RI_2D_Comm::hybrid_image_period(c_extent, v_extent);
        if (image_period != this->hybrid_images_period_
            && RI::MPI_Wrapper::mpi_get_rank(this->mpi_comm) == 0)
        {
            std::cout << "RI_HYBRID_IMAGE_PERIOD " << image_period[0] << " " << image_period[1]
                      << " " << image_period[2] << " physical_mesh " << period[0] << " " << period[1]
                      << " " << period[2] << std::endl;
        }
        this->hybrid_images_period_ = image_period;
        this->exx_lri.set_parallel(this->mpi_comm, atoms_pos, latvec, this->hybrid_images_period_);
        this->exx_lri.set_Vs(Vs, this->info.V_threshold);
    }
    this->exx_lri.set_Cs(std::move(Cs), this->info.C_threshold);

    if (cal_dCV)
    {
        std::array<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>, Ndim>
            dCs_order = LRI_CV_Tools::change_order(std::move(dCs));
        this->exx_lri.set_dCs(std::move(dCs_order), this->info.C_grad_threshold);
        if(calculate_stress)
        {
            std::array<std::array<std::map<TA,std::map<TAC,RI::Tensor<Tdata>>>,3>,3> dCRs = LRI_CV_Tools::cal_dMRs(ucell,dCs_order);
            this->exx_lri.set_dCRs(std::move(dCRs), this->info.C_grad_R_threshold);
        }
    }
    // Electronic, force and stress contractions use LibRI's distributed tensors.
    // The original integral lookup caches are no longer needed for this ionic step.
    for (std::pair<const Conv_Coulomb_Pot_K::Coulomb_Method, Exx_Obj<Tdata>>& object : this->exx_objs)
    {
        object.second.cv.clear_cache();
    }
    ModuleBase::timer::end("Exx_LRI", "cal_exx_ions");
}

    #if 0
    template <typename Tdata>
    void Exx_LRI<Tdata>::cal_cut_coulomb_cs(
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_cut,
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Cs,
        const UnitCell& ucell,
        const bool write_cv)
{
    ModuleBase::TITLE("Exx_LRI", "cal_cut_coulomb_cs");
    ModuleBase::timer::start("Exx_LRI", "cal_cut_coulomb_cs");

    std::vector<TA> atoms(ucell.nat);
    for(int iat=0; iat<ucell.nat; ++iat)
        atoms[iat] = iat;
    std::map<TA,TatomR> atoms_pos;
    for(int iat=0; iat<ucell.nat; ++iat)
        atoms_pos[iat] = RI_Util::Vector3_to_array3( ucell.atoms[ucell.iat2it[iat]].tau[ucell.iat2ia[iat]] );
    const std::array<TatomR,Ndim> latvec
        = {RI_Util::Vector3_to_array3(ucell.a1),
           RI_Util::Vector3_to_array3(ucell.a2),
           RI_Util::Vector3_to_array3(ucell.a3)};
    const std::array<Tcell,Ndim> period = {this->p_kv->nmp[0], this->p_kv->nmp[1], this->p_kv->nmp[2]};

    this->exx_lri.set_parallel(this->mpi_comm, atoms_pos, latvec, period);

    // std::max(3) for gamma_only, list_A2 should contain cell {-1,0,1}. In the future distribute will be neighbour.
    const std::array<Tcell, Ndim> period_Vs
        = LRI_CV_Tools::cal_latvec_range<Tcell>(1 + this->info.ccp_rmesh_times, ucell, orb_cutoff_);
    const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA,std::array<Tcell,Ndim>>>>>
        list_As_Vs = RI::Distribute_Equally::distribute_atoms_periods(this->mpi_comm, atoms, period_Vs, 2, false);

    std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>> dVs;
    for(const auto &settings_list : this->coulomb_settings)
    {
        if(!settings_list.second.first) continue;
        std::map<TA,std::map<TAC,RI::Tensor<Tdata>>>
            Vs_temp = this->exx_objs[settings_list.first].cv.cal_Vs(ucell,
                list_As_Vs.first, list_As_Vs.second[0],
                {{"writable_Vws",true}});
        this->exx_objs[settings_list.first].cv.Vws = LRI_CV_Tools::get_CVws(ucell,Vs_temp);

        // ======rotate ABFs begin======
        int flag = 0;
        for (const auto& IJRc: this->exx_objs[settings_list.first].cv.Vws)
        {
            const TA& I = IJRc.first;
            const auto& JRc = IJRc.second;
            for (const auto& JRc_tensor: JRc)
            {
                const TA& J = JRc_tensor.first;
                const auto Rc = JRc_tensor.second;
                for (const auto& Rc_tensor: Rc)
                {
                    const auto& R = Rc_tensor.first;
                    flag += 1;
                }
            }
        }
        std::cout << "Coulomb: number of atom-pairs inside atomic overlap is " << flag << ". " << std::endl;
        if (this->info.coul_moment == true)
        {
            double hf_Rcut = std::pow(0.75 * this->p_kv->get_nkstot_nospin() * ucell.omega / (ModuleBase::PI), 1.0 / 3.0);
            // To cal Cs, we still cal all Vs(R) in r space
            // moment_abfs->cal_VR(ucell,
            //					 this->abfs,
            //					 list_As_Vs,
            //					 orb_cutoff_,
            //					 hf_Rcut,
            //					 this->exx_objs[settings_list.first].cv,
            //					 Vs_cut);
            delete moment_abfs;
            moment_abfs = nullptr;
            malloc_trim(0);
        }

        flag = 0;
        for (const auto& IJRc: this->exx_objs[settings_list.first].cv.Vws)
        {
            const auto& JRc = IJRc.second;
            for (const auto& JRc_tensor: JRc)
            {
                const auto Rc = JRc_tensor.second;
                for (const auto& Rc_tensor: Rc)
                {
                    flag += 1;
                }
            }
        }
        std::cout << "Coulomb: number of all atom-pairs is " << flag << ". " << std::endl;
        // ======rotate ABFs end======
        
        Vs_cut = Vs.empty() ? Vs_temp : LRI_CV_Tools::add(Vs_cut, Vs_temp);

        if(PARAM.inp.cal_force || PARAM.inp.cal_stress)
        {
            std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>>
                dVs_temp = this->exx_objs[settings_list.first].cv.cal_dVs(ucell,
                    list_As_Vs.first, list_As_Vs.second[0],
                    {{"writable_dVws",true}});
            this->exx_objs[settings_list.first].cv.dVws = LRI_CV_Tools::get_dCVws(ucell,dVs_temp);
            dVs = dVs.empty() ? dVs_temp : LRI_CV_Tools::add(dVs, dVs_temp);
        }
    }

    if (write_cv && GlobalV::MY_RANK == 0)
    {
        LRI_CV_Tools::write_Vs_abf(Vs_cut, PARAM.globalv.global_out_dir + "Vs_cut");
    }
    this->exx_lri.set_Vs(std::move(Vs_cut), this->info.V_threshold);

    if(PARAM.inp.cal_force || PARAM.inp.cal_stress)
    {
        std::map<TA,std::map<TAC,std::array<RI::Tensor<Tdata>,Ndim>>> dVs
            = this->exx_objs[coulomb_method].cv.cal_dVs(ucell,
                list_As_Vs.first, list_As_Vs.second[0],
                {{"writable_dVws",true}});
        this->exx_objs[coulomb_method].cv.dVws = LRI_CV_Tools::get_dCVws(ucell,dVs);

        std::array<std::map<TA,std::map<TAC,RI::Tensor<Tdata>>>,Ndim> dVs_order
            = LRI_CV_Tools::change_order(std::move(dVs));
        this->exx_lri.set_dVs(std::move(dVs_order), this->info.V_grad_threshold);
        if(PARAM.inp.cal_stress)
        {
            std::array<std::array<std::map<TA,std::map<TAC,RI::Tensor<Tdata>>>,3>,3> dVRs
                = LRI_CV_Tools::cal_dMRs(ucell,dVs_order);
            this->exx_lri.set_dVRs(std::move(dVRs), this->info.V_grad_R_threshold);
        }
    }

    const std::array<Tcell,Ndim> period_Cs = LRI_CV_Tools::cal_latvec_range<Tcell>(2, ucell,orb_cutoff_);
    const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA,std::array<Tcell,Ndim>>>>>
        list_As_Cs = RI::Distribute_Equally::distribute_atoms_periods(this->mpi_comm, atoms, period_Cs, 2, false);
    std::pair<std::map<TA,std::map<TAC,RI::Tensor<Tdata>>>,
              std::map<TA,std::map<TAC,std::array<RI::Tensor<Tdata>,3>>>>
        Cs_dCs = this->exx_objs[coulomb_method].cv.cal_Cs_dCs(ucell,
            list_As_Cs.first, list_As_Cs.second[0],
            {{"cal_dC",PARAM.inp.cal_force||PARAM.inp.cal_stress},
             {"writable_Cws",true},
             {"writable_dCws",true},
             {"writable_Vws",false},
             {"writable_dVws",false}});
    Cs = std::get<0>(Cs_dCs);
    this->exx_objs[coulomb_method].cv.Cws = LRI_CV_Tools::get_CVws(ucell,Cs);
    if(write_cv && GlobalV::MY_RANK==0)
    {
        LRI_CV_Tools::write_Cs_ao(Cs, PARAM.globalv.global_out_dir + "Cs");
    }
    this->exx_lri.set_Cs(Cs, this->info.C_threshold);

    if(PARAM.inp.cal_force || PARAM.inp.cal_stress)
    {
        std::map<TA,std::map<TAC,std::array<RI::Tensor<Tdata>,3>>>& dCs = std::get<1>(Cs_dCs);
        this->exx_objs[coulomb_method].cv.dCws = LRI_CV_Tools::get_dCVws(ucell,dCs);
        std::array<std::map<TA,std::map<TAC,RI::Tensor<Tdata>>>,Ndim> dCs_order
            = LRI_CV_Tools::change_order(std::move(dCs));
        this->exx_lri.set_dCs(std::move(dCs_order), this->info.C_grad_threshold);
        if(PARAM.inp.cal_stress)
        {
            std::array<std::array<std::map<TA,std::map<TAC,RI::Tensor<Tdata>>>,3>,3> dCRs
                = LRI_CV_Tools::cal_dMRs(ucell,dCs_order);
            this->exx_lri.set_dCRs(std::move(dCRs), this->info.C_grad_R_threshold);
        }
    }
    ModuleBase::timer::end("Exx_LRI", "cal_cut_coulomb_cs");
}

template <typename Tdata>
void Exx_LRI<Tdata>::cal_ewald_coulomb(
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_full,
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Cs,
    const UnitCell& ucell,
    const bool write_cv)
{
    ModuleBase::TITLE("Exx_LRI", "cal_ewald_coulomb");
    ModuleBase::timer::start("Exx_LRI", "cal_ewald_coulomb");

    std::vector<TA> atoms(ucell.nat);
    for (int iat = 0; iat < ucell.nat; ++iat)
        atoms[iat] = iat;
    std::map<TA, TatomR> atoms_pos;
    for (int iat = 0; iat < ucell.nat; ++iat)
        atoms_pos[iat] = RI_Util::Vector3_to_array3(ucell.atoms[ucell.iat2it[iat]].tau[ucell.iat2ia[iat]]);
    const std::array<TatomR, Ndim> latvec = {
        RI_Util::Vector3_to_array3(ucell.a1),
        RI_Util::Vector3_to_array3(ucell.a2),
        RI_Util::Vector3_to_array3(ucell.a3)};
    const std::array<Tcell, Ndim> period = {this->p_kv->nmp[0], this->p_kv->nmp[1], this->p_kv->nmp[2]};

    this->exx_lri.set_parallel(this->mpi_comm, atoms_pos, latvec, period);

    // std::max(3) for gamma_only, list_A2 should contain cell {-1,0,1}. In the future distribute will be neighbour.
    const std::array<Tcell, Ndim> period_Vs
        = LRI_CV_Tools::cal_latvec_range<Tcell>(1 + this->info.ccp_rmesh_times, ucell, orb_cutoff_);
    const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA, std::array<Tcell, Ndim>>>>> list_As_Vs
        = RI::Distribute_Equally::distribute_atoms_periods(this->mpi_comm, atoms, period_Vs, 2, false);

    std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>> dVs;
    for (const auto& settings_list: this->coulomb_settings)
    {
        if (!settings_list.second.first)
            continue;
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_temp
            = this->exx_objs[settings_list.first].cv.cal_Vs(
                ucell,
                list_As_Vs.first,
                list_As_Vs.second[0],
                {{"writable_Vws", true}});
        this->exx_objs[settings_list.first].cv.Vws = LRI_CV_Tools::get_CVws(ucell, Vs_temp);

        // ======rotate ABFs begin======
        int flag = 0;
        for (const auto& IJRc: this->exx_objs[settings_list.first].cv.Vws)
        {
            const TA& I = IJRc.first;
            const auto& JRc = IJRc.second;
            for (const auto& JRc_tensor: JRc)
            {
                const TA& J = JRc_tensor.first;
                const auto Rc = JRc_tensor.second;
                for (const auto& Rc_tensor: Rc)
                {
                    const auto& R = Rc_tensor.first;
                    flag += 1;
                }
            }
        }
        std::cout << "Coulomb: number of atom-pairs inside atomic overlap is " << flag << ". " << std::endl;
        if (this->info.coul_moment == true)
        {
            double hf_Rcut = std::pow(0.75 * this->p_kv->get_nkstot_nospin() * ucell.omega / (ModuleBase::PI), 1.0 / 3.0);
            // To cal Cs, we still cal all Vs(R) in r space
            // moment_abfs->cal_VR(ucell,
            //					 this->abfs,
            //					 list_As_Vs,
            //					 orb_cutoff_,
            //					 hf_Rcut,
            //					 this->exx_objs[settings_list.first].cv,
            //					 Vs_full);
            delete moment_abfs;
            moment_abfs = nullptr;
            malloc_trim(0);
        }

        flag = 0;
        for (const auto& IJRc: this->exx_objs[settings_list.first].cv.Vws)
        {
            const auto& JRc = IJRc.second;
            for (const auto& JRc_tensor: JRc)
            {
                const auto Rc = JRc_tensor.second;
                for (const auto& Rc_tensor: Rc)
                {
                    flag += 1;
                }
            }
        }
        std::cout << "Coulomb: number of all atom-pairs is " << flag << ". " << std::endl;
        // ======rotate ABFs end======

        if (settings_list.first == Conv_Coulomb_Pot_K::Coulomb_Method::Ewald)
        {
            this->exx_objs[settings_list.first].evq.init_ions(ucell, period_Vs);
            const auto& coulomb_param = settings_list.second.second;
            std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_ewald;
            for (const auto& param_list: coulomb_param)
            {
                std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_ewald_temp;
                switch (param_list.first)
                {
                case Conv_Coulomb_Pot_K::Coulomb_Type::Fock: {
                    double chi
                        = this->exx_objs[settings_list.first].evq.get_singular_chi(ucell, param_list.second, 2.0);
                    Vs_ewald_temp = this->exx_objs[settings_list.first].evq.cal_Vs(ucell, chi, Vs_temp);
                    break;
                }
                default: {
                    throw std::invalid_argument(std::string(__FILE__) + " line " + std::to_string(__LINE__));
                }
                }
                // Vs_temp cannot be covered here
                Vs_ewald = Vs_ewald.empty() ? Vs_ewald_temp : LRI_CV_Tools::add(Vs_ewald, Vs_ewald_temp);
            }
            Vs_temp = Vs_ewald;
        }

        Vs_full = Vs.empty() ? Vs_temp : LRI_CV_Tools::add(Vs_full, Vs_temp);
    }

    if (write_cv && GlobalV::MY_RANK == 0)
    {
        LRI_CV_Tools::write_Vs_abf(Vs_full, PARAM.globalv.global_out_dir + "Vs_full");
    }
    // this->exx_lri.set_Vs(std::move(Vs_full), this->info.V_threshold);

    // const std::array<Tcell,Ndim> period_Cs = LRI_CV_Tools::cal_latvec_range<Tcell>(2, ucell,orb_cutoff_);
    // const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA,std::array<Tcell,Ndim>>>>>
    // 	list_As_Cs = RI::Distribute_Equally::distribute_atoms_periods(this->mpi_comm, atoms, period_Cs, 2, false);
    // std::pair<std::map<TA,std::map<TAC,RI::Tensor<Tdata>>>,
    // 		  std::map<TA,std::map<TAC,std::array<RI::Tensor<Tdata>,3>>>>
    // 	Cs_dCs = this->exx_objs[coulomb_method].cv.cal_Cs_dCs(ucell,
    // 		list_As_Cs.first, list_As_Cs.second[0],
    // 		{{"cal_dC",PARAM.inp.cal_force||PARAM.inp.cal_stress},
    // 		 {"writable_Cws",true},
    // 		 {"writable_dCws",true},
    // 		 {"writable_Vws",false},
    // 		 {"writable_dVws",false}});
    // Cs = std::get<0>(Cs_dCs);
    // this->exx_objs[coulomb_method].cv.Cws = LRI_CV_Tools::get_CVws(ucell,Cs);
    // if(write_cv && GlobalV::MY_RANK==0)
    // {
    // 	LRI_CV_Tools::write_Cs_ao(Cs, PARAM.globalv.global_out_dir + "Cs");
    // }
    // this->exx_lri.set_Cs(Cs, this->info.C_threshold);
    ModuleBase::timer::end("Exx_LRI", "cal_ewald_coulomb");
}
    #endif

template <typename Tdata>
void Exx_LRI<Tdata>::cal_cut_coulomb_cs(
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_cut,
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Cs,
    const UnitCell& ucell,
    const bool write_cv)
{
    ModuleBase::TITLE("Exx_LRI", "cal_cut_coulomb_cs");
    ModuleBase::timer::start("Exx_LRI", "cal_cut_coulomb_cs");

    ion_cache_.clear();
    std::vector<TA> atoms(ucell.nat);
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        atoms[iat] = iat;
    }
    std::map<TA, TatomR> atoms_pos;
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        atoms_pos[iat] = RI_Util::Vector3_to_array3(ucell.atoms[ucell.iat2it[iat]].tau[ucell.iat2ia[iat]]);
    }
    const std::array<TatomR, Ndim> latvec = {
        RI_Util::Vector3_to_array3(ucell.a1),
        RI_Util::Vector3_to_array3(ucell.a2),
        RI_Util::Vector3_to_array3(ucell.a3)};
    const std::array<Tcell, Ndim> period = {this->p_kv->nmp[0], this->p_kv->nmp[1], this->p_kv->nmp[2]};

    this->exx_lri.set_parallel(this->mpi_comm, atoms_pos, latvec, period);

    const auto center2_method = Conv_Coulomb_Pot_K::Coulomb_Method::Center2;
    auto center2_obj_it = this->exx_objs.find(center2_method);
    if (center2_obj_it == this->exx_objs.end())
    {
        throw std::invalid_argument(std::string(__FILE__) + " line " + std::to_string(__LINE__));
    }

    const std::array<Tcell, Ndim> period_Vs
        = LRI_CV_Tools::cal_latvec_range<Tcell>(1 + this->info.ccp_rmesh_times, ucell, orb_cutoff_);
    const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA, std::array<Tcell, Ndim>>>>> list_As_Vs
        = RI::Distribute_Equally::distribute_atoms_periods(this->mpi_comm, atoms, period_Vs, 2, false);

    Vs_cut = center2_obj_it->second.cv.cal_Vs(
        ucell,
        list_As_Vs.first,
        list_As_Vs.second[0],
        {{"writable_Vws", true}});
    center2_obj_it->second.cv.Vws = LRI_CV_Tools::get_CVws(ucell, Vs_cut);
    if (write_cv && GlobalV::MY_RANK == 0)
    {
        LRI_CV_Tools::write_Vs_abf(Vs_cut, PARAM.globalv.global_out_dir + "Vs_cut");
    }
    this->exx_lri.set_Vs(Vs_cut, this->info.V_threshold);

    const std::array<Tcell, Ndim> period_Cs = LRI_CV_Tools::cal_latvec_range<Tcell>(2, ucell, orb_cutoff_);
    const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA, std::array<Tcell, Ndim>>>>> list_As_Cs
        = RI::Distribute_Equally::distribute_atoms_periods(this->mpi_comm, atoms, period_Cs, 2, false);
    std::pair<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>,
              std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, 3>>>>
        Cs_dCs = center2_obj_it->second.cv.cal_Cs_dCs(
            ucell,
            list_As_Cs.first,
            list_As_Cs.second[0],
            {{"cal_dC", false},
             {"writable_Cws", true},
             {"writable_dCws", true},
             {"writable_Vws", false},
             {"writable_dVws", false}});
    Cs = std::get<0>(Cs_dCs);
    center2_obj_it->second.cv.Cws = LRI_CV_Tools::get_CVws(ucell, Cs);
    if (write_cv && GlobalV::MY_RANK == 0)
    {
        LRI_CV_Tools::write_Cs_ao(Cs, PARAM.globalv.global_out_dir + "Cs");
    }
    this->exx_lri.set_Cs(Cs, this->info.C_threshold);

    ModuleBase::timer::end("Exx_LRI", "cal_cut_coulomb_cs");
}

template <typename Tdata>
void Exx_LRI<Tdata>::cal_ewald_coulomb(
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_full,
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Cs,
    const UnitCell& ucell,
    const bool write_cv)
{
    ModuleBase::TITLE("Exx_LRI", "cal_ewald_coulomb");
    ModuleBase::timer::start("Exx_LRI", "cal_ewald_coulomb");

    ion_cache_.clear();
    std::vector<TA> atoms(ucell.nat);
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        atoms[iat] = iat;
    }
    std::map<TA, TatomR> atoms_pos;
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        atoms_pos[iat] = RI_Util::Vector3_to_array3(ucell.atoms[ucell.iat2it[iat]].tau[ucell.iat2ia[iat]]);
    }
    const std::array<TatomR, Ndim> latvec = {
        RI_Util::Vector3_to_array3(ucell.a1),
        RI_Util::Vector3_to_array3(ucell.a2),
        RI_Util::Vector3_to_array3(ucell.a3)};
    const std::array<Tcell, Ndim> period = {this->p_kv->nmp[0], this->p_kv->nmp[1], this->p_kv->nmp[2]};

    this->exx_lri.set_parallel(this->mpi_comm, atoms_pos, latvec, period);

    const std::array<Tcell, Ndim> period_Vs
        = LRI_CV_Tools::cal_latvec_range<Tcell>(1 + this->info.ccp_rmesh_times, ucell, orb_cutoff_);
    const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA, std::array<Tcell, Ndim>>>>> list_As_Vs
        = RI::Distribute_Equally::distribute_atoms_periods(this->mpi_comm, atoms, period_Vs, 2, false);

    for (const auto& settings_list : this->coulomb_settings)
    {
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_temp
            = this->exx_objs[settings_list.first].cv.cal_Vs(
                ucell,
                list_As_Vs.first,
                list_As_Vs.second[0],
                {{"writable_Vws", true}});
        this->exx_objs[settings_list.first].cv.Vws = LRI_CV_Tools::get_CVws(ucell, Vs_temp);

        if (settings_list.first == Conv_Coulomb_Pot_K::Coulomb_Method::Ewald)
        {
            this->exx_objs[settings_list.first].evq.init_ions(ucell, period_Vs);
            std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_ewald;
            for (const auto& param_list : settings_list.second.second)
            {
                std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_ewald_temp;
                switch (param_list.first)
                {
                case Conv_Coulomb_Pot_K::Coulomb_Type::Fock:
                {
                    double chi = this->exx_objs[settings_list.first].evq.get_singular_chi(ucell, param_list.second, 2.0);
                    Vs_ewald_temp = this->exx_objs[settings_list.first].evq.cal_Vs(ucell, chi, Vs_temp);
                    break;
                }
                default:
                {
                    throw std::invalid_argument(std::string(__FILE__) + " line " + std::to_string(__LINE__));
                }
                }
                Vs_ewald = Vs_ewald.empty() ? Vs_ewald_temp : LRI_CV_Tools::add(Vs_ewald, Vs_ewald_temp);
            }
            Vs_temp = Vs_ewald;
        }

        Vs_full = Vs_full.empty() ? Vs_temp : LRI_CV_Tools::add(Vs_full, Vs_temp);
    }

    if (write_cv && GlobalV::MY_RANK == 0)
    {
        LRI_CV_Tools::write_Vs_abf(Vs_full, PARAM.globalv.global_out_dir + "Vs_full");
    }

    Cs.clear();
    ModuleBase::timer::end("Exx_LRI", "cal_ewald_coulomb");
}

template<typename Tdata>
void Exx_LRI<Tdata>::cal_exx_elec(const std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>>& Ds,
    const UnitCell& ucell,
    const Parallel_Orbitals& pv,
    const ModuleSymmetry::Symmetry_rotation* p_symrot)
{
    ModuleBase::TITLE("Exx_LRI","cal_exx_elec");
    ModuleBase::timer::start("Exx_LRI", "cal_exx_elec");
#ifdef __GPU_RI
    if constexpr(std::is_same<Tdata,double>::value){
        if(track_b){
            const decltype(RI_2D_Comm::get_2D_judge(ucell,pv.para_2d())) judges=RI_2D_Comm::get_2D_judge(ucell,pv.para_2d());
            Hexxs.resize(Ds.size());
            double sum=0;
            for(size_t is=0;is<Ds.size();++is){
                s2::Blocks K;
                sum+=s2::compute(*track_b,Ds.at(is),K);
                Hexxs[is]=RI::Communicate_Tensors_Map_Judge::comm_map2_first(
                    mpi_comm,std::move(K),std::get<0>(judges[is]),std::get<1>(judges[is]));
                post_process_Hexx(Hexxs[is]);
            }
            Eexx=post_process_Eexx(sum);
            ModuleBase::timer::end("Exx_LRI","cal_exx_elec");
            return;
        }
    }
#endif
#ifdef __GPU_RI
    if (exx_lri.lri.cal_mode == RI::LRI_Cal_Mode::GPU)
    {
        cuda_pool_.retain();
    }
#endif

    const std::vector<std::tuple<std::set<TA>, std::set<TA>>> judge
        = RI_2D_Comm::get_2D_judge(ucell, pv.para_2d());

    if(p_symrot)
        { this->exx_lri.set_symmetry(true, p_symrot->get_irred_sector()); }
    else
        { this->exx_lri.set_symmetry(false, {}); }

    // (nspin=4) the spinor H(R) rotation mixes the 4 spin channels, so they cannot be rotated
    // independently in the per-spin loop below; hand off to the SOC implementation.
    if (p_symrot && PARAM.inp.nspin == 4)
    {
        this->cal_exx_elec_soc(Ds, ucell, judge, p_symrot);
        this->exx_lri.set_symmetry(false, {});
        ModuleBase::timer::end("Exx_LRI", "cal_exx_elec");
        return;
    }

    this->Hexxs.resize(PARAM.inp.nspin);
    this->Eexx = 0;
    for(int is=0; is<PARAM.inp.nspin; ++is)
    {
        const std::string suffix = ((PARAM.inp.cal_force || PARAM.inp.cal_stress) ? std::to_string(is) : "");

        this->exx_lri.set_Ds(Ds[is], this->info.dm_threshold, suffix);
#ifdef __GPU_RI
        nvtxRangePushA(exx_lri.lri.cal_mode == RI::LRI_Cal_Mode::GPU?"LibRI GPU cal_Hs":"LibRI CPU cal_Hs");
#endif
        this->exx_lri.cal_Hs({ "","",suffix });
#ifdef __GPU_RI
        nvtxRangePop();
#endif

        if (this->info.unfold_hybrid_images)
        {
            RI_2D_Comm::decode_hybrid_images(this->exx_lri.Hs, this->hybrid_images_period_);
        }

        if (!p_symrot)
        {
            this->Hexxs[is] = RI::Communicate_Tensors_Map_Judge::comm_map2_first(
                this->mpi_comm, std::move(this->exx_lri.Hs), std::get<0>(judge[is]), std::get<1>(judge[is]));
        }
        else
        {
            // reduce but not repeat
            auto Hs_a2D = this->exx_lri.post_2D.set_tensors_map2(this->exx_lri.Hs);
            // rotate locally without repeat
            Hs_a2D = p_symrot->restore_HR(ucell.symm, ucell.atoms, ucell.iat2it, 'H', Hs_a2D);
            // cal energy using full Hs without repeat
            this->exx_lri.energy = this->exx_lri.post_2D.cal_energy(
                this->exx_lri.post_2D.saves["Ds_" + suffix],
                this->exx_lri.post_2D.set_tensors_map2(Hs_a2D));
            // get repeated full Hs for abacus
            this->Hexxs[is] = RI::Communicate_Tensors_Map_Judge::comm_map2_first(
                this->mpi_comm, std::move(Hs_a2D), std::get<0>(judge[is]), std::get<1>(judge[is]));
        }
        this->Eexx += std::real(this->exx_lri.energy);
        post_process_Hexx(this->Hexxs[is]);
    }
    this->Eexx = post_process_Eexx(this->Eexx);
#ifdef __GPU_RI
    if constexpr(std::is_same<Tdata,double>::value){
        if(diag_orb){
            int count=0;
            MPI_Comm_size(mpi_comm,&count);
            if(count!=1) throw std::runtime_error("S2_DIAG requires one rank");
            auto trace=[&](const s2::Blocks& K){
                double value=0;
                for(auto& row:K) for(auto& col:row.second){
                    const auto& d=Ds[0].at(row.first).at(col.first);
                    for(int i=0;i<d.shape[0];i++) for(int j=0;j<d.shape[1];j++)
                        value+=d(i,j)*col.second(i,j);
                }
                return value;
            };
            std::printf("SAME_DM native Ry %.15g trace %.15g\n",Eexx,trace(Hexxs[0]));
            for(int c:{6,8}){
                auto diagnostic=s2::prepare(ucell,*diag_orb,mpi_comm,c);
                s2::Blocks K;
                double value=post_process_Eexx(s2::compute(*diagnostic,Ds[0],K));
                post_process_Hexx(K);
                std::printf("SAME_DM c %d Ry %.15g trace %.15g delta_mHa_atom %.12g\n",
                            c,value,trace(K),(value-Eexx)*125/ucell.nat);
                std::fflush(stdout);
            }
            diag_orb=nullptr;
        }
    }
#endif
    this->exx_lri.set_symmetry(false, {});
    ModuleBase::timer::end("Exx_LRI", "cal_exx_elec");
}

template<typename Tdata>
void Exx_LRI<Tdata>::cal_exx_elec_soc(
    const std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>>& Ds,
    const UnitCell& ucell,
    const std::vector<std::tuple<std::set<TA>, std::set<TA>>>& judge,
    const ModuleSymmetry::Symmetry_rotation* p_symrot)
{
    ModuleBase::TITLE("Exx_LRI", "cal_exx_elec_soc");
    this->Hexxs.resize(PARAM.inp.nspin);   // nspin==4
    this->Eexx = 0;

    // pass 1: compute the irreducible-sector Hs of all 4 spin channels.
    // distinct suffix per channel keeps all 4 "Ds_*" saves alive for the energy in pass 3.
    std::array<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>, 4> Hs_irr;
    std::array<std::string, 4> suffix;
    for (int is = 0; is < 4; ++is)
    {
        suffix[is] = std::to_string(is);
        this->exx_lri.set_Ds(Ds[is], this->info.dm_threshold, suffix[is]);
        this->exx_lri.cal_Hs({ "","",suffix[is] });
        Hs_irr[is] = this->exx_lri.post_2D.set_tensors_map2(this->exx_lri.Hs);
    }

    // pass 2: spinor-coupled rotation of the 4 channels from the irreducible sector to the full BZ
    std::array<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>, 4> Hs_full =
        p_symrot->restore_HR_nspin4(ucell.symm, ucell.atoms, ucell.iat2it, 'H', Hs_irr);

    // pass 3: per-channel energy (full Hs, no repeat), then gather the repeated full Hs for abacus
    for (int is = 0; is < 4; ++is)
    {
        this->exx_lri.energy = this->exx_lri.post_2D.cal_energy(
            this->exx_lri.post_2D.saves["Ds_" + suffix[is]],
            this->exx_lri.post_2D.set_tensors_map2(Hs_full[is]));
        this->Hexxs[is] = RI::Communicate_Tensors_Map_Judge::comm_map2_first(
            this->mpi_comm, std::move(Hs_full[is]), std::get<0>(judge[is]), std::get<1>(judge[is]));
        this->Eexx += std::real(this->exx_lri.energy);
        post_process_Hexx(this->Hexxs[is]);
    }
    this->Eexx = post_process_Eexx(this->Eexx);
}

template<typename Tdata>
void Exx_LRI<Tdata>::post_process_Hexx( std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> &Hexxs_io ) const
{
    ModuleBase::TITLE("Exx_LRI","post_process_Hexx");
    constexpr Tdata frac = -1 * 2;								// why?	Hartree to Ry?
    const std::function<void(RI::Tensor<Tdata>&)>
        multiply_frac = [&frac](RI::Tensor<Tdata> &t)
        { t = t*frac; };
    RI::Map_Operator::for_each( Hexxs_io, multiply_frac );
}

template<typename Tdata>
double Exx_LRI<Tdata>::post_process_Eexx(const double& Eexx_in) const
{
    ModuleBase::TITLE("Exx_LRI","post_process_Eexx");
    const double SPIN_multiple = std::map<int, double>{ {1,2}, {2,1}, {4,1} }.at(PARAM.inp.nspin);				// why?
    const double frac = -SPIN_multiple;
    return frac * Eexx_in;
}

/*
post_process_old
{
    // D
    const std::map<int,double> SPIN_multiple = {{1,0.5}, {2,1}, {4,1}};							// ???
    DR *= SPIN_multiple.at(NSPIN);

    // H
    HR *= -2;

    // E
    const std::map<int,double> SPIN_multiple = {{1,2}, {2,1}, {4,1}};							// ???
    energy *= SPIN_multiple.at(PARAM.inp.nspin);			// ?
    energy /= 2;					// /2 for Ry
}
*/

template<typename Tdata>
void Exx_LRI<Tdata>::cal_exx_force(const int& nat)
{
    ModuleBase::TITLE("Exx_LRI","cal_exx_force");
    ModuleBase::timer::start("Exx_LRI", "cal_exx_force");

    this->force_exx.create(nat, Ndim);
#ifdef __GPU_RI
    if(track_b){
        const std::vector<double>& f=s2::derivatives(*track_b,false);
        for(int i=0;i<nat;i++) for(int j=0;j<3;j++) force_exx(i,j)=2*f[3*i+j];
        ModuleBase::timer::end("Exx_LRI","cal_exx_force");
        return;
    }
#endif
    const int& nspin = PARAM.inp.nspin;
    for(int is=0; is<nspin; ++is)
    {
        this->exx_lri.cal_force({"","",std::to_string(is),"",""});
        for(std::size_t idim=0; idim<Ndim; ++idim) {
            for(const auto &force_item : this->exx_lri.force[idim]) {
                this->force_exx(force_item.first, idim) += std::real(force_item.second);
                    } 		}
    }
    // SPIN_multiple cancels the one in `split_m2D_ktoR`, which are 0.5*0.5 at nspin=1.
    // but only u-u and d-d pairs of Ds has contribution, so here's 2 instead of 4.
    // And -2 is the same as post_process_Hexx (which didn't act on Hs)
    const double SPIN_multiple = std::map<int,double>{{1,2}, {2,1}, {4,1}}.at(nspin);
    const double frac = -2 * SPIN_multiple;
    this->force_exx *= frac;
    ModuleBase::timer::end("Exx_LRI", "cal_exx_force");
}


template<typename Tdata>
void Exx_LRI<Tdata>::cal_exx_stress(const double& omega, const double& lat0)
{
    ModuleBase::TITLE("Exx_LRI","cal_exx_stress");
    ModuleBase::timer::start("Exx_LRI", "cal_exx_stress");

    this->stress_exx.create(Ndim, Ndim);
#ifdef __GPU_RI
    if(track_b){
        const std::vector<double>& v=s2::derivatives(*track_b,true);
        for(int i=0;i<3;i++) for(int j=0;j<3;j++) stress_exx(i,j)=(v[3*i+j]+v[3*j+i])/omega;
        ModuleBase::timer::end("Exx_LRI","cal_exx_stress");
        return;
    }
#endif
    for(int is=0; is<PARAM.inp.nspin; ++is)
    {
        this->exx_lri.cal_stress({"","",std::to_string(is),"",""});
        for(std::size_t idim0=0; idim0<Ndim; ++idim0) {
            for(std::size_t idim1=0; idim1<Ndim; ++idim1) {
                this->stress_exx(idim0,idim1) += std::real(this->exx_lri.stress(idim0,idim1));
                } 	}
    }

    const double SPIN_multiple = std::map<int,double>{{1,2}, {2,1}, {4,1}}.at(PARAM.inp.nspin);				// why?
    const double frac = 2 * SPIN_multiple / omega * lat0;		// why?
    this->stress_exx *= frac;

    ModuleBase::timer::end("Exx_LRI", "cal_exx_stress");
}


/*
template<typename Tdata>
std::vector<std::vector<int>> Exx_LRI<Tdata>::get_abfs_nchis() const
{
    std::vector<std::vector<int>> abfs_nchis;
    for (const auto& abfs_T : this->abfs)
    {
        std::vector<int> abfs_nchi_T;
        for (const auto& abfs_L : abfs_T)
            { abfs_nchi_T.push_back(abfs_L.size()); }
        abfs_nchis.push_back(abfs_nchi_T);
    }
    return abfs_nchis;
}
*/

#endif
