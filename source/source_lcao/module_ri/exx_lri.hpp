//=======================
// AUTHOR : Peize Lin
// DATE :   2022-08-17
//=======================

#ifndef EXX_LRI_HPP
#define EXX_LRI_HPP

#include "lri_cv_tools.h"
#include "exx_lri.h"
#include "exx_spin_pair.h"
#include "hybrid_image_domain.h"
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
#include "source_lcao/stress_tools.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_io/module_parameter/parameter.h"

#include "exx_distribution.h"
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
                            this->info.kmesh_times, evq_abfs_Lmax, this->info);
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
        ucell, orb, this->lcaos, this->abfs,
        this->exx_objs[Conv_Coulomb_Pot_K::Coulomb_Method::Center2].abfs_ccp,
        this->info.kmesh_times, this->MGT, center2_settings->second.first,
#ifdef __MPI
        false, Parallel_Common::SharedMemoryContext(this->mpi_comm), 0.0);
#else
        false);
#endif
    this->exx_objs[Conv_Coulomb_Pot_K::Coulomb_Method::Center2].cv.set_info_ri(&this->info);

    ModuleBase::timer::end("Exx_LRI", "init_spencer");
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

    // Spinor rotation mixes all four channels before reconstruction.
    const Input_para& input = PARAM.inp;
    if (p_symrot && input.nspin == 4)
    {
        this->cal_exx_elec_soc(Ds, ucell, judge, p_symrot);
        this->exx_lri.set_symmetry(false, {});
        ModuleBase::timer::end("Exx_LRI", "cal_exx_elec");
        return;
    }

    this->Hexxs.resize(input.nspin);
    this->Eexx = 0;
    const bool pair_spins = input.nspin == 4 && !this->info.unfold_hybrid_images
        && !input.cal_force && !input.cal_stress && input.esolver_type == "ksdft";
    for(int is=0; is<input.nspin; ++is)
    {
        if (pair_spins && is == 2) { continue; }
        const std::string suffix = ((input.cal_force || input.cal_stress) ? std::to_string(is) : "");

        this->exx_lri.set_Ds(Ds[is], this->info.dm_threshold, suffix);
        this->exx_lri.cal_Hs({ "","",suffix });
        if (pair_spins && is == 1)
        {
            const TC period = {p_kv->nmp[0], p_kv->nmp[1], p_kv->nmp[2]};
            // Reverse partial blocks before MPI reduction, since channel 2 has different owners.
            this->Hexxs[2] = RI::Communicate_Tensors_Map_Judge::comm_map2_first(
                mpi_comm, ExxSpinPair::adjoint(exx_lri.Hs, period), std::get<0>(judge[2]), std::get<1>(judge[2]));
            post_process_Hexx(this->Hexxs[2]);
        }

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
        this->Eexx += (pair_spins && is == 1 ? 2 : 1) * std::real(this->exx_lri.energy);
        post_process_Hexx(this->Hexxs[is]);
    }
    this->Eexx = post_process_Eexx(this->Eexx);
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

template<typename Tdata>
void Exx_LRI<Tdata>::cal_exx_force(const int& nat)
{
    ModuleBase::TITLE("Exx_LRI","cal_exx_force");
    ModuleBase::timer::start("Exx_LRI", "cal_exx_force");

    this->force_exx.create(nat, Ndim);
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
    for(int is=0; is<PARAM.inp.nspin; ++is)
    {
        this->exx_lri.cal_stress({"","",std::to_string(is),"",""});
        for(std::size_t idim0=0; idim0<Ndim; ++idim0) {
            for(std::size_t idim1=0; idim1<Ndim; ++idim1) {
                this->stress_exx(idim0,idim1) += std::real(this->exx_lri.stress(idim0,idim1));
                } 	}
    }

    const double SPIN_multiple = std::map<int,double>{{1,2}, {2,1}, {4,1}}.at(PARAM.inp.nspin);				// why?
    if (coulomb_settings.count(Conv_Coulomb_Pot_K::Coulomb_Method::Ewald))
    {
        // The orbital response cancels against the Pulay terms only for the
        // same shear convention. LCAO evaluates the upper triangle throughout.
        const double weight = 2 * SPIN_multiple * lat0;
        StressTools::stress_fill(weight, omega, this->stress_exx);
    }
    else
    {
        const double frac = 2 * SPIN_multiple / omega * lat0;
        this->stress_exx *= frac;
    }

    ModuleBase::timer::end("Exx_LRI", "cal_exx_stress");
}


#endif
