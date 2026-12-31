#include "exx_lri.h"
#include "exx_lri_ewald_range.h"
#include "exx_distribution.h"
#include "hybrid_image_domain.h"
#include "lri_cv_tools.h"
#include "ri_util.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_io/module_parameter/parameter.h"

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

    const ExxDistribution distribution(ucell, this->abfs, this->exx_lri);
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
        list_As_Vs = distribution.split(this->mpi_comm, period_Vs);

    std::map<TA,std::map<TAC,RI::Tensor<Tdata>>> Vs;
    using Blocks = LRI_CV_Tools::TLRI<Tdata>;
    std::array<Blocks, Ndim> dVs;
    std::array<std::array<Blocks, Ndim>, Ndim> dVRs;
    for(const typename CoulombSettings::value_type& settings_list : this->coulomb_settings)
    {
        std::map<TA,std::map<TAC,RI::Tensor<Tdata>>>
            Vs_temp = this->exx_objs[settings_list.first].cv.cal_Vs(ucell,
                list_As_Vs.first, list_As_Vs.second[0],
                {{"writable_Vws",true}});
        this->exx_objs[settings_list.first].cv.Vws = LRI_CV_Tools::get_CVws(ucell,Vs_temp);
        const bool ewald = settings_list.first == Conv_Coulomb_Pot_K::Coulomb_Method::Ewald;
        Ewald_Vq<Tdata>& evq = this->exx_objs[settings_list.first].evq;
        double chi = 0.0;
        Gaussian_Abfs::Strain dchi{};
        if (ewald)
        {
            this->exx_objs[settings_list.first].evq.init_ions(ucell, period_Vs, list_As_Vs);
            const typename CoulombSettings::mapped_type::second_type& coulomb_param = settings_list.second.second;
            std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_ewald;
            for(const typename CoulombSettings::mapped_type::second_type::value_type& param_list : coulomb_param)
            {
                std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_ewald_temp;
                switch(param_list.first)
                {
                    case Conv_Coulomb_Pot_K::Coulomb_Type::Fock:
                    {
                        Gaussian_Abfs::Strain* strain = calculate_stress ? &dchi : nullptr;
                        chi = evq.get_singular_chi(ucell, param_list.second, 2.0, strain);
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
            // Preserve the bare cache for the local fit. Only the interaction
            // between fitted products is periodized by the Ewald sum.
            typename Ewald_Vq<Tdata>::StrainColumns columns;
            if (ewald)
            {
                typename Ewald_Vq<Tdata>::StrainColumns* strain = calculate_stress ? &columns : nullptr;
                dVs_temp = evq.derivatives(ucell, chi, dVs_temp, dchi, strain);
            }
            std::array<Blocks, Ndim> gradient = LRI_CV_Tools::change_order(std::move(dVs_temp));
            if (calculate_stress)
            {
                std::array<std::array<Blocks, Ndim>, Ndim> strain;
                if (ewald)
                {
                    for (size_t b = 0; b < Ndim; ++b)
                    {
                        std::array<Blocks, Ndim> ordered = LRI_CV_Tools::change_order(std::move(columns[b]));
                        for (size_t a = 0; a < Ndim; ++a)
                        {
                            strain[a][b] = std::move(ordered[a]);
                        }
                    }
                }
                else
                {
                    strain = LRI_CV_Tools::cal_dMRs(ucell, gradient, this->exx_lri.lri.period);
                }
                for (size_t a = 0; a < Ndim; ++a)
                {
                    for (size_t b = 0; b < Ndim; ++b)
                    {
                        Blocks& sum = dVRs[a][b];
                        sum = sum.empty() ? std::move(strain[a][b]) : LRI_CV_Tools::add(sum, strain[a][b]);
                    }
                }
            }
            for (size_t a = 0; a < Ndim; ++a)
            {
                dVs[a] = dVs[a].empty() ? std::move(gradient[a]) : LRI_CV_Tools::add(dVs[a], gradient[a]);
            }
        }
    }
    if (write_cv && GlobalV::MY_RANK == 0)
    {
        LRI_CV_Tools::write_Vs_abf(Vs, output_dir + "Vs");
    }
    if (!use_retained_images)
    {
        this->exx_lri.set_Vs(Vs, this->info.V_threshold);
        Vs.clear();
    }

    if (cal_dCV)
    {
        this->exx_lri.set_dVs(std::move(dVs), this->info.V_grad_threshold);
        if(calculate_stress)
        {
            this->exx_lri.set_dVRs(std::move(dVRs), this->info.V_grad_R_threshold);
        }
    }

    const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA,std::array<Tcell,Ndim>>>>>
        list_As_Cs = distribution.split(this->mpi_comm, period_Cs);

    std::map<TA,std::map<TAC,RI::Tensor<Tdata>>> Cs;
    std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, 3>>> dCs;
    for(const typename CoulombSettings::value_type& settings_list : this->coulomb_settings)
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
        Vs.clear();
    }
    // All integral lookups are complete. Drop cache aliases before weighting dC.
    for (std::pair<const Conv_Coulomb_Pot_K::Coulomb_Method, Exx_Obj<Tdata>>& object : this->exx_objs)
    {
        object.second.cv.clear_cache();
    }
    this->exx_lri.set_Cs(Cs, this->info.C_threshold);

    if (cal_dCV)
    {
        std::array<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>, Ndim>
            dCs_order = LRI_CV_Tools::change_order(std::move(dCs));
        this->exx_lri.set_dCs(std::move(dCs_order), this->info.C_grad_threshold);
        if(calculate_stress)
        {
            std::array<std::array<LRI_CV_Tools::TLRI<Tdata>, 3>, 3> dCRs = LRI_CV_Tools::cal_dMRs(ucell, dCs_order, this->exx_lri.lri.period);
            this->exx_lri.set_dCRs(std::move(dCRs), this->info.C_grad_R_threshold);
        }
    }
    ModuleBase::timer::end("Exx_LRI", "cal_exx_ions");
}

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
    const ExxDistribution distribution(ucell, this->abfs, this->exx_lri);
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

    const Conv_Coulomb_Pot_K::Coulomb_Method center2_method = Conv_Coulomb_Pot_K::Coulomb_Method::Center2;
    typename decltype(this->exx_objs)::iterator center2_obj_it = this->exx_objs.find(center2_method);
    if (center2_obj_it == this->exx_objs.end())
    {
        throw std::invalid_argument(std::string(__FILE__) + " line " + std::to_string(__LINE__));
    }

    const std::array<Tcell, Ndim> period_Vs
        = LRI_CV_Tools::cal_latvec_range<Tcell>(1 + this->info.ccp_rmesh_times, ucell, orb_cutoff_);
    const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA, std::array<Tcell, Ndim>>>>> list_As_Vs
        = distribution.split(this->mpi_comm, period_Vs);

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
        = distribution.split(this->mpi_comm, period_Cs);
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
    const ExxDistribution distribution(ucell, this->abfs, this->exx_lri);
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
        = distribution.split(this->mpi_comm, period_Vs);

    for (const typename CoulombSettings::value_type& settings_list : this->coulomb_settings)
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
            this->exx_objs[settings_list.first].evq.init_ions(ucell, period_Vs, list_As_Vs);
            // The size of the bare-minus-Gaussian difference outside the real-space range is reported.
            ExxLriDetail::check_ewald_realspace_tail<Tdata>(this->info, ucell, this->abfs, period_Vs, list_As_Vs, Vs_temp,
                                                            this->exx_objs[settings_list.first]);
            std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_ewald;
            for (const typename CoulombSettings::mapped_type::second_type::value_type& param_list : settings_list.second.second)
            {
                std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_ewald_temp;
                switch (param_list.first)
                {
                case Conv_Coulomb_Pot_K::Coulomb_Type::Fock:
                {
                    double chi = this->exx_objs[settings_list.first].evq.get_singular_chi(ucell, param_list.second, 2.0, nullptr);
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

template void Exx_LRI<double>::cal_exx_ions(const UnitCell&, bool, bool, bool, bool);
template void Exx_LRI<std::complex<double>>::cal_exx_ions(const UnitCell&, bool, bool, bool, bool);

using RealBlocks = LRI_CV_Tools::TLRI<double>;
using ComplexBlocks = LRI_CV_Tools::TLRI<std::complex<double>>;
template void Exx_LRI<double>::cal_cut_coulomb_cs(RealBlocks&, RealBlocks&, const UnitCell&, bool);
template void Exx_LRI<double>::cal_ewald_coulomb(RealBlocks&, RealBlocks&, const UnitCell&, bool);
template void Exx_LRI<std::complex<double>>::cal_cut_coulomb_cs(ComplexBlocks&, ComplexBlocks&, const UnitCell&, bool);
template void Exx_LRI<std::complex<double>>::cal_ewald_coulomb(ComplexBlocks&, ComplexBlocks&, const UnitCell&, bool);
