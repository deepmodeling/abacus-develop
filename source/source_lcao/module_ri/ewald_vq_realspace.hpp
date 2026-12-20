#ifndef EWALD_VQ_REALSPACE_HPP
#define EWALD_VQ_REALSPACE_HPP

//=======================
// AUTHOR : jiyy
// DATE :   2024-03-08
//=======================

// Real-space blocks in Ewald_Vq: the bare Coulomb blocks, the difference
// between them and the Gaussian blocks, and the ranges of the interaction.

#include "ewald_vq.h"
#include "lri_cv_tools.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include <RI/global/Global_Func-1.h>

#include "ri_util.h"

#include <algorithm>
#include <cstddef>
#include <map>
#include <vector>
#include "ewald_tail_utils.h"

template <typename Tdata>
double Ewald_Vq<Tdata>::cal_V_Rcut(const int it0, const int it1)
{
    return this->g_abfs_ccp_rcut.at(it0) + this->g_lcaos_rcut.at(it1);
}

template <typename Tdata>
double Ewald_Vq<Tdata>::get_Rcut_max(const int it0, const int it1)
{
    double lcaos_rmax = this->lcaos_rcut.at(it0) * this->ccp_rmesh_times + this->lcaos_rcut.at(it1);
    double g_lcaos_rmax = this->g_lcaos_rcut.at(it0) * this->ccp_rmesh_times + this->g_lcaos_rcut.at(it1);
    // The bare and the Gaussian products of the auxiliary basis end earlier
    // than those of the local orbitals.
    double abfs_rmax = this->abfs_rcut.at(it0) * this->ccp_rmesh_times + this->abfs_rcut.at(it1);
    double g_abfs_rmax = this->g_abfs_ccp_rcut.at(it0) + this->g_abfs_ccp_rcut.at(it1);
    return std::min({lcaos_rmax, g_lcaos_rmax, abfs_rmax, g_abfs_rmax});
}

template <typename Tdata>
template <typename Tresult>
auto Ewald_Vq<Tdata>::set_Vs_dVs_minus_gauss(const UnitCell& ucell,
                                             const std::vector<TA>& list_A0,
                                             const std::vector<TAC>& list_A1,
                                             std::map<TA, std::map<TAC, Tresult>>& Vs_dVs_in,
                                             std::map<TA, std::map<TAC, Tresult>>& Vs_dVs_gauss_in)
    -> std::map<TA, std::map<TAC, Tresult>>
{
    ModuleBase::TITLE("Ewald_Vq", "set_Vs_dVs_minus_gauss");
    ModuleBase::timer::start("Ewald_Vq", "set_Vs_dVs_minus_gauss");

    using Tin_convert = typename LRI_CV_Tools::TinType<Tresult>::type;
    std::map<TA, std::map<TAC, Tresult>> pVs_dVs_gauss;
#pragma omp parallel
    for (size_t i0 = 0; i0 < list_A0.size(); ++i0)
    {
#pragma omp for schedule(dynamic) nowait
        for (size_t i1 = 0; i1 < list_A1.size(); ++i1)
        {
            const TA iat0 = list_A0[i0];
            const int it0 = ucell.iat2it[iat0];
            const int ia0 = ucell.iat2ia[iat0];
            const TA iat1 = list_A1[i1].first;
            const int it1 = ucell.iat2it[iat1];
            const int ia1 = ucell.iat2ia[iat1];
            const TC& cell1 = list_A1[i1].second;

            const ModuleBase::Vector3<double> tau0 = ucell.atoms[it0].tau[ia0];
            const ModuleBase::Vector3<double> tau1 = ucell.atoms[it1].tau[ia1];

            // A block of the difference is missing when the bare block lies
            // outside the range of the bare interaction.
            const typename std::map<TA, std::map<TAC, Tresult>>::const_iterator bare_blocks = Vs_dVs_in.find(iat0);
            if (bare_blocks == Vs_dVs_in.end()) continue;
            const typename std::map<TAC, Tresult>::const_iterator bare_block = bare_blocks->second.find(list_A1[i1]);
            if (bare_block == bare_blocks->second.end()) continue;
            const Abfs::Vector3_Order<double> R_delta
                = -tau0 + tau1 + (RI_Util::array3_to_Vector3(cell1) * ucell.latvec);
            const double Rcut = std::min(this->cal_V_Rcut(it0, it1), this->cal_V_Rcut(it1, it0));
            // In the adaptive modes the real-space range is selected by the
            // tail check, so no block is dropped by the cutoff here.
            if (EwaldVqDetail::uses_adaptive_realspace_range(this->tail_mode_)
                || R_delta.norm() * ucell.lat0 < Rcut)
            {
                const size_t size0 = this->index_abfs[it0].count_size;
                const size_t size1 = this->index_abfs[it1].count_size;
                Tresult data;
                LRI_CV_Tools::init_elem(data, size0, size1);

                // pA * pB * V(R)_gauss
                for (int l0 = 0; l0 != this->g_abfs_ccp.at(it0).size(); ++l0)
                {
                    for (int l1 = 0; l1 != this->g_abfs.at(it1).size(); ++l1)
                    {
                        for (size_t n0 = 0; n0 != this->g_abfs_ccp.at(it0).at(l0).size(); ++n0)
                        {
                            const double pA = this->multipole.at(it0).at(l0).at(n0);
                            for (size_t n1 = 0; n1 != this->g_abfs.at(it1).at(l1).size(); ++n1)
                            {
                                const double pB = this->multipole.at(it1).at(l1).at(n1);
                                Tin_convert pp = RI::Global_Func::convert<Tin_convert>(pA * pB);
                                for (size_t m0 = 0; m0 != 2 * l0 + 1; ++m0)
                                {
                                    for (size_t m1 = 0; m1 != 2 * l1 + 1; ++m1)
                                    {
                                        const size_t index0 = this->index_abfs.at(it0).at(l0).at(n0).at(m0);
                                        const size_t index1 = this->index_abfs.at(it1).at(l1).at(n1).at(m1);

                                        LRI_CV_Tools::add_elem(data,
                                                               index0,
                                                               index1,
                                                               Vs_dVs_gauss_in.at(list_A0[i0]).at(list_A1[i1]),
                                                               index0,
                                                               index1,
                                                               pp);
                                    }
                                }
                            }
                        }
                    }
                }
#pragma omp critical(Ewald_Vq_set_Vs_dVs_minus_gauss)
                pVs_dVs_gauss[list_A0[i0]][list_A1[i1]] = data;
            }
        }
    }

    std::map<TA, std::map<TAC, Tresult>> Vs_dVs_minus_gauss = LRI_CV_Tools::minus(Vs_dVs_in, pVs_dVs_gauss);
    ModuleBase::timer::end("Ewald_Vq", "set_Vs_dVs_minus_gauss");
    return Vs_dVs_minus_gauss;
}

template <typename Tdata>
auto Ewald_Vq<Tdata>::cal_Vs(const UnitCell& ucell,
                             const double& chi,
                             std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_in) //{ia0, {ia1, R}}
    -> std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>
{
    ModuleBase::TITLE("Ewald_Vq", "cal_Vs");
    ModuleBase::timer::start("Ewald_Vq", "cal_Vs");

    std::map<TA, std::map<TAK, RI::Tensor<std::complex<double>>>> Vq = this->cal_Vq(ucell, chi, Vs_in);
    auto Vs = this->set_Vs_dVs<RI::Tensor<Tdata>>(ucell,
                                                  this->list_A0_pair_R_period,
                                                  this->list_A1_pair_R_period,
                                                  Vq); //{ia0, ia1}

    ModuleBase::timer::end("Ewald_Vq", "cal_Vs");
    return Vs;
}

template <typename Tdata>
auto Ewald_Vq<Tdata>::cal_dVs(
    const UnitCell& ucell,
    const double& chi,
    std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>>& dVs_in) //{ia0, {ia1, R}}
    -> std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>>
{
    ModuleBase::TITLE("Ewald_Vq", "cal_dVs");
    this->require_fixed_realspace_range_for_derivatives("cal_dVs");
    ModuleBase::timer::start("Ewald_Vq", "cal_dVs");

    std::map<TA, std::map<TAK, std::array<RI::Tensor<std::complex<double>>, Ndim>>> dVq
        = this->cal_dVq(ucell, chi, dVs_in);
    auto dVs = this->set_Vs_dVs<std::array<RI::Tensor<Tdata>, Ndim>>(ucell,
                                                                     this->list_A0_pair_R_period,
                                                                     this->list_A1_pair_R_period,
                                                                     dVq); //{ia0, ia1}

    ModuleBase::timer::end("Ewald_Vq", "cal_dVs");
    return dVs;
}

template <typename Tdata>
template <typename Tout, typename Tin>
auto Ewald_Vq<Tdata>::set_Vs_dVs(const UnitCell& ucell,
                                 const std::vector<TA>& list_A0_pair_R,
                                 const std::vector<TAC>& list_A1_pair_R,
                                 std::map<TA, std::map<TAK, Tin>>& Vq) -> std::map<TA, std::map<TAC, Tout>>
{
    ModuleBase::TITLE("Ewald_Vq", "set_Vs_dVs");
    ModuleBase::timer::start("Ewald_Vq", "set_Vs_dVs");

    using namespace RI::Array_Operator;
    using Tin_convert = typename LRI_CV_Tools::TinType<Tout>::type;

    const double cfrac = 1.0 / this->nks0;
    std::map<TA, std::map<TAC, Tout>> datas;

    // auto start = std::chrono::system_clock::now();
#pragma omp parallel
    {
        std::map<TA, std::map<TAC, Tout>> local_datas;

#pragma omp for schedule(dynamic) nowait
        for (size_t ik = 0; ik != this->nks0; ++ik)
        {
            for (size_t i0 = 0; i0 < list_A0_pair_R.size(); ++i0)
            {
                for (size_t i1 = 0; i1 < list_A1_pair_R.size(); ++i1)
                {
                    const TA iat0 = list_A0_pair_R[i0];
                    const TA iat1 = list_A1_pair_R[i1].first;
                    const TC& cell1 = list_A1_pair_R[i1].second;
                    const std::complex<double> frac
                        = std::exp(-ModuleBase::TWO_PI * ModuleBase::IMAG_UNIT
                                   * (this->kvec_c[ik] * (RI_Util::array3_to_Vector3(cell1) * ucell.latvec)))
                          * cfrac;

                    const TAK index = std::make_pair(iat1, std::array<int, 1>{static_cast<int>(ik)});

                    // check the Fourier transformed V(q)
                    // whether ccp_rmesh_times * Rcut >= rIJ
                    // skip some IJ pairs
                    auto it_outer = Vq.find(iat0);
                    if (it_outer == Vq.end())
                        continue;

                    auto it_inner = it_outer->second.find(index);
                    if (it_inner == it_outer->second.end())
                        continue;
                        
                    if (LRI_CV_Tools::exist(Vq.at(iat0).at(index)))
                    {
                        Tout Vq_tmp = LRI_CV_Tools::convert<Tin_convert>(LRI_CV_Tools::mul2(frac, Vq.at(iat0).at(index)));

                        if (!LRI_CV_Tools::exist(local_datas[iat0][list_A1_pair_R[i1]]))
                            local_datas[iat0][list_A1_pair_R[i1]] = Vq_tmp;
                        else
                            local_datas[iat0][list_A1_pair_R[i1]]
                                = local_datas.at(iat0).at(list_A1_pair_R[i1]) + Vq_tmp;
                    }
                }
            }
        }
#pragma omp critical(Ewald_Vq_set_Vs_dVs)
        {
            for (auto& outer_pair: local_datas)
            {
                TA key0 = outer_pair.first;
                for (auto& inner_pair: outer_pair.second)
                {
                    TAC key1 = inner_pair.first;
                    Tout& value = inner_pair.second;
                    if (!LRI_CV_Tools::exist(datas[key0][key1]))
                        datas[key0][key1] = value;
                    else
                        datas[key0][key1] = datas.at(key0).at(key1) + value;
                }
            }
        }
    }
    // auto end = std::chrono::system_clock::now();
    // auto duration
    //     = std::chrono::duration_cast<std::chrono::microseconds>(end - start);
    // std::cout << "set_Vs_dVs Time: "
    //           << double(duration.count())
    //                  * std::chrono::microseconds::period::num
    //                  / std::chrono::microseconds::period::den
    //           << " s" << std::endl;

    ModuleBase::timer::end("Ewald_Vq", "set_Vs_dVs");
    return datas;
}

#endif
