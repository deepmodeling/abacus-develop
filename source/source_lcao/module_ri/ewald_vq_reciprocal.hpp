#ifndef EWALD_VQ_RECIPROCAL_HPP
#define EWALD_VQ_RECIPROCAL_HPP

//=======================
// AUTHOR : jiyy
// DATE :   2024-03-08
//=======================

// Reciprocal-space blocks in Ewald_Vq: the difference between the bare and
// the Gaussian blocks, the Ewald sums, and the correction of the Gamma point.

#include "ewald_vq.h"
#include "lri_cv_tools.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include <RI/global/Global_Func-1.h>

#include "ewald_gamma_g0.h"
#include "ri_2d_comm.h"
#include "ri_util.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <vector>
#include "ewald_tail_utils.h"

template <typename Tdata>
auto Ewald_Vq<Tdata>::cal_Vq_minus_gauss(const UnitCell& ucell,
                                         const std::vector<TA>& list_A0,
                                         const std::vector<TAC>& list_A1,
                                         std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_minus_gauss)
    -> std::map<TA, std::map<TAK, RI::Tensor<std::complex<double>>>>
{
    ModuleBase::TITLE("Ewald_Vq", "cal_Vq_minus_gauss");
    ModuleBase::timer::start("Ewald_Vq", "cal_Vq_minus_gauss");

    auto Vq_minus_gauss
        = this->set_Vq_dVq_minus_gauss<RI::Tensor<std::complex<double>>>(ucell, list_A0, list_A1, Vs_minus_gauss);

    ModuleBase::timer::end("Ewald_Vq", "cal_Vq_minus_gauss");
    return Vq_minus_gauss;
}

template <typename Tdata>
auto Ewald_Vq<Tdata>::cal_dVq_minus_gauss(
    const UnitCell& ucell,
    const std::vector<TA>& list_A0,
    const std::vector<TAC>& list_A1,
    std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>>& dVs_minus_gauss)
    -> std::map<TA, std::map<TAK, std::array<RI::Tensor<std::complex<double>>, Ndim>>>
{
    ModuleBase::TITLE("Ewald_Vq", "cal_dVq_minus_gauss");
    ModuleBase::timer::start("Ewald_Vq", "cal_dVq_minus_gauss");

    auto dVq_minus_gauss
        = this->set_Vq_dVq_minus_gauss<std::array<RI::Tensor<std::complex<double>>, Ndim>>(ucell,
                                                                                           list_A0,
                                                                                           list_A1,
                                                                                           dVs_minus_gauss);

    ModuleBase::timer::end("Ewald_Vq", "cal_dVq_minus_gauss");
    return dVq_minus_gauss;
}

template <typename Tdata>
template <typename Tout, typename Tin>
auto Ewald_Vq<Tdata>::set_Vq_dVq_minus_gauss(const UnitCell& ucell,
                                             const std::vector<TA>& list_A0,
                                             const std::vector<TAC>& list_A1,
                                             std::map<TA, std::map<TAC, Tin>>& Vs_dVs_minus_gauss)
    -> std::map<TA, std::map<TAK, Tout>>
{
    ModuleBase::TITLE("Ewald_Vq", "set_Vq_dVq_minus_gauss");
    ModuleBase::timer::start("Ewald_Vq", "set_Vq_dVq_minus_gauss");

    using namespace RI::Array_Operator;
    using Tin_convert = typename LRI_CV_Tools::TinType<Tout>::type;
    std::map<TA, std::map<TAK, Tout>> datas;

    // auto start = std::chrono::system_clock::now();

#pragma omp parallel
    {
        std::map<TA, std::map<TAK, Tout>> local_datas;

#pragma omp for schedule(dynamic) nowait
        for (size_t ik = 0; ik != this->nks0; ++ik)
        {
            for (size_t i0 = 0; i0 < list_A0.size(); ++i0)
            {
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
                    const double Rcut = std::min(this->get_Rcut_max(it0, it1), this->get_Rcut_max(it1, it0));
                    const ModuleBase::Vector3<double> R_delta
                        = -tau0 + tau1 + (RI_Util::array3_to_Vector3(cell1) * ucell.latvec);

                    if (R_delta.norm() * ucell.lat0 < Rcut)
                    {
                        const std::complex<double> phase
                            = std::exp(ModuleBase::TWO_PI * ModuleBase::IMAG_UNIT
                                       * (this->kvec_c[ik] * (RI_Util::array3_to_Vector3(cell1) * ucell.latvec)));

                        Tout Vs_dVs_tmp = LRI_CV_Tools::mul2(
                            phase,
                            LRI_CV_Tools::convert<Tin_convert>(std::move(Vs_dVs_minus_gauss.at(iat0).at(list_A1[i1]))));

                        const TAK index = std::make_pair(iat1, TK{static_cast<int>(ik)});
                        if (!LRI_CV_Tools::exist(local_datas[iat0][index]))
                            local_datas[iat0][index] = Vs_dVs_tmp;
                        else
                            local_datas[iat0][index] = local_datas.at(iat0).at(index) + Vs_dVs_tmp;
                    }
                }
            }
        }

#pragma omp critical(Ewald_Vq_set_Vq_dVq_minus_gauss)
        {
            for (auto it0 = local_datas.begin(); it0 != local_datas.end(); ++it0)
            {
                const TA& key0 = it0->first;
                std::map<TAK, Tout>& map1 = it0->second;
                for (auto it1 = map1.begin(); it1 != map1.end(); ++it1)
                {
                    const TAK& key1 = it1->first;
                    Tout& value = it1->second;

                    if (!LRI_CV_Tools::exist(datas[key0][key1]))
                        datas[key0][key1] = value;
                    else
                        datas[key0][key1] = datas.at(key0).at(key1) + value;
                }
            }
        }
    }

    // auto end = std::chrono::system_clock::now();
    // auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end
    // - start); std::cout << "set_Vq_dVq_minus_gauss Time: "
    //           << double(duration.count()) *
    //           std::chrono::microseconds::period::num
    //                  / std::chrono::microseconds::period::den
    //           << " s" << std::endl;
    ModuleBase::timer::end("Ewald_Vq", "set_Vq_dVq_minus_gauss");
    return datas;
}

template <typename Tdata>
auto Ewald_Vq<Tdata>::cal_Vq(const UnitCell& ucell,
                             const double& chi,
                             std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_in)
    -> std::map<TA, std::map<TAK, RI::Tensor<std::complex<double>>>>
{
    ModuleBase::TITLE("Ewald_Vq", "cal_Vq");
    ModuleBase::timer::start("Ewald_Vq", "cal_Vq");

    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_minus_gauss = this->cal_Vs_minus_gauss_with_tail(ucell,
                                                                                             this->list_A0,
                                                                                             this->list_A1,
                                                                                             Vs_in,
                                                                                             this->tail_mode_
                                                                                                 == EwaldVqDetail::TailMode::Enlarge
                                                                                                 || this->tail_mode_
                                                                                                        == EwaldVqDetail::TailMode::Strict); //{ia0, {ia1, R}}
    const T_func_DPcal_Vq_dVq_minus_gauss<RI::Tensor<std::complex<double>>, RI::Tensor<Tdata>> func_cal_Vq_minus_gauss
        = std::bind(&Ewald_Vq<Tdata>::cal_Vq_minus_gauss,
                    this,
                    std::ref(ucell),
                    this->list_A0_pair_R,
                    this->list_A1_pair_R,
                    std::placeholders::_1);
    const T_func_DPcal_Vq_dVq_gauss<RI::Tensor<std::complex<double>>> func_cal_Vq_gauss
        = std::bind(&Ewald_Vq<Tdata>::cal_Vq_gauss,
                    this,
                    std::ref(ucell),
                    this->list_A0_k,
                    this->list_A1_k,
                    chi,
                    std::placeholders::_1);

    auto Vq = this->set_Vq_dVq(ucell,
                               this->list_A0_pair_k,
                               this->list_A1_pair_k,
                               Vs_minus_gauss,
                               func_cal_Vq_minus_gauss,
                               func_cal_Vq_gauss); //{ia0, ia1}

    ModuleBase::timer::end("Ewald_Vq", "cal_Vq");
    return Vq;
}

template <typename Tdata>
auto Ewald_Vq<Tdata>::cal_dVq(const UnitCell& ucell,
                              const double& chi,
                              std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>>& dVs_in)
    -> std::map<TA, std::map<TAK, std::array<RI::Tensor<std::complex<double>>, Ndim>>>
{
    ModuleBase::TITLE("Ewald_Vq", "cal_dVq");
    ModuleBase::timer::start("Ewald_Vq", "cal_dVq");

    std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>> dVs_minus_gauss
        = this->cal_dVs_minus_gauss(ucell,
                                    this->list_A0,
                                    this->list_A1,
                                    dVs_in); //{ia0, {ia1, R}}
    GradientWaves waves = gradient_waves(ucell, chi, dVs_minus_gauss);
    ModuleBase::timer::end("Ewald_Vq", "cal_dVq");
    return waves;
}

template <typename Tdata>
typename Ewald_Vq<Tdata>::GradientWaves Ewald_Vq<Tdata>::gradient_waves(
    const UnitCell& ucell, double chi, Gradients& dVs_minus_gauss)
{
    const T_func_DPcal_Vq_dVq_minus_gauss<std::array<RI::Tensor<std::complex<double>>, Ndim>,
                                          std::array<RI::Tensor<Tdata>, Ndim>>
        func_cal_dVq_minus_gauss = std::bind(&Ewald_Vq<Tdata>::cal_dVq_minus_gauss,
                                             this,
                                             std::ref(ucell),
                                             this->list_A0_pair_R,
                                             this->list_A1_pair_R,
                                             std::placeholders::_1);
    const T_func_DPcal_Vq_dVq_gauss<std::array<RI::Tensor<std::complex<double>>, Ndim>> func_cal_dVq_gauss
        = std::bind(&Ewald_Vq<Tdata>::cal_dVq_gauss,
                    this,
                    std::ref(ucell),
                    this->list_A0_k,
                    this->list_A1_k,
                    chi,
                    std::placeholders::_1);

    return set_Vq_dVq(ucell, list_A0_pair_k, list_A1_pair_k, dVs_minus_gauss,
                      func_cal_dVq_minus_gauss, func_cal_dVq_gauss);
}

template <typename Tdata>
template <typename Tout, typename Tin>
auto Ewald_Vq<Tdata>::set_Vq_dVq(const UnitCell& ucell,
                                 const std::vector<TA>& list_A0_pair_k,
                                 const std::vector<TAK>& list_A1_pair_k,
                                 std::map<TA, std::map<TAC, Tin>>& Vs_dVs_minus_gauss_in,
                                 const T_func_DPcal_Vq_dVq_minus_gauss<Tout, Tin>& func_cal_Vq_dVq_minus_gauss,
                                 const T_func_DPcal_Vq_dVq_gauss<Tout>& func_cal_Vq_dVq_gauss)
    -> std::map<TA, std::map<TAK, Tout>>
{
    ModuleBase::TITLE("Ewald_Vq", "set_Vq_dVq");
    ModuleBase::timer::start("Ewald_Vq", "set_Vq_dVq");

    using namespace RI::Array_Operator;
    using Tin_convert = typename LRI_CV_Tools::TinType<Tout>::type;
    std::map<TA, std::map<TAK, Tout>> Vq_dVq;
    const int shift_for_mpi = std::floor(this->nks0 / 2.0);

    // MPI: {ia0, {ia1, R}} to {ia0, ia1}
    std::set<TA> atoms00;
    std::set<TA> atoms01;
    for (const auto& I: this->list_A0_pair_R)
    {
        atoms00.insert(I);
    }
    for (const auto& JR: this->list_A1_pair_R)
    {
        atoms01.insert(JR.first);
    }

    std::map<TA, std::map<TAC, Tin>> Vs_dVs_minus_gauss
        = RI_2D_Comm::comm_map2_first(this->mpi_comm, Vs_dVs_minus_gauss_in, atoms00, atoms01);
    std::map<TA, std::map<TAK, Tout>> Vq_dVq_minus_gauss = func_cal_Vq_dVq_minus_gauss(Vs_dVs_minus_gauss); //{ia0, ia1}

    // MPI: {ia0, {ia1, k}} to {ia0, ia1}
    std::map<TA, std::map<TAK, Tout>> Vq_dVq_gauss_out = func_cal_Vq_dVq_gauss(shift_for_mpi); //{ia0, {ia1, k}}
    // MPI: {ia0, {ia1, k}} to {ia0, ia1}
    std::set<TA> atoms10;
    std::set<TA> atoms11;
    for (const auto& I: this->list_A0_pair_k)
    {
        atoms10.insert(I);
    }
    for (const auto& JR: this->list_A1_pair_k)
    {
        atoms11.insert(JR.first);
    }

    std::map<TA, std::map<TAK, Tout>> Vq_dVq_gauss
        = RI_2D_Comm::comm_map2_first(this->mpi_comm, Vq_dVq_gauss_out, atoms10, atoms11); //{ia0, ia1}

#pragma omp parallel
    for (size_t i0 = 0; i0 < list_A0_pair_k.size(); ++i0)
    {
#pragma omp for schedule(dynamic) nowait
        for (size_t i1 = 0; i1 < list_A1_pair_k.size(); ++i1)
        {
            const TA iat0 = list_A0_pair_k[i0];
            const int it0 = ucell.iat2it[iat0];
            const TA iat1 = list_A1_pair_k[i1].first;
            const int it1 = ucell.iat2it[iat1];
            const int ik = list_A1_pair_k[i1].second[0] + shift_for_mpi;
            const TAK re_index = std::make_pair(iat1, std::array<int, 1>{ik});

            // check the Fourier transformed V(q)
            // whether ccp_rmesh_times * Rcut >= rIJ
            // skip some IJ pairs
            const typename std::map<TA, std::map<TAK, Tout>>::const_iterator it_outer
                = Vq_dVq_minus_gauss.find(list_A0_pair_k[i0]);
            const bool has_short_range = it_outer != Vq_dVq_minus_gauss.end()
                                         && it_outer->second.find(re_index) != it_outer->second.end();
            // In a slab the long-range kernel exp(-q |dz|) / q is nonzero
            // even for pairs whose short-range residual has decayed, e.g.
            // two planes far apart along z. Keep such pairs with a zero
            // residual instead of dropping the Gaussian block altogether.
            if (!has_short_range && this->ewald_dimension != 2)
                continue;

            const size_t size0 = this->index_abfs[it0].count_size;
            const size_t size1 = this->index_abfs[it1].count_size;
            Tout short_range;
            LRI_CV_Tools::init_elem(short_range, size0, size1);
            if (has_short_range)
                short_range = it_outer->second.at(re_index);
            Tout data;
            LRI_CV_Tools::init_elem(data, size0, size1);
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
                            Tin_convert frac = RI::Global_Func::convert<Tin_convert>(pA * pB);
                            for (size_t m0 = 0; m0 != 2 * l0 + 1; ++m0)
                            {
                                const size_t index0 = this->index_abfs.at(it0).at(l0).at(n0).at(m0);
                                const size_t lm0 = l0 * l0 + m0;
                                for (size_t m1 = 0; m1 != 2 * l1 + 1; ++m1)
                                {
                                    const size_t index1 = this->index_abfs.at(it1).at(l1).at(n1).at(m1);
                                    const size_t lm1 = l1 * l1 + m1;

                                    LRI_CV_Tools::add_elem(data,
                                                           index0,
                                                           index1,
                                                           Vq_dVq_gauss.at(list_A0_pair_k[i0]).at(list_A1_pair_k[i1]),
                                                           lm0,
                                                           lm1,
                                                           frac);
                                }
                            }
                        }
                    }
                }
            }

            this->apply_gamma_g0_correction(ucell, it0, it1, ik, data);
#pragma omp critical(Ewald_Vq_set_Vq_dVq)
            if (this->ewald_dimension == 2 || LRI_CV_Tools::exist(short_range))
                Vq_dVq[list_A0_pair_k[i0]][re_index] = short_range + data;
        }
    }

    ModuleBase::timer::end("Ewald_Vq", "set_Vq_dVq");
    return Vq_dVq;
}

template<typename Tdata>
void Ewald_Vq<Tdata>::apply_gamma_g0_correction(const UnitCell& ucell,
                                                 const int it0,
                                                 const int it1,
                                                 const int ik,
                                                 RI::Tensor<std::complex<double>>& data) const
{
    // The terms are specific to the periodic kernel 4 pi / G^2.
    if (this->ewald_dimension != 3)
    {
        return;
    }
    const double alpha = EwaldVqDetail::fock_alpha_sum(this->coulomb_param);
    if (!EwaldVqDetail::gamma_g0_correction_applies(this->kvec_c.at(static_cast<std::size_t>(ik)).norm(), alpha))
    {
        return;
    }
    data += EwaldVqDetail::gamma_g0_correction(ucell.omega,
                                               alpha,
                                               this->multipole.at(it0),
                                               this->s_second_moment.at(it0),
                                               this->index_abfs.at(it0),
                                               this->multipole.at(it1),
                                               this->s_second_moment.at(it1),
                                               this->index_abfs.at(it1));
}

template<typename Tdata>
void Ewald_Vq<Tdata>::apply_gamma_g0_correction(const UnitCell&,
                                                 const int,
                                                 const int,
                                                 const int,
                                                 std::array<RI::Tensor<std::complex<double>>, Ndim>&) const
{
    // The terms do not depend on the distance between the atoms, so their
    // derivative vanishes.
}

#endif
