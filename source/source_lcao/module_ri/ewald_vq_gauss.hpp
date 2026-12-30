#ifndef EWALD_VQ_GAUSS_HPP
#define EWALD_VQ_GAUSS_HPP

//=======================
// AUTHOR : jiyy
// DATE :   2024-03-08
//=======================

// Gaussian images in Ewald_Vq: the real-space and reciprocal-space blocks of
// the Gaussian functions.

#include "ewald_vq.h"
#include "lri_cv_tools.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include <RI/global/Global_Func-1.h>

#include <complex>
#include <cstddef>
#include <functional>
#include <map>
#include <string>
#include <vector>

template <typename Tdata>
auto Ewald_Vq<Tdata>::cal_Vs_gauss(const UnitCell& ucell, const std::vector<TA>& list_A0, const std::vector<TAC>& list_A1)
    -> std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>
{
    ModuleBase::TITLE("Ewald_Vq", "cal_Vs_gauss");
    ModuleBase::timer::start("Ewald_Vq", "cal_Vs_gauss");

    std::map<std::string, bool> flags = {{"writable_Vws", true}};
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_gauss = this->cv.cal_Vs(ucell, list_A0, list_A1, flags);
    this->cv.Vws = LRI_CV_Tools::get_CVws(ucell, Vs_gauss);

    ModuleBase::timer::end("Ewald_Vq", "cal_Vs_gauss");
    return Vs_gauss;
}

template <typename Tdata>
auto Ewald_Vq<Tdata>::cal_dVs_gauss(const UnitCell& ucell, const std::vector<TA>& list_A0, const std::vector<TAC>& list_A1)
    -> std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>>
{
    ModuleBase::TITLE("Ewald_Vq", "cal_dVs_gauss");
    ModuleBase::timer::start("Ewald_Vq", "cal_dVs_gauss");

    std::map<std::string, bool> flags = {{"writable_dVws", true}};

    std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>> dVs_gauss
        = this->cv.cal_dVs(ucell, list_A0, list_A1, flags);
    this->cv.dVws = LRI_CV_Tools::get_dCVws(ucell, dVs_gauss);

    ModuleBase::timer::end("Ewald_Vq", "cal_dVs_gauss");
    return dVs_gauss;
}

template <typename Tdata>
std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>> Ewald_Vq<Tdata>::cal_Vs_minus_gauss(
    const UnitCell& ucell,
    const std::vector<TA>& list_A0,
    const std::vector<TAC>& list_A1,
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_in)
{
    return this->cal_Vs_minus_gauss_with_tail(ucell, list_A0, list_A1, Vs_in, false);
}

template <typename Tdata>
std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>> Ewald_Vq<Tdata>::cal_Vs_minus_gauss_with_tail(const UnitCell& ucell,
                                         const std::vector<TA>& list_A0,
                                         const std::vector<TAC>& list_A1,
                                         std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_in,
                                         const bool truncate_analytic_tail)
{
    ModuleBase::TITLE("Ewald_Vq", "cal_Vs_minus_gauss");
    ModuleBase::timer::start("Ewald_Vq", "cal_Vs_minus_gauss");

    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_gauss = this->cal_Vs_gauss(ucell, list_A0, list_A1);
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> Vs_minus_gauss;
    if (truncate_analytic_tail)
    {
        Vs_minus_gauss = this->set_Vs_minus_gauss_common_candidates(ucell, list_A0, list_A1, Vs_in, Vs_gauss);
    }
    else
    {
        Vs_minus_gauss = this->set_Vs_dVs_minus_gauss(ucell, list_A0, list_A1, Vs_in, Vs_gauss);
    }

    ModuleBase::timer::end("Ewald_Vq", "cal_Vs_minus_gauss");
    return Vs_minus_gauss;
}

template <typename Tdata>
auto Ewald_Vq<Tdata>::cal_dVs_minus_gauss(const UnitCell& ucell,
                                          const std::vector<TA>& list_A0,
                                          const std::vector<TAC>& list_A1,
                                          std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>>& dVs_in)
    -> std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>>
{
    ModuleBase::TITLE("Ewald_Vq", "cal_dVs_minus_gauss");
    ModuleBase::timer::start("Ewald_Vq", "cal_dVs_minus_gauss");

    std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>> dVs_gauss
        = this->cal_dVs_gauss(ucell, list_A0, list_A1);
    std::map<TA, std::map<TAC, std::array<RI::Tensor<Tdata>, Ndim>>> dVs_minus_gauss
        = this->set_Vs_dVs_minus_gauss(ucell, list_A0, list_A1, dVs_in, dVs_gauss);

    ModuleBase::timer::end("Ewald_Vq", "cal_dVs_minus_gauss");
    return dVs_minus_gauss;
}

template <typename Tdata>
auto Ewald_Vq<Tdata>::cal_Vq_gauss(const UnitCell& ucell,
                                   const std::vector<TA>& list_A0_k,
                                   const std::vector<TAK>& list_A1_k,
                                   const double& chi,
                                   const int& shift_for_mpi)
    -> std::map<TA, std::map<TAK, RI::Tensor<std::complex<double>>>>
{
    ModuleBase::TITLE("Ewald_Vq", "cal_Vq_gauss");
    ModuleBase::timer::start("Ewald_Vq", "cal_Vq_gauss");

    using VqKernel = T_func_DPget_Vq_dVq<RI::Tensor<std::complex<double>>>;
    const VqKernel func_DPget_Vq
        = this->ewald_dimension == 2
              ? VqKernel(std::bind(&Gaussian_Abfs::get_Vq_2d,
                                   &this->gaussian_abfs,
                                   std::placeholders::_1,
                                   std::placeholders::_2,
                                   std::placeholders::_3,
                                   chi,
                                   std::placeholders::_4,
                                   this->gaunt))
              : VqKernel(std::bind(&Gaussian_Abfs::get_Vq,
                                   &this->gaussian_abfs,
                                   std::placeholders::_1,
                                   std::placeholders::_2,
                                   std::placeholders::_3,
                                   chi,
                                   std::placeholders::_4,
                                   this->gaunt));
    auto Vq_gauss = this->set_Vq_dVq_gauss(ucell, list_A0_k, list_A1_k, shift_for_mpi, func_DPget_Vq);

    ModuleBase::timer::end("Ewald_Vq", "cal_Vq_gauss");
    return Vq_gauss;
}

template <typename Tdata>
auto Ewald_Vq<Tdata>::cal_dVq_gauss(const UnitCell& ucell,
                                    const std::vector<TA>& list_A0_k,
                                    const std::vector<TAK>& list_A1_k,
                                    const double& chi,
                                    const int& shift_for_mpi)
    -> std::map<TA, std::map<TAK, std::array<RI::Tensor<std::complex<double>>, Ndim>>>
{
    ModuleBase::TITLE("Ewald_Vq", "cal_dVq_gauss");
    ModuleBase::timer::start("Ewald_Vq", "cal_dVq_gauss");

    this->require_three_dimensions("cal_dVq_gauss");

    const T_func_DPget_Vq_dVq<std::array<RI::Tensor<std::complex<double>>, Ndim>> func_DPget_dVq
        = std::bind(&Gaussian_Abfs::get_dVq,
                    &this->gaussian_abfs,
                    std::placeholders::_1,
                    std::placeholders::_2,
                    std::placeholders::_3,
                    chi,
                    std::placeholders::_4,
                    this->gaunt);

    using namespace RI::Array_Operator;
    using Blocks = std::map<TA, std::map<TAK, std::array<RI::Tensor<std::complex<double>>, Ndim>>>;
    Blocks dVq_gauss = this->set_Vq_dVq_gauss(ucell, list_A0_k, list_A1_k, shift_for_mpi, func_DPget_dVq);

    // Convert from tau0 - tau1 to the real-space displacement convention.
    for (typename Blocks::value_type& row : dVq_gauss)
    {
        for (typename Blocks::mapped_type::value_type& block : row.second)
        {
            if (row.first != block.first.first)
            {
                block.second = -block.second;
            }
        }
    }

    ModuleBase::timer::end("Ewald_Vq", "cal_dVq_gauss");
    return dVq_gauss;
}

template <typename Tdata>
template <typename Tresult>
auto Ewald_Vq<Tdata>::set_Vq_dVq_gauss(const UnitCell& ucell,
                                       const std::vector<TA>& list_A0_k,
                                       const std::vector<TAK>& list_A1_k,
                                       const int& shift_for_mpi,
                                       const T_func_DPget_Vq_dVq<Tresult>& func_DPget_Vq_dVq)
    -> std::map<TA, std::map<TAK, Tresult>>
{
    ModuleBase::TITLE("Ewald_Vq", "set_Vq_dVq_gauss");
    ModuleBase::timer::start("Ewald_Vq", "set_Vq_dVq_gauss");

    std::map<TA, std::map<TAK, Tresult>> Vq_dVq_gauss_out;
    for(const auto &param_list : this->coulomb_param)
    {
        std::complex<double> alpha;
        for(const auto &param : param_list.second)
        {
            alpha = std::complex<double>(std::stod(param.at("alpha")), 0);
        }
#pragma omp parallel
        for (size_t i0 = 0; i0 < list_A0_k.size(); ++i0)
        {
#pragma omp for schedule(dynamic) nowait
            for (size_t i1 = 0; i1 < list_A1_k.size(); ++i1)
            {
                const TA iat0 = list_A0_k[i0];
                const int it0 = ucell.iat2it[iat0];
                const int ia0 = ucell.iat2ia[iat0];
                const ModuleBase::Vector3<double> tau0 = ucell.atoms[it0].tau[ia0];

                const TA iat1 = list_A1_k[i1].first;
                const int it1 = ucell.iat2it[iat1];
                const int ia1 = ucell.iat2ia[iat1];
                const ModuleBase::Vector3<double> tau1 = ucell.atoms[it1].tau[ia1];
                const size_t ik = list_A1_k[i1].second[0] + shift_for_mpi;

                const ModuleBase::Vector3<double> tau = tau0 - tau1;
                auto data
                    = func_DPget_Vq_dVq(this->g_abfs_ccp.at(it0).size() - 1, this->g_abfs.at(it1).size() - 1, ik, tau);

#pragma omp critical(Ewald_Vq_set_Vq_dVq_gauss)
                Vq_dVq_gauss_out[list_A0_k[i0]][list_A1_k[i1]] = LRI_CV_Tools::mul2(alpha, data);
            }
        }
    }

    ModuleBase::timer::end("Ewald_Vq", "set_Vq_dVq_gauss");
    return Vq_dVq_gauss_out;
}

#endif
