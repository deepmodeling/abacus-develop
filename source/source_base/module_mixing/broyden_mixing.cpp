#include "broyden_mixing.h"

#include "source_base/module_external/lapack_connector.h"
#include "source_base/module_container/base/third_party/blas.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"

#include <cstdlib>
#include <limits>
#include <new>

namespace Base_Mixing
{
template void Broyden_Mixing::tem_push_data(Mixing_Data& mdata,
                                            const double* data_in,
                                            const double* data_out,
                                            std::function<void(double*)> screen,
                                            std::function<void(double*, const double*, const double*)> mix,
                                            const bool& need_calcoef);
template void Broyden_Mixing::tem_push_data(
    Mixing_Data& mdata,
    const std::complex<double>* data_in,
    const std::complex<double>* data_out,
    std::function<void(std::complex<double>*)> screen,
    std::function<void(std::complex<double>*, const std::complex<double>*, const std::complex<double>*)> mix,
    const bool& need_calcoef);

template <class FPTYPE>
void Broyden_Mixing::tem_push_data(Mixing_Data& mdata,
                                   const FPTYPE* data_in,
                                   const FPTYPE* data_out,
                                   std::function<void(FPTYPE*)> screen,
                                   std::function<void(FPTYPE*, const FPTYPE*, const FPTYPE*)> mix,
                                   const bool& need_calcoef)
{
    const size_t length = mdata.length;
    std::vector<FPTYPE> F_tmp(length);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (size_t i = 0; i < length; ++i)
    {
        F_tmp[i] = data_out[i] - data_in[i];
    }

    // get screened F
    if (screen != nullptr)
        screen(F_tmp.data());

    // container::Tensor data = data_in + mixing_beta * F;
    std::vector<FPTYPE> data(length);
    mix(data.data(), data_in, F_tmp.data());

    if (!need_calcoef)
    {
        mdata.push(data.data());
        return;
    }

    if (address != &mdata && address != nullptr)
        ModuleBase::WARNING_QUIT(
            "Broyden_Mixing",
            "One Broyden_Mixing object can only bind one Mixing_Data object to calculate coefficients");

    if (mdata.ndim_use == 0)
    {
        // Allocate before advancing the history so a failed first push can be retried.
        const size_t bytes = sizeof(FPTYPE) * length;
        if (mixing_ndim > 0 && bytes > std::numeric_limits<size_t>::max() / mixing_ndim)
        {
            throw std::bad_alloc();
        }
        const size_t history_bytes = bytes * mixing_ndim;
        std::free(F);
        std::free(dF);
        F = std::malloc(bytes);
        dF = std::malloc(history_bytes);
        if ((bytes != 0 && F == nullptr) || (history_bytes != 0 && dF == nullptr))
        {
            std::free(F);
            std::free(dF);
            F = nullptr;
            dF = nullptr;
            throw std::bad_alloc();
        }
        address = &mdata;
    }
    mdata.push(data.data());

    FPTYPE* FP_F = static_cast<FPTYPE*>(F);
    if (mdata.ndim_use == 1)
    {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (size_t i = 0; i < length; ++i)
        {
            FP_F[i] = F_tmp[i];
        }
    }
    else
    {
        this->ndim_cal_dF = std::min(this->ndim_cal_dF + 1, this->mixing_ndim);
        start_dF = (this->start_dF + 1) % this->mixing_ndim;
        FPTYPE* FP_dF = static_cast<FPTYPE*>(dF);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (size_t i = 0; i < length; ++i)
        {
            FP_F[i] = F_tmp[i];
            // dF{n} = F{n-1} - F{n} = -(F{n} - F{n-1})
            FP_dF[start_dF * length + i] -= FP_F[i];
        }
    }
};

template void Broyden_Mixing::tem_cal_coef(const Mixing_Data& mdata,
                                           std::function<double(double*, double*)> inner_product);
template void Broyden_Mixing::tem_cal_coef(
    const Mixing_Data& mdata,
    std::function<double(std::complex<double>*, std::complex<double>*)> inner_product);

template <class FPTYPE>
void Broyden_Mixing::tem_cal_coef(const Mixing_Data& mdata, std::function<double(FPTYPE*, FPTYPE*)> inner_product)
{
    ModuleBase::TITLE("Broyden_Mixing", "Simplified_Broyden_mixing");
    ModuleBase::timer::start("Broyden_Mixing", "tem_cal_coef");

    if (address != &mdata && address != nullptr)
    {
        ModuleBase::WARNING_QUIT(
                "Broyden_mixing",
                "One Broyden_Mixing object can only bind one Mixing_Data object to calculate coefficients");
    }

    const size_t length = mdata.length;
    FPTYPE* FP_dF = static_cast<FPTYPE*>(dF);
    FPTYPE* FP_F = static_cast<FPTYPE*>(F);

    if (ndim_cal_dF > 0)
    {
        ModuleBase::matrix beta_tmp(ndim_cal_dF, ndim_cal_dF);
        // beta(i, j) = <dF_i, dF_j>
        for (int i = 0; i < ndim_cal_dF; ++i)
        {
            FPTYPE* dFi = FP_dF + i * length;
            for (int j = i; j < ndim_cal_dF; ++j)
            {
                if (i != start_dF && j != start_dF)
                {
                    beta_tmp(i, j) = beta(i, j);
                }
                else
                {
                    FPTYPE* dFj = FP_dF + j * length;
                    beta(i, j) = beta_tmp(i, j) = inner_product(dFi, dFj);
                }
                if (j != i)
                {
                    beta_tmp(j, i) = beta_tmp(i, j);
                }
            }
        }
        double* work = new double[std::max(1, 3 * ndim_cal_dF - 1)];   // workspace
        char uu = 'U';
        char vv = 'V';
        int info = 0;
        int lwork = std::max(1, 3 * ndim_cal_dF - 1);
        // gamma means the coeficients for mixing
        // but now gamma store <dFi|Fm>, namely c
        std::vector<double> gamma(ndim_cal_dF);
        for (int i = 0; i < ndim_cal_dF; ++i)
        {
            FPTYPE* dFi = FP_dF + i * length;
            gamma[i] = inner_product(dFi, FP_F);
        }

        // solve aG = c with a truncated pseudo-inverse
        std::vector<double> eigenvalues(ndim_cal_dF);
        dsyev_(&vv,
               &uu,
               &ndim_cal_dF,
               beta_tmp.c,
               &ndim_cal_dF,
               eigenvalues.data(),
               work,
               &lwork,
               &info);
        if (info != 0)
        {
            ModuleBase::WARNING_QUIT("Charge_Mixing", "Error when DSYEV.");
        }
        std::vector<double> gamma_eigen(ndim_cal_dF);
        for (int i = 0; i < ndim_cal_dF; ++i)
        {
            for (int j = 0; j < ndim_cal_dF; ++j)
            {
                gamma_eigen[i] += beta_tmp(i, j) * gamma[j];
            }
            if (eigenvalues[i] > 1.0e-12 * eigenvalues[ndim_cal_dF - 1])
            {
                gamma_eigen[i] /= eigenvalues[i];
            }
            else
            {
                gamma_eigen[i] = 0.0;
            }
        }
        std::fill(gamma.begin(), gamma.end(), 0.0);
        for (int i = 0; i < ndim_cal_dF; ++i)
        {
            for (int j = 0; j < ndim_cal_dF; ++j)
            {
                gamma[i] += beta_tmp(j, i) * gamma_eigen[j];
            }
        }

        // after solving, gamma store the coeficients for mixing
        coef[mdata.start] = 1 + gamma[dFindex_move(0)];
        for (int i = 1; i < ndim_cal_dF; ++i)
        {
            coef[mdata.index_move(-i)] = gamma[dFindex_move(-i)] - gamma[dFindex_move(-i + 1)];
        }
        coef[mdata.index_move(-ndim_cal_dF)] = -gamma[dFindex_move(-ndim_cal_dF + 1)];

        delete[] work;
    }
    else
    {
        coef[0] = 1.0;
    }

    FPTYPE* dFnext = FP_dF + dFindex_move(1) * length;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (size_t i = 0; i < length; ++i)
    {
        dFnext[i] = FP_F[i];
    }
    ModuleBase::timer::end("Broyden_Mixing", "tem_cal_coef");
};
} // namespace Base_Mixing
