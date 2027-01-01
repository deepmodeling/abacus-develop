#include "math_chebyshev.h"

#include "source_base/module_external/blas_connector.h"
#include "source_base/constants.h"
#include "source_base/global_function.h"
#include "source_base/parallel_reduce.h"
#include "source_base/module_container/ATen/kernels/blas.h"
#include "source_base/tool_quit.h"

#include <cassert>
#include <limits>
#include <vector>

namespace ModuleBase
{

FFTW<double>::FFTW(const int norder2_in)
{
    ccoef = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * norder2_in);
    dcoef = (double*)fftw_malloc(sizeof(double) * norder2_in);
    coef_plan = fftw_plan_dft_r2c_1d(norder2_in, dcoef, ccoef, FFTW_ESTIMATE);
}
FFTW<double>::~FFTW()
{
    fftw_destroy_plan(coef_plan);
    fftw_free(ccoef);
    fftw_free(dcoef);
}
void FFTW<double>::execute_fftw()
{
    fftw_execute(this->coef_plan);
}

#ifdef __FLOAT_FFTW
FFTW<float>::FFTW(const int norder2_in)
{
    ccoef = (fftwf_complex*)fftw_malloc(sizeof(fftwf_complex) * norder2_in);
    dcoef = (float*)fftw_malloc(sizeof(float) * norder2_in);
    coef_plan = fftwf_plan_dft_r2c_1d(norder2_in, dcoef, ccoef, FFTW_ESTIMATE);
}
FFTW<float>::~FFTW()
{
    fftwf_destroy_plan(coef_plan);
    fftw_free(ccoef);
    fftw_free(dcoef);
}
void FFTW<float>::execute_fftw()
{
    fftwf_execute(this->coef_plan);
}
#endif

// A number to control the number of grids in C_n integration
#define EXTEND 16

template <typename REAL, typename Device>
Chebyshev<REAL, Device>::Chebyshev(const int norder_in) : fftw(2 * EXTEND * norder_in)
{
    this->norder = norder_in;
    norder2 = 2 * norder * EXTEND;
    if (this->norder < 1)
    {
        ModuleBase::WARNING_QUIT("Chebyshev", "The Chebyshev expansion order should be at least 1!");
    }
    coefr_cpu = new REAL[norder];
    coefc_cpu = new std::complex<REAL>[norder];
    if (base_device::get_device_type(this->ctx) == base_device::GpuDevice)
    {
        resmem_var_op()(this->coef_real, norder);
        resmem_complex_op()(this->coef_complex, norder);
    }
    else
    {
        coef_real = coefr_cpu;
        coef_complex = coefc_cpu;
    }
    polytrace = new REAL[norder];

    // ndmin = ndmax = ndmax_in;
    getcoef_complex = false;
    getcoef_real = false;
}

template <typename REAL, typename Device>
Chebyshev<REAL, Device>::~Chebyshev()
{
    delete[] polytrace;
    if (base_device::get_device_type(this->ctx) == base_device::GpuDevice)
    {
        delmem_var_op()(this->coef_real);
        delmem_complex_op()(this->coef_complex);
    }
    else
    {
        coef_real = nullptr;
        coef_complex = nullptr;
    }

    delete[] coefr_cpu;
    delete[] coefc_cpu;
}

template <typename REAL, typename Device>
void Chebyshev<REAL, Device>::getpolyval(const REAL x, REAL* polyval, const int N)
{
    if (N <= 0) { return; }
    polyval[0] = 1;
    if (N == 1) { return; }
    polyval[1] = x;
    for (int i = 2; i < N; ++i)
    {
        polyval[i] = 2 * x * polyval[i - 1] - polyval[i - 2];
    }
}
template <typename REAL, typename Device>
inline REAL Chebyshev<REAL, Device>::recurs(const REAL x, const REAL Tn, REAL const Tn_1)
{
    return 2 * x * Tn - Tn_1;
}

template <typename REAL, typename Device>
REAL Chebyshev<REAL, Device>::ddot_real(const std::complex<REAL>* psi_L,
                                        const std::complex<REAL>* psi_R,
                                        const int N,
                                        const int LDA,
                                        const int m)
{
    if (N == 0 || m == 0) { return 0; }
    REAL result = 0;
    const base_device::DEVICE_CPU* cpu_ctx = {};
    if (N == LDA || m == 1)
    {
        int dim2 = 2 * N * m;
        REAL *pL, *pR;
        pL = (REAL*)psi_L;
        pR = (REAL*)psi_R;
        REAL* dot_device = nullptr;
        resmem_var_op()(dot_device, 1);
        container::kernels::blas_dot<REAL, ct_Device>()(dim2, pL, 1, pR, 1, dot_device);
        syncmem_var_d2h_op()(&result, dot_device, 1);
        delmem_var_op()(dot_device);
    }
    else
    {
        REAL *pL, *pR;
        pL = (REAL*)psi_L;
        pR = (REAL*)psi_R;
        REAL* dot_device = nullptr;
        resmem_var_op()(dot_device, 1);
        for (int i = 0; i < m; ++i)
        {
            int dim2 = 2 * N;
            container::kernels::blas_dot<REAL, ct_Device>()(dim2, pL, 1, pR, 1, dot_device);
            REAL result_temp = 0;
            syncmem_var_d2h_op()(&result_temp, dot_device, 1);
            result += result_temp;
            pL += 2 * LDA;
            pR += 2 * LDA;
        }
        delmem_var_op()(dot_device);
    }
    return result;
}

template <typename REAL, typename Device>
void Chebyshev<REAL, Device>::calcoef_real(std::function<REAL(REAL)> fun)
{
    std::complex<REAL>* pcoef = (std::complex<REAL>*)this->fftw.ccoef;

    // three point = 2/3 M + 1/3 T;
    //-----------------------------------------------
    //(M)iddle point integral method part
    //-----------------------------------------------
    for (int i = 0; i < norder2; ++i)
    {
        this->fftw.dcoef[i] = fun((REAL)cos((i + 0.5) * ModuleBase::TWO_PI / norder2));
    }

    // this->fftw.dcoef --FFT--> fftw.pcoef
    this->fftw.execute_fftw();

    for (int i = 0; i < norder; ++i)
    {
        REAL phi = i * ModuleBase::PI / norder2;
        if (i == 0)
        {
            coefr_cpu[i] = (cos(phi) * pcoef[i].real() + sin(phi) * pcoef[i].imag()) / norder2 * 2 / 3;
        }
        else
        {
            coefr_cpu[i] = (cos(phi) * pcoef[i].real() + sin(phi) * pcoef[i].imag()) / norder2 * 4 / 3;
        }
    }

    //-----------------------------------------------
    //(T)rapezoid integral method part
    //-----------------------------------------------
    for (int i = 0; i < norder2; ++i)
    {
        this->fftw.dcoef[i] = fun(cos(i * ModuleBase::TWO_PI / norder2));
    }

    // this->fftw.dcoef --FFT--> fftw.pcoef
    this->fftw.execute_fftw();

    for (int i = 0; i < norder; ++i)
    {
        if (i == 0)
        {
            coefr_cpu[i] += real(pcoef[i]) / norder2 * 1 / 3;
        }
        else
        {
            coefr_cpu[i] += real(pcoef[i]) / norder2 * 2 / 3;
        }
    }

    if (base_device::get_device_type(this->ctx) == base_device::GpuDevice)
    {
        syncmem_var_h2d_op()(coef_real, coefr_cpu, norder);
    }

    getcoef_real = true;
    return;
}

template <typename REAL, typename Device>
void Chebyshev<REAL, Device>::calcoef_complex(std::function<std::complex<REAL>(std::complex<REAL>)> fun)
{
    std::complex<REAL>* pcoef = (std::complex<REAL>*)this->fftw.ccoef;

    // three point = 2/3 M + 1/3 T;
    //-----------------------------------------------
    //(M)iddle point integral method part
    //-----------------------------------------------
    for (int i = 0; i < norder2; ++i)
    {
        this->fftw.dcoef[i] = fun(cos((i + 0.5) * ModuleBase::TWO_PI / norder2)).real();
    }
    this->fftw.execute_fftw();
    for (int i = 0; i < norder; ++i)
    {
        REAL phi = i * ModuleBase::PI / norder2;
        if (i == 0)
        {
            coefc_cpu[i].real((cos(phi) * pcoef[i].real() + sin(phi) * pcoef[i].imag()) / norder2 * 2 / 3);
        }
        else
        {
            coefc_cpu[i].real((cos(phi) * pcoef[i].real() + sin(phi) * pcoef[i].imag()) / norder2 * 4 / 3);
        }
    }

    for (int i = 0; i < norder2; ++i)
    {
        this->fftw.dcoef[i] = fun(cos((i + 0.5) * ModuleBase::TWO_PI / norder2)).imag();
    }
    this->fftw.execute_fftw();
    for (int i = 0; i < norder; ++i)
    {
        REAL phi = i * ModuleBase::PI / norder2;
        if (i == 0)
        {
            coefc_cpu[i].imag((cos(phi) * pcoef[i].real() + sin(phi) * pcoef[i].imag()) / norder2 * 2 / 3);
        }
        else
        {
            coefc_cpu[i].imag((cos(phi) * pcoef[i].real() + sin(phi) * pcoef[i].imag()) / norder2 * 4 / 3);
        }
    }

    //-----------------------------------------------
    //(T)rapezoid integral method part
    //-----------------------------------------------
    for (int i = 0; i < norder2; ++i)
    {
        this->fftw.dcoef[i] = fun(cos(i * ModuleBase::TWO_PI / norder2)).real();
    }
    this->fftw.execute_fftw();
    for (int i = 0; i < norder; ++i)
    {
        if (i == 0)
        {
            coefc_cpu[i].real(real(coefc_cpu[i]) + real(pcoef[i]) / norder2 * 1 / 3);
        }
        else
        {
            coefc_cpu[i].real(real(coefc_cpu[i]) + real(pcoef[i]) / norder2 * 2 / 3);
        }
    }

    for (int i = 0; i < norder2; ++i)
    {
        this->fftw.dcoef[i] = fun(cos(i * ModuleBase::TWO_PI / norder2)).imag();
    }
    this->fftw.execute_fftw();
    for (int i = 0; i < norder; ++i)
    {
        if (i == 0)
        {
            coefc_cpu[i].imag(imag(coefc_cpu[i]) + real(pcoef[i]) / norder2 * 1 / 3);
        }
        else
        {
            coefc_cpu[i].imag(imag(coefc_cpu[i]) + real(pcoef[i]) / norder2 * 2 / 3);
        }
    }
    if (base_device::get_device_type(this->ctx) == base_device::GpuDevice)
    {
        syncmem_complex_h2d_op()(coef_complex, coefc_cpu, norder);
    }

    getcoef_complex = true;
    return;
}

template <typename REAL, typename Device>
void Chebyshev<REAL, Device>::calcoef_pair(std::function<REAL(REAL)> fun1, std::function<REAL(REAL)> fun2)
{
    std::complex<REAL>* pcoef = (std::complex<REAL>*)this->fftw.ccoef;

    // three point = 2/3 M + 1/3 T;
    //-----------------------------------------------
    //(M)iddle point integral method part
    //-----------------------------------------------
    for (int i = 0; i < norder2; ++i)
    {
        this->fftw.dcoef[i] = fun1(cos((i + 0.5) * ModuleBase::TWO_PI / norder2));
    }
    this->fftw.execute_fftw();
    for (int i = 0; i < norder; ++i)
    {
        REAL phi = i * ModuleBase::PI / norder2;
        if (i == 0)
        {
            coefc_cpu[i].real((cos(phi) * pcoef[i].real() + sin(phi) * pcoef[i].imag()) / norder2 * 2 / 3);
        }
        else
        {
            coefc_cpu[i].real((cos(phi) * pcoef[i].real() + sin(phi) * pcoef[i].imag()) / norder2 * 4 / 3);
        }
    }

    for (int i = 0; i < norder2; ++i)
    {
        this->fftw.dcoef[i] = fun2(cos((i + 0.5) * ModuleBase::TWO_PI / norder2));
    }
    this->fftw.execute_fftw();
    for (int i = 0; i < norder; ++i)
    {
        REAL phi = i * ModuleBase::PI / norder2;
        if (i == 0)
        {
            coefc_cpu[i].imag((cos(phi) * pcoef[i].real() + sin(phi) * pcoef[i].imag()) / norder2 * 2 / 3);
        }
        else
        {
            coefc_cpu[i].imag((cos(phi) * pcoef[i].real() + sin(phi) * pcoef[i].imag()) / norder2 * 4 / 3);
        }
    }

    //-----------------------------------------------
    //(T)rapezoid integral method part
    //-----------------------------------------------
    for (int i = 0; i < norder2; ++i)
    {
        this->fftw.dcoef[i] = fun1(cos(i * ModuleBase::TWO_PI / norder2));
    }
    this->fftw.execute_fftw();
    for (int i = 0; i < norder; ++i)
    {
        if (i == 0)
        {
            coefc_cpu[i].real(real(coefc_cpu[i]) + real(pcoef[i]) / norder2 * 1 / 3);
        }
        else
        {
            coefc_cpu[i].real(real(coefc_cpu[i]) + real(pcoef[i]) / norder2 * 2 / 3);
        }
    }

    for (int i = 0; i < norder2; ++i)
    {
        this->fftw.dcoef[i] = fun2(cos(i * ModuleBase::TWO_PI / norder2));
    }
    this->fftw.execute_fftw();
    for (int i = 0; i < norder; ++i)
    {
        if (i == 0)
        {
            coefc_cpu[i].imag(imag(coefc_cpu[i]) + real(pcoef[i]) / norder2 * 1 / 3);
        }
        else
        {
            coefc_cpu[i].imag(imag(coefc_cpu[i]) + real(pcoef[i]) / norder2 * 2 / 3);
        }
    }

    if (base_device::get_device_type(this->ctx) == base_device::GpuDevice)
    {
        syncmem_complex_h2d_op()(coef_complex, coefc_cpu, norder);
    }

    getcoef_complex = true;
    return;
}

template <typename REAL, typename Device>
void Chebyshev<REAL, Device>::calfinalvec_real(
    std::function<void(std::complex<REAL>*, std::complex<REAL>*, const int)> funA,
    std::complex<REAL>* wavein,
    std::complex<REAL>* waveout,
    const int N,
    const int LDA,
    const int m)
{
    if (!getcoef_real)
    {
        ModuleBase::WARNING_QUIT("Chebyshev<REAL>", "Please calculate coef_real first!");
    }

    std::complex<REAL>* arraynp1 = nullptr;
    std::complex<REAL>* arrayn = nullptr;
    std::complex<REAL>* arrayn_1 = nullptr;
    assert(N >= 0 && LDA >= N);
    int ndmxt = 0;
    if (m == 1)
    {
        ndmxt = N * m;
    }
    else
    {
        ndmxt = LDA * m;
    }

    if (m == 0) { return; }
    if (norder == 1)
    {
        apply_t0(wavein, waveout, ndmxt, std::complex<REAL>(coefr_cpu[0], 0));
        return;
    }

    resmem_complex_op()(arraynp1, ndmxt);
    resmem_complex_op()(arrayn, ndmxt);
    resmem_complex_op()(arrayn_1, ndmxt);

    memcpy_complex_op()(arrayn_1, wavein, ndmxt);
    // ModuleBase::GlobalFunc::DCOPY(wavein, arrayn_1, ndmxt);

    funA(arrayn_1, arrayn, m);

    // 0- & 1-st order
    setmem_complex_op()(waveout, 0, ndmxt);
    std::complex<REAL> coef0 = std::complex<REAL>(coefr_cpu[0], 0);
    container::kernels::blas_axpy<std::complex<REAL>, ct_Device>()(ndmxt, &coef0, arrayn_1, 1, waveout, 1);
    std::complex<REAL> coef1 = std::complex<REAL>(coefr_cpu[1], 0);
    container::kernels::blas_axpy<std::complex<REAL>, ct_Device>()(ndmxt, &coef1, arrayn, 1, waveout, 1);
    // for (int i = 0; i < ndmxt; ++i)
    // {
    //     waveout[i] = coef_real[0] * arrayn_1[i] + coef_real[1] * arrayn[i];
    // }

    // more than 1-st orders
    for (int ior = 2; ior < norder; ++ior)
    {
        recurs_complex(funA, arraynp1, arrayn, arrayn_1, N, LDA, m);
        std::complex<REAL> coefior = std::complex<REAL>(coefr_cpu[ior], 0);
        container::kernels::blas_axpy<std::complex<REAL>, ct_Device>()(ndmxt, &coefior, arraynp1, 1, waveout, 1);
        // for (int i = 0; i < ndmxt; ++i)
        // {
        //     waveout[i] += coef_real[ior] * arraynp1[i];
        // }
        std::complex<REAL>* tem = arrayn_1;
        arrayn_1 = arrayn;
        arrayn = arraynp1;
        arraynp1 = tem;
    }
    delmem_complex_op()(arraynp1);
    delmem_complex_op()(arrayn);
    delmem_complex_op()(arrayn_1);
    return;
}

template <typename REAL, typename Device>
void Chebyshev<REAL, Device>::calfinalvec_complex(
    std::function<void(std::complex<REAL>*, std::complex<REAL>*, const int)> funA,
    std::complex<REAL>* wavein,
    std::complex<REAL>* waveout,
    const int N,
    const int LDA,
    const int m)
{
    if (!getcoef_complex)
    {
        ModuleBase::WARNING_QUIT("Chebyshev", "Please calculate coef_complex first!");
    }

    std::complex<REAL>* arraynp1 = nullptr;
    std::complex<REAL>* arrayn = nullptr;
    std::complex<REAL>* arrayn_1 = nullptr;
    assert(N >= 0 && LDA >= N);
    int ndmxt = 0;
    if (m == 1)
    {
        ndmxt = N * m;
    }
    else
    {
        ndmxt = LDA * m;
    }

    if (m == 0) { return; }
    if (norder == 1)
    {
        apply_t0(wavein, waveout, ndmxt, coefc_cpu[0]);
        return;
    }

    resmem_complex_op()(arraynp1, ndmxt);
    resmem_complex_op()(arrayn, ndmxt);
    resmem_complex_op()(arrayn_1, ndmxt);

    memcpy_complex_op()(arrayn_1, wavein, ndmxt);

    funA(arrayn_1, arrayn, m);

    // 0- & 1-st order
    setmem_complex_op()(waveout, 0, ndmxt);
    container::kernels::blas_axpy<std::complex<REAL>, ct_Device>()(ndmxt, &coefc_cpu[0], arrayn_1, 1, waveout, 1);
    container::kernels::blas_axpy<std::complex<REAL>, ct_Device>()(ndmxt, &coefc_cpu[1], arrayn, 1, waveout, 1);
    // for (int i = 0; i < ndmxt; ++i)
    // {
    //     waveout[i] = coef_complex[0] * arrayn_1[i] + coef_complex[1] * arrayn[i];
    // }

    // more than 1-st orders
    for (int ior = 2; ior < norder; ++ior)
    {
        recurs_complex(funA, arraynp1, arrayn, arrayn_1, N, LDA, m);
        container::kernels::blas_axpy<std::complex<REAL>, ct_Device>()(ndmxt, &coefc_cpu[ior], arraynp1, 1, waveout, 1);
        // for (int i = 0; i < ndmxt; ++i)
        // {
        //     waveout[i] += coef_complex[ior] * arraynp1[i];
        // }
        std::complex<REAL>* tem = arrayn_1;
        arrayn_1 = arrayn;
        arrayn = arraynp1;
        arraynp1 = tem;
    }
    delmem_complex_op()(arraynp1);
    delmem_complex_op()(arrayn);
    delmem_complex_op()(arrayn_1);
    return;
}

template <typename REAL, typename Device>
void Chebyshev<REAL, Device>::calpolyvec_complex(
    std::function<void(std::complex<REAL>*, std::complex<REAL>*, const int)> funA,
    std::complex<REAL>* wavein,
    std::complex<REAL>* polywaveout,
    const int N,
    const int LDA,
    const int m)
{

    assert(N >= 0 && LDA >= N);
    const int ndmxt = LDA * m;

    if (m == 0) { return; }
    std::complex<REAL>* arrayn_1 = polywaveout;

    std::complex<REAL>*tmpin = wavein, *tmpout = arrayn_1;
    for (int i = 0; i < m; ++i)
    {
        if (N > 0) { memcpy_complex_op()(tmpout, tmpin, N); }
        // ModuleBase::GlobalFunc::DCOPY(tmpin, tmpout, N);
        tmpin += LDA;
        tmpout += LDA;
    }

    if (norder == 1) { return; }
    std::complex<REAL>* arraynp1 = polywaveout + 2 * ndmxt;
    std::complex<REAL>* arrayn = polywaveout + ndmxt;

    // 1-st order
    funA(arrayn_1, arrayn, m);

    // more than 1-st orders
    for (int ior = 2; ior < norder; ++ior)
    {
        recurs_complex(funA, arraynp1, arrayn, arrayn_1, N, LDA, m);
        arrayn_1 += ndmxt;
        arrayn += ndmxt;
        arraynp1 += ndmxt;
    }
    return;
}

} // namespace ModuleBase

#include "math_chebyshev_recurrence.h"

namespace ModuleBase
{
template <typename REAL, typename Device>
void Chebyshev<REAL, Device>::tracepolyA_impl(
    std::function<void(std::complex<REAL>* in, std::complex<REAL>* out, const int)> funA,
    std::complex<REAL>* wavein,
    const int N,
    const int LDA,
    const int m, REAL* norms)
{
    std::complex<REAL>* arraynp1 = nullptr;
    std::complex<REAL>* arrayn = nullptr;
    std::complex<REAL>* arrayn_1 = nullptr;
    assert(N >= 0 && LDA >= N);
    int ndmxt = 0;
    if (m == 1)
    {
        ndmxt = N * m;
    }
    else
    {
        ndmxt = LDA * m;
    }

    if (m == 0) { std::fill(polytrace, polytrace + norder, REAL(0)); return; }
    if (norder == 1)
    {
        polytrace[0] = this->ddot_real(wavein, wavein, N, LDA, m);
        if (norms) { record_norms(wavein, N, LDA, m, norms); }
        return;
    }

    resmem_complex_op()(arraynp1, ndmxt);
    resmem_complex_op()(arrayn, ndmxt);
    resmem_complex_op()(arrayn_1, ndmxt);

    memcpy_complex_op()(arrayn_1, wavein, ndmxt);
    // ModuleBase::GlobalFunc::DCOPY(wavein, arrayn_1, ndmxt);

    funA(arrayn_1, arrayn, m);

    if (norms)
    {
        record_norms(arrayn_1, N, LDA, m, norms);
        record_norms(arrayn, N, LDA, m, norms + m);
    }
    polytrace[0] = this->ddot_real(wavein, wavein, N, LDA, m);
    polytrace[1] = this->ddot_real(wavein, arrayn, N, LDA, m);

    // more than 1-st orders
    for (int ior = 2; ior < norder; ++ior)
    {
        recurs_complex(funA, arraynp1, arrayn, arrayn_1, N, LDA, m);
        if (norms) { record_norms(arraynp1, N, LDA, m, norms + ior * m); }
        polytrace[ior] = this->ddot_real(wavein, arraynp1, N, LDA, m);
        std::complex<REAL>* tem = arrayn_1;
        arrayn_1 = arrayn;
        arrayn = arraynp1;
        arraynp1 = tem;
    }

    delmem_complex_op()(arraynp1);
    delmem_complex_op()(arrayn);
    delmem_complex_op()(arrayn_1);
    return;
}

template <typename REAL, typename Device>
bool Chebyshev<REAL, Device>::checkconverge(
    std::function<void(std::complex<REAL>* in, std::complex<REAL>* out, const int)> funA,
    std::complex<REAL>* wavein,
    const int N,
    const int LDA,
    REAL& tmax,
    REAL& tmin,
    REAL stept)
{
    using Complex = std::complex<REAL>;
    bool converge = true;
    Complex* previous = nullptr;
    Complex* current = nullptr;
    Complex* next = nullptr;
    resmem_complex_op()(previous, LDA);
    resmem_complex_op()(current, LDA);
    resmem_complex_op()(next, LDA);
    memcpy_complex_op()(previous, wavein, N);
    const std::function<REAL(const Complex*, const Complex*)> dot =
        [this, N](const Complex* left, const Complex* right) {
#ifdef __MPI
            if (base_device::get_device_type(this->ctx) != base_device::GpuDevice)
            {
                return ModuleBase::GlobalFunc::ddot_real(N, left, right);
            }
#endif
            REAL value = this->ddot_real(left, right, N);
#ifdef __MPI
            Parallel_Reduce::reduce_pool(value);
#endif
            return value;
        };

    const bool auto_trial = tmin == 0 && tmax == 0;
    if (tmin == tmax) { tmax += stept; }
    const REAL norm0 = dot(previous, previous);
    const std::function<void(REAL, bool)> revise = [&](REAL rayleigh, bool choose_min) {
        const REAL energy = rayleigh * (tmax - tmin) / 2 + (tmax + tmin) / 2;
        const bool update_min = energy < tmin || choose_min;
        const bool update_max = energy > tmax;
        if (update_min) { tmin = energy - stept; }
        if (update_max) { tmax = energy + stept; }
        converge = converge && !update_min && !update_max;
    };
    REAL padding = 0;
    const std::function<void(REAL, int)> observe_growth = [&](REAL norm, int order) {
        if (!converge) { return; }
        // Once the old directional proposal is complete, a fixed-scale
        // recurrence can reveal an outlier that its Rayleigh mean misses.
        padding = std::max(padding, growth_padding(norm0, norm, order, (tmax - tmin) / 2, stept));
    };
    if (norm0 > 0)
    {
        funA(previous, current, 1);
        revise(dot(previous, current) / norm0, auto_trial);
        for (int order = 2; order < norder; ++order)
        {
            funA(current, next, 1);
            const REAL norm = dot(current, current);
            if (norm > 0 && std::isfinite(norm))
            {
                const REAL ratio = dot(current, next) / norm;
                if (std::isfinite(ratio)) { revise(ratio, false); }
            }
            // Once a bound changes, the remainder of the old recurrence is
            // only a proposal. Acceptance requires another fixed-scale pass.
            observe_growth(norm, order - 1);
            if (converge && !std::isfinite(norm)) { break; }
            const Complex two = 2.0;
            const Complex minus_one = -1.0;
            container::kernels::blas_scal<Complex, ct_Device>()(N, &two, next, 1);
            container::kernels::blas_axpy<Complex, ct_Device>()(N, &minus_one, previous, 1, next, 1);
            std::swap(previous, current);
            std::swap(current, next);
        }
        if (converge && norder > 1) { observe_growth(dot(current, current), norder - 1); }
        if (converge && padding > 0)
        {
            tmin -= padding;
            tmax += padding;
            converge = false;
        }
    }
    delmem_complex_op()(next);
    delmem_complex_op()(current);
    delmem_complex_op()(previous);
    return converge;
}

// we only have two examples: double and float.
template class Chebyshev<double>;
#ifdef __FLOAT_FFTW
template class Chebyshev<float>;
#endif
#if ((defined __CUDA) || (defined __ROCM))
template class Chebyshev<double, base_device::DEVICE_GPU>;
#ifdef __FLOAT_FFTW
template class Chebyshev<float, base_device::DEVICE_GPU>;
#endif
#endif

} // namespace ModuleBase
