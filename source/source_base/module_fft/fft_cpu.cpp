#include "fft_cpu.h"
#include "fftw3.h"
namespace ModuleBase
{

#if defined(_OPENMP) && !defined(__MKL) && !defined(__KML) && !defined(__SW)
namespace
{
// FFTW 3.3.8 has no getter for the process-wide planner thread budget.
int fftw_thread_budget = 1;

// The FFT_CPU timing sweep favored serial plans in this range for complex
// transforms with wide teams. Short real transforms showed mixed results.
constexpr int small_fft_max_points = 6144;
constexpr int small_fft_max_axis = 22;
constexpr int wide_fft_thread_budget = 16;
} // namespace
#endif

#ifdef _OPENMP
void initialize_fft_cpu_threads(int thread_count)
{
    fftw_init_threads();
    fftw_plan_with_nthreads(thread_count);
#if !defined(__MKL) && !defined(__KML) && !defined(__SW)
    fftw_thread_budget = thread_count;
#endif
}

void finalize_fft_cpu_threads()
{
    fftw_cleanup_threads();
#if !defined(__MKL) && !defined(__KML) && !defined(__SW)
    fftw_thread_budget = 1;
#endif
}
#endif

template <typename FPTYPE>
void FFT_CPU<FPTYPE>::initfft(int nx_in, 
                              int ny_in, 
                              int nz_in, 
                              int lixy_in, 
                              int rixy_in, 
                              int ns_in, 
                              int nplane_in, 
                              int nproc_in, 
                              bool gamma_only_in, 
                              bool xprime_in)
{
    this->gamma_only = gamma_only_in;
    this->xprime = xprime_in;
    this->fftnx = this->nx = nx_in;
    this->fftny = this->ny = ny_in;
    if (this->gamma_only)
    {
        if (xprime) {
            this->fftnx = int(this->nx / 2) + 1;
        } else {
            this->fftny = int(this->ny / 2) + 1;
        }
    }
    this->nz = nz_in;
    this->ns = ns_in;
    this->lixy = lixy_in;
    this->rixy = rixy_in;
    this->nplane = nplane_in;
    this->nproc = nproc_in;
    this->nxy = this->nx * this->ny;
    this->fftnxy = this->fftnx * this->fftny;
    const int nrxx = this->nxy * this->nplane;
    const int nsz = this->nz * this->ns;
    this->maxgrids = (nsz > nrxx) ? nsz : nrxx;
}
template <>
void FFT_CPU<double>::setupFFT()
{
    
    unsigned int flag = FFTW_ESTIMATE;
    switch (this->fft_mode)
    {
    case 0:
        flag = FFTW_ESTIMATE;
        break;
    case 1:
        flag = FFTW_MEASURE;
        break;
    case 2:
        flag = FFTW_PATIENT;
        break;
    case 3:
        flag = FFTW_EXHAUSTIVE;
        break;
    default:
        break;
    }
    z_auxg = (std::complex<double>*)fftw_malloc(sizeof(fftw_complex) * this->maxgrids);
    z_auxr = (std::complex<double>*)fftw_malloc(sizeof(fftw_complex) * this->maxgrids);
    d_rspace = (double*)z_auxg;
#if defined(_OPENMP) && !defined(__MKL) && !defined(__KML) && !defined(__SW)
    // The planner calls in this function use a process-wide budget and run
    // on the serial setup path. Restore the application budget for other plans.
    const bool use_serial_plans = flag == FFTW_ESTIMATE && !this->gamma_only &&
                                  fftw_thread_budget >= wide_fft_thread_budget &&
                                  this->maxgrids <= small_fft_max_points && this->nx <= small_fft_max_axis &&
                                  this->ny <= small_fft_max_axis && this->nz <= small_fft_max_axis;
    if (use_serial_plans)
    {
        fftw_plan_with_nthreads(1);
    }
#endif
    this->planzfor = fftw_plan_many_dft(1, 
                                        &this->nz, 
                                        this->ns, 
                                        (fftw_complex*)z_auxg, 
                                        &this->nz, 
                                        1, 
                                        this->nz,
                                        (fftw_complex*)z_auxg, 
                                        &this->nz, 
                                        1, 
                                        this->nz, 
                                        FFTW_FORWARD, 
                                        flag);

    this->planzbac = fftw_plan_many_dft(1, 
                                        &this->nz, 
                                        this->ns, 
                                        (fftw_complex*)z_auxg, 
                                        &this->nz, 
                                        1, 
                                        this->nz,
                                        (fftw_complex*)z_auxg, 
                                        &this->nz, 
                                        1, 
                                        this->nz, 
                                        FFTW_BACKWARD, 
                                        flag);

    //---------------------------------------------------------
    //                              2 D - XY
    //---------------------------------------------------------
    // 1D+1D is much faster than 2D FFT!
    // in-place fft is better for c2c and out-of-place fft is better for c2r
    int* embed = nullptr;
    int npy = this->nplane * this->ny;
    if (this->xprime)
    {
        this->planyfor = fftw_plan_many_dft(1, 
                                            &this->ny, 
                                            this->nplane, 
                                            (fftw_complex*)z_auxr, 
                                            embed,
                                            this->nplane, 
                                            1,
                                            (fftw_complex*)z_auxr, 
                                            embed,
                                            this->nplane, 
                                            1, 
                                            FFTW_FORWARD, 
                                            flag);
        this->planybac = fftw_plan_many_dft(1, 
                                            &this->ny, 
                                            this->nplane, 
                                            (fftw_complex*)z_auxr, 
                                            embed,
                                            this->nplane, 
                                            1,
                                            (fftw_complex*)z_auxr, 
                                            embed,
                                            this->nplane, 
                                            1, 
                                            FFTW_BACKWARD, 
                                            flag);
        if (this->gamma_only)
        {
            this->planxr2c = fftw_plan_many_dft_r2c(1,  
                                                    &this->nx, 
                                                    npy, 
                                                    d_rspace, 
                                                    embed, 
                                                    npy, 
                                                    1, 
                                                    (fftw_complex*)z_auxr,
                                                    embed, 
                                                    npy, 
                                                    1, 
                                                    flag);
            this->planxc2r = fftw_plan_many_dft_c2r(1, 
                                                    &this->nx, 
                                                    npy, 
                                                    (fftw_complex*)z_auxr, 
                                                    embed, 
                                                    npy, 
                                                    1, 
                                                    d_rspace,
                                                    embed, 
                                                    npy, 
                                                    1, 
                                                    flag);
        }
        else
        {
            this->planxfor1 = fftw_plan_many_dft(1, 
                                                 &this->nx, 
                                                 npy, 
                                                 (fftw_complex*)z_auxr, 
                                                 embed, 
                                                 npy, 
                                                 1,
                                                 (fftw_complex*)z_auxr, 
                                                 embed, 
                                                 npy, 
                                                 1, 
                                                 FFTW_FORWARD, 
                                                 flag);
            this->planxbac1 = fftw_plan_many_dft(1, 
                                                 &this->nx, 
                                                 npy, 
                                                 (fftw_complex*)z_auxr, 
                                                 embed, 
                                                 npy, 
                                                 1,
                                                (fftw_complex*)z_auxr, 
                                                embed, 
                                                npy, 
                                                1, 
                                                FFTW_BACKWARD, 
                                                flag);
        }
    }
    else
    {
        this->planxfor1 = fftw_plan_many_dft(1, 
                                             &this->nx, 
                                             this->nplane * (this->lixy + 1), 
                                             (fftw_complex*)z_auxr, 
                                             embed, 
                                             npy,
                                             1, 
                                             (fftw_complex*)z_auxr, 
                                             embed, 
                                             npy, 
                                             1, 
                                             FFTW_FORWARD, 
                                             flag);
        this->planxbac1 = fftw_plan_many_dft(1, 
                                            &this->nx, 
                                            this->nplane * (this->lixy + 1), 
                                            (fftw_complex*)z_auxr, 
                                            embed, 
                                            npy,
                                            1, 
                                            (fftw_complex*)z_auxr, 
                                            embed, 
                                            npy, 
                                            1, 
                                            FFTW_BACKWARD, 
                                            flag);
        if (this->gamma_only)
        {
            this->planyr2c = fftw_plan_many_dft_r2c(1, 
                                                    &this->ny, 
                                                    this->nplane,
                                                    d_rspace, 
                                                    embed, 
                                                    this->nplane, 
                                                    1,
                                                    (fftw_complex*)z_auxr, 
                                                    embed, 
                                                    this->nplane, 
                                                    1, 
                                                    flag);
            this->planyc2r = fftw_plan_many_dft_c2r(1, 
                                                    &this->ny, 
                                                    this->nplane, 
                                                    (fftw_complex*)z_auxr, 
                                                    embed,
                                                    this->nplane, 
                                                    1, 
                                                    d_rspace, 
                                                    embed, 
                                                    this->nplane, 
                                                    1, 
                                                    flag);
        }
        else
        {
            this->planxfor2 = fftw_plan_many_dft(1, 
                                                &this->nx, 
                                                this->nplane * (this->ny - this->rixy), 
                                                (fftw_complex*)z_auxr, 
                                                embed,
                                                npy, 
                                                1, (fftw_complex*)z_auxr, 
                                                embed, 
                                                npy, 
                                                1, 
                                                FFTW_FORWARD, 
                                                flag);
            this->planxbac2 = fftw_plan_many_dft(1, 
                                                 &this->nx, 
                                                 this->nplane * (this->ny - this->rixy), 
                                                 (fftw_complex*)z_auxr, 
                                                 embed,
                                                 npy, 
                                                 1, 
                                                 (fftw_complex*)z_auxr, 
                                                 embed, 
                                                 npy, 
                                                 1, 
                                                 FFTW_BACKWARD, 
                                                 flag);
            this->planyfor = fftw_plan_many_dft(1, 
                                                &this->ny, 
                                                this->nplane, 
                                                (fftw_complex*)z_auxr, 
                                                embed, 
                                                this->nplane,
                                                1, 
                                                (fftw_complex*)z_auxr, 
                                                embed, 
                                                this->nplane, 
                                                1, 
                                                FFTW_FORWARD, 
                                                flag);
            this->planybac = fftw_plan_many_dft(1, 
                                                &this->ny, 
                                                this->nplane, 
                                                (fftw_complex*)z_auxr, 
                                                embed, 
                                                this->nplane,
                                                1, 
                                                (fftw_complex*)z_auxr, 
                                                embed, 
                                                this->nplane, 
                                                1, 
                                                FFTW_BACKWARD, 
                                                flag);
        }
    }
#if defined(_OPENMP) && !defined(__MKL) && !defined(__KML) && !defined(__SW)
    if (use_serial_plans)
    {
        fftw_plan_with_nthreads(fftw_thread_budget);
    }
#endif
    return;
}

template <>
void FFT_CPU<double>::clearfft(fftw_plan& plan)
{
    if (plan)
    {
        fftw_destroy_plan(plan);
        plan = nullptr;
    }
}

template <>
void FFT_CPU<double>::cleanFFT()
{
    clearfft(planzfor);
    clearfft(planzbac);
    clearfft(planxfor1);
    clearfft(planxbac1);
    clearfft(planxfor2);
    clearfft(planxbac2);
    clearfft(planyfor);
    clearfft(planybac);
    clearfft(planxr2c);
    clearfft(planxc2r);
    clearfft(planyr2c);
    clearfft(planyc2r);
}

template <>
void FFT_CPU<double>::clear()
{
    this->cleanFFT();
    if (z_auxg != nullptr)
    {
        fftw_free(z_auxg);
        z_auxg = nullptr;
    }
    if (z_auxr != nullptr)
    {
        fftw_free(z_auxr);
        z_auxr = nullptr;
    }
    d_rspace = nullptr;
}

template <>
void FFT_CPU<double>::fftxyfor(std::complex<double>* in, std::complex<double>* out) const
{
    const int npy_ = this->nplane * this->ny;
    const int nx_ = this->nx;
    const int lixy_ = this->lixy;
    const int rixy_ = this->rixy;
    const int nplane_ = this->nplane;
    const fftw_plan planyfor_ = this->planyfor;
    const fftw_plan planxfor1_ = this->planxfor1;
    const fftw_plan planxfor2_ = this->planxfor2;
    if (this->xprime)
    {
        
        fftw_execute_dft(planxfor1_, (fftw_complex*)in, (fftw_complex*)out);
#if defined(_OPENMP) && !defined(__KML)
        #pragma omp parallel for
#endif
        for (int i = 0; i < lixy_ + 1; ++i)
        {
            fftw_execute_dft(planyfor_, (fftw_complex*)&in[i * npy_], (fftw_complex*)&out[i * npy_]);
        }
#if defined(_OPENMP) && !defined(__KML)
        #pragma omp parallel for
#endif
        for (int i = rixy_; i < nx_; ++i)
        {
            fftw_execute_dft(planyfor_, (fftw_complex*)&in[i * npy_], (fftw_complex*)&out[i * npy_]);
        }
    }
    else
    {
#if defined(_OPENMP) && !defined(__KML)
        #pragma omp parallel for
#endif
        for (int i = 0; i < nx_; ++i)
        {
            fftw_execute_dft(planyfor_, (fftw_complex*)&in[i * npy_], (fftw_complex*)&out[i * npy_]);
        }
        fftw_execute_dft(planxfor1_, (fftw_complex*)in, (fftw_complex*)out);
        fftw_execute_dft(planxfor2_, (fftw_complex*)&in[rixy_ * nplane_], (fftw_complex*)&out[rixy_ * nplane_]);
    }
}

template <>
void FFT_CPU<double>::fftxybac(std::complex<double>* in,std::complex<double>* out) const
{
    const int npy_ = this->nplane * this->ny;
    const int nx_ = this->nx;
    const int lixy_ = this->lixy;
    const int rixy_ = this->rixy;
    const int nplane_ = this->nplane;
    const fftw_plan planybac_ = this->planybac;
    const fftw_plan planxbac1_ = this->planxbac1;
    const fftw_plan planxbac2_ = this->planxbac2;
    if (this->xprime)
    {
#if defined(_OPENMP) && !defined(__KML)
        #pragma omp parallel for
#endif
        for (int i = 0; i < lixy_ + 1; ++i)
        {
            fftw_execute_dft(planybac_, (fftw_complex*)&in[i * npy_], (fftw_complex*)&out[i * npy_]);
        }
#if defined(_OPENMP) && !defined(__KML)
        #pragma omp parallel for
#endif
        for (int i = rixy_; i < nx_; ++i)
        {
            fftw_execute_dft(planybac_, (fftw_complex*)&in[i * npy_], (fftw_complex*)&out[i * npy_]);
        }
        fftw_execute_dft(planxbac1_, (fftw_complex*)in, (fftw_complex*)out);
    }
    else
    {
        fftw_execute_dft(planxbac1_, (fftw_complex*)in, (fftw_complex*)out);
        fftw_execute_dft(planxbac2_, (fftw_complex*)&in[rixy_ * nplane_], (fftw_complex*)&out[rixy_ * nplane_]);
#if defined(_OPENMP) && !defined(__KML)
        #pragma omp parallel for
#endif
        for (int i = 0; i < nx_; ++i)
        {
            fftw_execute_dft(planybac_, (fftw_complex*)&in[i * npy_], (fftw_complex*)&out[i * npy_]);
        }
    }
}

template <>
void FFT_CPU<double>::fftzfor(std::complex<double>* in, std::complex<double>* out) const
{
    fftw_execute_dft(this->planzfor, (fftw_complex*)in, (fftw_complex*)out);
}

template <>
void FFT_CPU<double>::fftzbac(std::complex<double>* in, std::complex<double>* out) const
{
    fftw_execute_dft(this->planzbac, (fftw_complex*)in, (fftw_complex*)out);
}

template <>
void FFT_CPU<double>::fftxyr2c(double* in, std::complex<double>* out) const
{
    const int npy_ = this->nplane * this->ny;
    const int nx_ = this->nx;
    const int lixy_ = this->lixy;
    const fftw_plan planxr2c_ = this->planxr2c;
    const fftw_plan planyfor_ = this->planyfor;
    const fftw_plan planyr2c_ = this->planyr2c;
    const fftw_plan planxfor1_ = this->planxfor1;
    if (this->xprime)
    {
        fftw_execute_dft_r2c(planxr2c_, in, (fftw_complex*)out);
#if defined(_OPENMP) && !defined(__KML)
        #pragma omp parallel for
#endif
        for (int i = 0; i < lixy_ + 1; ++i)
        {
            fftw_execute_dft(planyfor_, (fftw_complex*)&out[i * npy_], (fftw_complex*)&out[i * npy_]);
        }
    }
    else
    {
#if defined(_OPENMP) && !defined(__KML)
        #pragma omp parallel for
#endif
        for (int i = 0; i < nx_; ++i)
        {
            fftw_execute_dft_r2c(planyr2c_, &in[i * npy_], (fftw_complex*)&out[i * npy_]);
        }
        fftw_execute_dft(planxfor1_, (fftw_complex*)out, (fftw_complex*)out);
    }
}

template <>
void FFT_CPU<double>::fftxyc2r(std::complex<double> *in,double *out) const
{
    const int npy_ = this->nplane * this->ny;
    const int nx_ = this->nx;
    const int lixy_ = this->lixy;
    const fftw_plan planybac_ = this->planybac;
    const fftw_plan planxc2r_ = this->planxc2r;
    const fftw_plan planxbac1_ = this->planxbac1;
    const fftw_plan planyc2r_ = this->planyc2r;
    if (this->xprime)
    {
#if defined(_OPENMP) && !defined(__KML)
        #pragma omp parallel for
#endif
        for (int i = 0; i < lixy_ + 1; ++i)
        {
            fftw_execute_dft(planybac_, (fftw_complex*)&in[i * npy_], (fftw_complex*)&in[i * npy_]);
        }
        fftw_execute_dft_c2r(planxc2r_, (fftw_complex*)in, out);
    }
    else
    {
        fftw_execute_dft(planxbac1_, (fftw_complex*)in, (fftw_complex*)in);
#if defined(_OPENMP) && !defined(__KML)
        #pragma omp parallel for
#endif
        for (int i = 0; i < nx_; ++i)
        {
            fftw_execute_dft_c2r(planyc2r_, (fftw_complex*)&in[i * npy_], &out[i * npy_]);
        }
    }
}

template <> double* 
FFT_CPU<double>::get_rspace_data() const {return d_rspace;}
template <> std::complex<double>* 
FFT_CPU<double>::get_auxr_data()   const {return z_auxr;}
template <> std::complex<double>* 
FFT_CPU<double>::get_auxg_data()   const {return z_auxg;}

template FFT_CPU<float>::FFT_CPU();
template FFT_CPU<float>::~FFT_CPU();
template FFT_CPU<double>::FFT_CPU();
template FFT_CPU<double>::~FFT_CPU();
}
