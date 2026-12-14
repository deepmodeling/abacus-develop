#include "psi_base.h"

#include "source_base/parallel_global.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/stru_fac.h"
#include "source_cell/unitcell.h"

#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <vector>
// basic functions support
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
// three global variables definition
#include "source_base/global_variable.h"

#ifdef __MPI
#include "source_base/parallel_reduce.h"
#endif

namespace
{
// Counter-based (hash) random number generation for wavefunction
// initialization: the value of each coefficient is a pure function of
// (random_seed, global k-point index, band, polarization, G-vector integer
// coordinates). The initialized wavefunction is therefore bitwise identical
// for any kpar / processor count, and no communication is needed.

// splitmix64 finalizer (Stafford's variant 13; Steele, Lea & Flood,
// "Fast Splittable Pseudorandom Number Generators", OOPSLA 2014).
// 0x9E3779B97F4A7C15 is the golden-ratio Weyl increment floor(2^64 / phi);
// 0xBF58476D1CE4E5B9 and 0x94D049BB133111EB are the two avalanche
// multipliers selected by Stafford's search for near-perfect bit diffusion.
// Every step is bijective, so distinct keys can never collide.
inline uint64_t pw_init_mix64(uint64_t key)
{
    key += 0x9E3779B97F4A7C15ULL;
    key = (key ^ (key >> 30)) * 0xBF58476D1CE4E5B9ULL;
    key = (key ^ (key >> 27)) * 0x94D049BB133111EBULL;
    return key ^ (key >> 31);
}

// hash-combine all fields with the golden-ratio multiplier
// (boost::hash_combine style); the result is passed through pw_init_mix64
inline uint64_t pw_init_key(const int seed,
                            const int iktot,
                            const int iw,
                            const int ipol,
                            const int ix,
                            const int iy,
                            const int iz)
{
    uint64_t key = static_cast<uint32_t>(seed);
    key = key * 0x9E3779B97F4A7C15ULL + static_cast<uint32_t>(iktot);
    key = key * 0x9E3779B97F4A7C15ULL + static_cast<uint32_t>(iw);
    key = key * 0x9E3779B97F4A7C15ULL + static_cast<uint32_t>(ipol);
    key = key * 0x9E3779B97F4A7C15ULL + static_cast<uint32_t>(ix);
    key = key * 0x9E3779B97F4A7C15ULL + static_cast<uint32_t>(iy);
    key = key * 0x9E3779B97F4A7C15ULL + static_cast<uint32_t>(iz);
    return key;
}

// map the mixed 64-bit key to a uniform deviate in [0, 1) with 53-bit precision
inline double pw_init_uniform01(const uint64_t key)
{
    return static_cast<double>(pw_init_mix64(key) >> 11) * (1.0 / 9007199254740992.0);
}
} // namespace

template <typename T>
void psi_base<T>::initialize(const Structure_Factor* sf,
                             const ModulePW::PW_Basis_K* pw_wfc,
                             const UnitCell* p_ucell,
                             const std::vector<int>& ik2iktot,
                             const int& random_seed,
                             const int& rank,
                             const int& npol,
                             const int& nbands)
{
    this->sf_ = sf;
    this->pw_wfc_ = pw_wfc;
    this->p_ucell_ = p_ucell;
    this->ik2iktot_ = ik2iktot;
    this->random_seed_ = random_seed;
    this->npol_ = npol;
}

template <typename T>
void psi_base<T>::random_t(T* psi, const int iw_start, const int iw_end, const int ik, const int mode)
{
    ModuleBase::timer::start("psi_init", "random_t");
    assert(mode <= 1);
    assert(iw_start >= 0);
    const int ng = this->pw_wfc_->npwk[ik];
    const int npwk_max = this->pw_wfc_->npwk_max;
    const int npol = this->npol_;

    if (this->random_seed_ > 0)
    {
        // Legacy seeded generator (qianrui add 2021-8-13), kept unchanged so
        // that existing calculations with an explicit pw_seed reproduce their
        // previous results bit-by-bit: rank 0 of each pool generates whole
        // sticks serially and distributes them, which is already independent
        // of the processor layout but slow and communication-bound.
#ifdef __MPI
        srand(unsigned(this->random_seed_ + this->ik2iktot_[ik]));
#else
        srand(unsigned(this->random_seed_ + ik));
#endif
        const int nxy = this->pw_wfc_->fftnxy;
        const int nz = this->pw_wfc_->nz;
        const int nstnz = this->pw_wfc_->nst * nz;

        std::vector<Real> stickrr(nz);
        std::vector<Real> stickarg(nz);
        std::vector<Real> tmprr(nstnz);
        std::vector<Real> tmparg(nstnz);

        for (int iw = iw_start; iw < iw_end; iw++)
        {
            // get the starting memory address of iw band
            T* psi_slice = &(psi[iw * npwk_max * npol]);
            for (int ipol = 0; ipol < npol; ++ipol)
            {
                // loop over all fft (x,y), but actually loop over all sticks
                for (int ir = 0; ir < nxy; ir++)
                {
                    // if the stick is not on present processor, then skip
                    if (this->pw_wfc_->fftixy2ip[ir] < 0)
                    {
                        continue;
                    }
                    // otherwise
                    // the following code is very time-consuming, but it can be skipped with pw_seed = 0
                    if (GlobalV::RANK_IN_POOL == 0)
                    {
                        // generate random number for (x,y) and all z, the stick will must
                        // be filled, because length of stick can be no longer than nz
                        // with: rr*exp(i*arg) = rr*cos(arg) + i*rr*sin(arg)
                        for (int iz = 0; iz < nz; iz++)
                        {
                            stickrr[iz] = std::rand() / Real(RAND_MAX);  // amplitude
                            stickarg[iz] = std::rand() / Real(RAND_MAX); // phase
                        }
                    }
#ifdef __MPI // the stick-distribution is not used for non-MPI version
             // then distribute the data to all processors in the pool
                    stick_to_pool(stickrr.data(), ir, tmprr.data());
                    stick_to_pool(stickarg.data(), ir, tmparg.data());
#else
                    // Serial build: there is no pool to distribute to, so copy
                    // the stick directly into the gathered arrays, mirroring the
                    // rank-0 branch of stick_to_pool(). Without this, tmprr/tmparg
                    // stay zero-initialized and the seeded (pw_seed>0) random
                    // wavefunctions become all-zero, which later trips
                    // Gram-Schmidt with "psi_norm <= 0.0".
                    {
                        const int is = this->ixy2is_[ir];
                        const int nz_loc = this->pw_wfc_->nz;
                        for (int iz = 0; iz < nz_loc; ++iz)
                        {
                            tmprr[is * nz_loc + iz] = stickrr[iz];
                            tmparg[is * nz_loc + iz] = stickarg[iz];
                        }
                    }
#endif
                }
                // then for each g-component, initialize the wavefunction value
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
                for (int ig = 0; ig < ng; ig++)
                {
                    // get the correct value of "rr" and "arg" by indexing map "getigl2isz"
                    const int isz = this->pw_wfc_->getigl2isz(ik, ig);
                    const double rr = tmprr[isz];
                    const double arg = ModuleBase::TWO_PI * tmparg[isz];
                    // initialize the wavefunction value with rr * exp(i*arg)
                    psi_slice[ig] = this->template cast_to_T<T>(std::complex<double>(rr * cos(arg), rr * sin(arg)));
                }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
                for (int ig = ng; ig < npwk_max; ++ig)
                {
                    psi_slice[ig] = static_cast<T>(0.0);
                }
                psi_slice += npwk_max; // move to the next polarization
            }
        }
        if (mode == 1)
        {
            for (int iw = iw_start; iw < iw_end; iw++)
            {
                T* psi_slice = &(psi[iw * npwk_max * npol]);
                for (int ipol = 0; ipol < npol; ipol++)
                {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
                    for (int ig = 0; ig < ng; ig++)
                    {
                        const double gk2 = this->pw_wfc_->getgk2(ik, ig);
                        const Real inv_gk2 = 1.0 / (gk2 + 1.0);
                        psi_slice[ig] *= inv_gk2;
                    }
                    psi_slice += npwk_max;
                }
            }
        }
    }
    else
    {
        // Default path (pw_seed = 0). The pre-2026 implementation let every
        // rank fill its own local G-vector slice with an unseeded std::rand()
        // sequence, so the initial wavefunctions - and occasionally even the
        // converged state - depended on the kpar / processor layout. The
        // counter-based hash below makes every coefficient a pure function of
        // (pw_seed, global k-point, band, polarization, G-vector), which is
        // bitwise identical for any layout and needs no communication.
        for (int iw = iw_start; iw < iw_end; iw++)
        {
            // get the starting memory address of iw band
            T* psi_slice = &(psi[iw * npwk_max * npol]);
            for (int ipol = 0; ipol < npol; ++ipol)
            {
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
                for (int ig = 0; ig < ng; ig++)
                {
                    // decode the global integer coordinates (ix, iy, iz) of this
                    // plane wave, mirroring PW_Basis_K::collect_local_pw
                    const int isz = this->pw_wfc_->getigl2isz(ik, ig);
                    int iz = isz % this->pw_wfc_->nz;
                    const int is = isz / this->pw_wfc_->nz;
                    const int ixy = this->pw_wfc_->is2fftixy[is];
                    int ix = ixy / this->pw_wfc_->fftny;
                    int iy = ixy % this->pw_wfc_->fftny;
                    if (ix >= int(this->pw_wfc_->nx / 2) + 1)
                    {
                        ix -= this->pw_wfc_->nx;
                    }
                    if (iy >= int(this->pw_wfc_->ny / 2) + 1)
                    {
                        iy -= this->pw_wfc_->ny;
                    }
                    if (iz >= int(this->pw_wfc_->nz / 2) + 1)
                    {
                        iz -= this->pw_wfc_->nz;
                    }
                    const uint64_t key = pw_init_key(this->random_seed_, this->ik2iktot_[ik], iw, ipol, ix, iy, iz);
                    const double rr = pw_init_uniform01(key); // amplitude
                    // Derive an independent stream for the phase by xor-ing the
                    // key with another splitmix64 Weyl constant, so the phase and
                    // amplitude draws stay decorrelated.
                    const uint64_t phase_key = key ^ 0xA0761D6478BD642FULL;
                    const double arg = ModuleBase::TWO_PI * pw_init_uniform01(phase_key); // phase
                    double factor = 1.0;
                    if (mode == 1)
                    {
                        factor = 1.0 / (this->pw_wfc_->getgk2(ik, ig) + 1.0);
                    }
                    const std::complex<double> coeff(rr * cos(arg) * factor, rr * sin(arg) * factor);
                    psi_slice[ig] = this->template cast_to_T<T>(coeff);
                }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
                for (int ig = ng; ig < npwk_max; ++ig)
                {
                    psi_slice[ig] = static_cast<T>(0.0);
                }
                psi_slice += npwk_max; // move to the next polarization
            }
        }
    }
    ModuleBase::timer::end("psi_init", "random_t");
}

#ifdef __MPI
template <typename T>
void psi_base<T>::stick_to_pool(Real* stick, const int& ir, Real* out) const
{
    ModuleBase::timer::start("psi_init", "stick_to_pool");
    MPI_Status ierror;
    const int is = this->ixy2is_[ir];
    const int ip = this->pw_wfc_->fftixy2ip[ir];
    const int nz = this->pw_wfc_->nz;

    if (ip == 0 && GlobalV::RANK_IN_POOL == 0)
    {
        for (int iz = 0; iz < nz; iz++)
        {
            out[is * nz + iz] = stick[iz];
        }
    }
    else if (ip == GlobalV::RANK_IN_POOL)
    {
        if (std::is_same<Real, double>::value)
        {
            MPI_Recv(stick, nz, MPI_DOUBLE, 0, ir, POOL_WORLD, &ierror);
        }
        else if (std::is_same<Real, float>::value)
        {
            MPI_Recv(stick, nz, MPI_FLOAT, 0, ir, POOL_WORLD, &ierror);
        }
        else
        {
            ModuleBase::WARNING_QUIT("psi_base", "stick_to_pool: Real type not supported");
        }
        for (int iz = 0; iz < nz; iz++)
        {
            out[is * nz + iz] = stick[iz];
        }
    }
    else if (GlobalV::RANK_IN_POOL == 0)
    {
        if (std::is_same<Real, double>::value)
        {
            MPI_Send(stick, nz, MPI_DOUBLE, ip, ir, POOL_WORLD);
        }
        else if (std::is_same<Real, float>::value)
        {
            MPI_Send(stick, nz, MPI_FLOAT, ip, ir, POOL_WORLD);
        }
        else
        {
            ModuleBase::WARNING_QUIT("psi_base", "stick_to_pool: Real type not supported");
        }
    }

    ModuleBase::timer::end("psi_init", "stick_to_pool");
    return;
}
#endif

// explicit instantiation
template class psi_base<std::complex<double>>;
template class psi_base<std::complex<float>>;
// gamma point calculation
template class psi_base<double>;
template class psi_base<float>;
