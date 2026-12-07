#include "psi_base.h"

#include "source_basis/module_pw/pw_basis_k.h"
#include "source_cell/stru_fac.h"
#include "source_cell/unitcell.h"

#include <cassert>
#include <cmath>
#include <cstdint>
#include <vector>
// basic functions support
#include "source_base/timer.h"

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
    ModuleBase::timer::end("psi_init", "random_t");
}

// explicit instantiation
template class psi_base<std::complex<double>>;
template class psi_base<std::complex<float>>;
// gamma point calculation
template class psi_base<double>;
template class psi_base<float>;
