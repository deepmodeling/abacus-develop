#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include "source_base/tool_quit.h"
#include "sto_spectral_bounds.h"
#include "sto_tool.h"

#include "source_base/math_chebyshev.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_device.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_io/module_parameter/parameter.h"
#ifdef __MPI
#include "mpi.h"
#endif
#include <vector>

template <typename FPTYPE, typename Device>
void check_che_op<FPTYPE, Device>::operator()(const int& nche_in,
                                              const double& try_emin,
                                              const double& try_emax,
                                              K_Vectors* p_kv,
                                              Stochastic_WF<std::complex<FPTYPE>, Device>* p_stowf,
                                              StoHamiltPW<std::complex<FPTYPE>, Device>* p_hamilt_sto,
                                              std::ostream& log)
{
    // The Chebyshev expansions below are only valid inside the spectral interval
    // of H.  Estimate the interval with a Lanczos iteration, which converges to
    // the *extreme* eigenvalues: the Rayleigh quotient of a random vector - what
    // this function used to do - concentrates at Tr(H)/N, i.e. in the middle of
    // the spectrum, and therefore cannot see the ends at all.
    const int nk = p_kv->get_nks();
    const int nsteps = 40;      // Lanczos steps; the residual is reported below
    const double tol = 1.0e-4;  // convergence target for the extreme Ritz values [Ry]
    const double margin = 1.0e-2;
    const int pool_rank = p_hamilt_sto->pool_rank();

    double emin_est = 0.0;
    double emax_est = 0.0;
    double inherited_lo = *p_hamilt_sto->emin;
    double inherited_hi = *p_hamilt_sto->emax;
    if (try_emin != 0.0) { inherited_lo = std::min(inherited_lo, try_emin); }
    if (try_emax != 0.0) { inherited_hi = std::max(inherited_hi, try_emax); }
    const bool have_range = std::isfinite(inherited_lo) && std::isfinite(inherited_hi)
                            && inherited_hi > inherited_lo;
    if (have_range)
    {
        // Start from the SCF interval, then validate at the postprocessing order
        // using a dense independent probe as well as the selected orbitals.
        *p_hamilt_sto->emin = inherited_lo;
        *p_hamilt_sto->emax = inherited_hi;
        log << " DOS: Chebyshev interval inherited from SCF [" << inherited_lo << ", " << inherited_hi
                             << "] Ry" << std::endl;
    }
    else if (std::is_same<FPTYPE, double>::value)
    {
        bool first = true;
        std::vector<double> min_changes;
        for (int ik = 0; ik < nk; ++ik)
        {
            p_hamilt_sto->updateHk(ik);
            const int npw = p_kv->ngk[ik];
            std::function<void(std::complex<FPTYPE>*, std::complex<FPTYPE>*, int)> apply_H = std::bind(&StoHamiltPW<std::complex<FPTYPE>, Device>::hPsi,
                                     p_hamilt_sto,
                                     std::placeholders::_1,
                                     std::placeholders::_2,
                                     std::placeholders::_3);
            const std::function<void(std::complex<double>*, std::complex<double>*, const int)> fun
                = [&apply_H](std::complex<double>* in, std::complex<double>* out, const int n) {
                      apply_H(reinterpret_cast<std::complex<FPTYPE>*>(in), reinterpret_cast<std::complex<FPTYPE>*>(out), n);
                  };
            // Estimate both endpoints; the nonlocal operator can shift either one.
            const unsigned probe_seed = static_cast<unsigned>(ik);
            const ModuleIO::RangeBounds b
                // The operator works with a leading dimension of npwk_max, so the
                // Lanczos vectors must have that length (zeros in the padding).  Using
                // npw here made hPsi write past the buffer and hung multi-rank runs.
                = ModuleIO::lanczos_spectral_bounds<Device>(fun, p_stowf->npwx, nsteps, tol, margin, pool_rank, probe_seed, false, true, nullptr, npw);
            if (!std::isfinite(b.emin) || !std::isfinite(b.emax) || b.emax <= b.emin)
            {
                continue;
            }
            emin_est = first ? b.emin : std::min(emin_est, b.emin);
            emax_est = first ? b.emax : std::max(emax_est, b.emax);
            min_changes.push_back(b.emin_change);
            first = false;
        }
        if (!first)
        {
            // The user may have supplied bounds; the interval still has to contain
            // the spectrum, so keep whichever end is wider.
            if (try_emin != 0.0)
            {
                emin_est = std::min(emin_est, try_emin);
            }
            if (try_emax != 0.0)
            {
                emax_est = std::max(emax_est, try_emax);
            }
            *p_hamilt_sto->emin = emin_est;
            *p_hamilt_sto->emax = emax_est;

            const double worst = *std::max_element(min_changes.begin(), min_changes.end());
            log << " SDFT: spectral interval [" << *p_hamilt_sto->emin << ", " << *p_hamilt_sto->emax
                                 << "] Ry (Lanczos residual " << worst << " Ry)" << std::endl;
        }
    }
    else
    {
        // The float compatibility path uses the operator bracket, without a
        // sign assumption about the lower endpoint or a cutoff-only upper bound.
        bool first = true;
        for (int ik = 0; ik < nk; ++ik)
        {
            p_hamilt_sto->updateHk(ik);
            const ModuleIO::NonlocalBounds bracket = p_hamilt_sto->spectral_bounds(ik);
            if (!bracket.ok) { ModuleBase::WARNING_QUIT("check_che_op", "Spectral bracket unavailable"); }
            *p_hamilt_sto->emin = first ? bracket.lo : std::min<double>(*p_hamilt_sto->emin, bracket.lo);
            *p_hamilt_sto->emax = first ? bracket.hi : std::max<double>(*p_hamilt_sto->emax, bracket.hi);
            first = false;
        }
    }

    // The SCF order can be much smaller than the DOS/KG order. Validate against
    // the actual order here, retaining the SCF interval as the starting point.
    const int certificate_order = std::max(nche_in, 2);
    for (int ik = 0; ik < nk; ++ik)
    {
        p_hamilt_sto->updateHk(ik);
        const int npw = p_kv->ngk[ik];
        const int lda = p_stowf->npwx;
        std::function<void(std::complex<double>*, std::complex<double>*, int)> apply_H = [p_hamilt_sto](std::complex<double>* in, std::complex<double>* out, const int bands) {
            p_hamilt_sto->hPsi(reinterpret_cast<std::complex<FPTYPE>*>(in),
                              reinterpret_cast<std::complex<FPTYPE>*>(out), bands);
        };
        if (!std::is_same<FPTYPE, double>::value) { continue; }
        for (int round = 0; round < 3; ++round)
        {
            const unsigned probe_seed = static_cast<unsigned>(ik);
            double growth = ModuleIO::random_chebyshev_growth_check<Device>(
                apply_H, lda, npw, certificate_order, *p_hamilt_sto->emin, *p_hamilt_sto->emax,
                pool_rank, probe_seed);
            if (!std::isfinite(growth)) { growth = std::numeric_limits<double>::infinity(); }
            const int probes = std::min(p_stowf->nchip[ik], 2);
            auto* orbitals = p_stowf->chiortho != nullptr ? p_stowf->chiortho : p_stowf->chi0;
            if (probes > 0) { orbitals->fix_k(ik); }
            for (int ichi = 0; ichi < probes; ++ichi)
            {
                const auto* start = reinterpret_cast<const std::complex<double>*>(&(*orbitals)(ik, ichi, 0));
                const double g = ModuleIO::chebyshev_growth_check<Device>(
                    apply_H, lda, certificate_order, *p_hamilt_sto->emin, *p_hamilt_sto->emax, start, npw);
                growth = std::isfinite(g) ? std::max(growth, g) : std::numeric_limits<double>::infinity();
            }
            if (growth <= 1.5) { break; }
            if (round == 2 || !std::isfinite(growth))
            {
                const ModuleIO::NonlocalBounds bracket = p_hamilt_sto->spectral_bounds(ik);
                if (!bracket.ok)
                {
                    ModuleBase::WARNING_QUIT("check_che_op", "Spectral bracket unavailable");
                }
                *p_hamilt_sto->emin = std::min<double>(*p_hamilt_sto->emin, bracket.lo);
                *p_hamilt_sto->emax = std::max<double>(*p_hamilt_sto->emax, bracket.hi);
                break;
            }
            double dimension = npw;
            Parallel_Reduce::reduce_pool(dimension);
            const double amplitude = growth * std::sqrt(std::max(dimension, 1.0));
            const double factor = std::cosh(std::acosh(amplitude) / certificate_order);
            const double center = 0.5 * (*p_hamilt_sto->emin + *p_hamilt_sto->emax);
            const double half = 0.5 * (*p_hamilt_sto->emax - *p_hamilt_sto->emin);
            *p_hamilt_sto->emin = center - factor * half;
            *p_hamilt_sto->emax = center + factor * half;
        }
    }

#ifdef __MPI
    Parallel_Reduce::reduce_max(*p_hamilt_sto->emax);
    Parallel_Reduce::reduce_min(*p_hamilt_sto->emin);
#endif
}

template <typename FPTYPE, typename Device>
psi::Psi<std::complex<FPTYPE>, Device>* gatherchi_op<FPTYPE, Device>::operator()(
    psi::Psi<std::complex<FPTYPE>, Device>& chi,
    psi::Psi<std::complex<FPTYPE>, Device>& chi_all,
    const int& npwx,
    int* nrecv_sto,
    int* displs_sto,
    const int perbands_sto)
{
    psi::Psi<std::complex<FPTYPE>, Device>* p_chi;
    p_chi = &chi;
#ifdef __MPI
    if (PARAM.inp.bndpar > 1)
    {
        p_chi = &chi_all;
        ModuleBase::timer::start("sKG", "bands_gather");
        Parallel_Common::gatherv_dev<std::complex<FPTYPE>, Device>(chi.get_pointer(),
                                                                   perbands_sto * npwx,
                                                                   chi_all.get_pointer(),
                                                                   nrecv_sto,
                                                                   displs_sto,
                                                                   BP_WORLD);
        ModuleBase::timer::end("sKG", "bands_gather");
    }
#endif
    return p_chi;
}

template struct check_che_op<double, base_device::DEVICE_CPU>;
#ifdef __FLOAT_FFTW
template struct check_che_op<float, base_device::DEVICE_CPU>;
#endif
template struct gatherchi_op<double, base_device::DEVICE_CPU>;
template struct gatherchi_op<float, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template struct check_che_op<double, base_device::DEVICE_GPU>;
#ifdef __FLOAT_FFTW
template struct check_che_op<float, base_device::DEVICE_GPU>;
#endif
template struct gatherchi_op<double, base_device::DEVICE_GPU>;
template struct gatherchi_op<float, base_device::DEVICE_GPU>;
#endif