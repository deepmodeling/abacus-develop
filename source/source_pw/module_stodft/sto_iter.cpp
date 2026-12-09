#include "sto_iter.h"
#include <functional>
#include "sto_math.h"

#include "sto_spectral_bounds.h"

#include "source_base/kernels/math_kernel_op.h"
#include "source_base/para_gemm.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_estate/kernels/elecstate_op.h"
#include "source_estate/module_charge/chg_parallel.h"
#include "source_estate/occupy.h"
#include "source_hsolver/para_lin_tf.h"
#include "source_io/module_parameter/parameter.h"

template <typename T, typename Device>
Stochastic_Iter<T, Device>::Stochastic_Iter()
{
    change = false;
    mu0 = 0;
    method = 2;
}

template <typename T, typename Device>
Stochastic_Iter<T, Device>::~Stochastic_Iter()
{
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::dot(const int& n, const Real* x, const int& incx, const Real* y, const int& incy, Real& result)
{
    result = stochastic_dot<Real, Device>(n, x, incx, y, incy);
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::init(K_Vectors* pkv_in,
                                      ModulePW::PW_Basis_K* wfc_basis,
                                      Stochastic_WF<T, Device>& stowf,
                                      StoChe<Real, Device>& stoche,
                                      StoHamiltPW<T, Device>* p_hamilt_sto)
{
    p_che = stoche.p_che.get();
    spolyv = stoche.spolyv.get();
    spolyv_cpu = stoche.spolyv_cpu.data();
    nchip = stowf.nchip;
    targetne = PARAM.inp.nelec;
    this->pkv = pkv_in;
    this->method = stoche.method_sto;
    this->p_hamilt_sto = p_hamilt_sto;
    this->stofunc.set_E_range(&stoche.emin_sto, &stoche.emax_sto);
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::orthog(const int& ik, psi::Psi<T, Device>& psi, Stochastic_WF<T, Device>& stowf)
{
    ModuleBase::TITLE("Stochastic_Iter", "orthog");
    ModuleBase::timer::start("Stochastic_Iter", "orthog");
    int nbands_l = psi.get_nbands();
    const int nbands = PARAM.inp.nbands;
    // orthogonal part
    if (nbands > 0)
    {
        const int nchipk = stowf.nchip[ik];
        const int npw = psi.get_current_ngk();
        const int npwx = psi.get_nbasis();
        stowf.chi0->fix_k(ik);
        stowf.chiortho->fix_k(ik);
        T *wfgin = stowf.chi0->get_pointer(), *wfgout = stowf.chiortho->get_pointer();
        cpymem_complex_op()(wfgout, wfgin, npwx * nchipk);

        // orthogonal part
        T* sum = nullptr;
        resmem_complex_op()(sum, nbands * nchipk);

        if(PARAM.globalv.all_ks_run)
        {
            // sum(b<NBANDS, a<nchi) = < psi_b | chi_a >
            ModuleBase::PGemmCN<T, Device> pmmcn;
#ifdef __MPI
            pmmcn.set_dimension(BP_WORLD, POOL_WORLD, nbands_l, npwx, nchipk, npwx, npw, nbands, 2);
#else
            pmmcn.set_dimension(nbands_l, npwx, nchipk, npwx, npw, nbands, 2);
#endif
            pmmcn.multiply(1.0, &psi(ik, 0, 0), wfgout, 0.0, sum);

            // psi -= psi * sum
            hsolver::PLinearTransform<T, Device> pltrans;
#ifdef __MPI
            pltrans.set_dimension(npw, nbands_l, nchipk, npwx, BP_WORLD, true);
#else
            pltrans.set_dimension(npw, nbands_l, nchipk, npwx, true);
#endif
            pltrans.act(-1.0, &psi(ik, 0, 0), sum, 1.0, wfgout);
        }
        else
        {
            // sum(b<NBANDS, a<nchi) = < psi_b | chi_a >
            ModuleBase::gemm_op<T, Device>()('C',
                                             'N',
                                             nbands,
                                             nchipk,
                                             npw,
                                             &ModuleBase::ONE,
                                             &psi(ik, 0, 0),
                                             npwx,
                                             wfgout,
                                             npwx,
                                             &ModuleBase::ZERO,
                                             sum,
                                             nbands);
            Parallel_Reduce::reduce_pool(sum, nbands * nchipk);

            // psi -= psi * sum
            ModuleBase::gemm_op<T, Device>()('N',
                                             'N',
                                             npw,
                                             nchipk,
                                             nbands,
                                             &ModuleBase::NEG_ONE,
                                             &psi(ik, 0, 0),
                                             npwx,
                                             sum,
                                             nbands,
                                             &ModuleBase::ONE,
                                             wfgout,
                                             npwx);
        }

        delmem_complex_op()(sum);
    }
    ModuleBase::timer::end("Stochastic_Iter", "orthog");
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::checkemm(const int& ik,
                                          const int istep,
                                          const int iter,
                                          Stochastic_WF<T, Device>& stowf,
                                          const double smearing_sigma, std::ostream& log)
{
    ModuleBase::TITLE("Stochastic_Iter", "checkemm");
    ModuleBase::timer::start("Stochastic_Iter", "checkemm");
    // iter = 1,2,...   istep = 0,1,2,...
    const int npw = stowf.ngk[ik];
    const int nks = stowf.nks;
    const int norder = p_che->norder;
    const unsigned probe_seed = 131u * static_cast<unsigned>(ik) + 7919u * static_cast<unsigned>(iter)
                                + 104729u * static_cast<unsigned>(istep);
    const int pool_rank = p_hamilt_sto->pool_rank();
    const int pool_size = p_hamilt_sto->pool_size();
    // Estimate once; subsequent density passes validate their already-computed
    // moments at the full order. A probe is evidence of containment, not a proof.
    const bool first_decision = (*p_hamilt_sto->emin == 0.0 || *p_hamilt_sto->emax == 0.0);
    const bool range_check = first_decision;
    if (!first_decision && std::is_same<T, std::complex<double>>::value)
    {
        // Track slow spectral drift even when it is too small to cause measurable
        // polynomial growth. A single short run replaces the old full-order probes.
        std::function<void(std::complex<double>*, std::complex<double>*, int)> apply = [this](std::complex<double>* in, std::complex<double>* out, const int bands) {
            p_hamilt_sto->hPsi(reinterpret_cast<T*>(in), reinterpret_cast<T*>(out), bands);
        };
        const ModuleIO::RangeBounds estimate = ModuleIO::lanczos_spectral_bounds<Device>(
            apply, stowf.npwx, 30, 1e-4, 0.0, pool_rank, probe_seed, false, true, nullptr, npw);
        *p_hamilt_sto->emin = std::min(*p_hamilt_sto->emin, estimate.emin);
        *p_hamilt_sto->emax = std::max(*p_hamilt_sto->emax, estimate.emax);
        change = true;
    }
    if (range_check && std::is_same<T, std::complex<double>>::value)
    {
        // npwx, not npw: hPsi uses npwk_max as the leading dimension of its vectors.
        const int n_lanczos = stowf.npwx;
        const int npw_k = stowf.ngk[ik];
        double probe_dimension = npw_k;
        Parallel_Reduce::reduce_pool(probe_dimension);
        // The certificate must use the order that will actually be used, because its
        // sensitivity grows like cosh(M acosh|t|).  A single-digit order is useless and
        // a very large one only costs hPsi calls, so it is capped.
        const int m_cert = std::min(std::max(norder, 2), 200);
        const double cert_limit = 1.5; // |T_M| <= 1 inside the interval; 1.5 leaves room for round-off
        const std::complex<double>* start_vec = nullptr;
        if (nchip[ik] > 0)
        {
            if (stowf.chiortho != nullptr)
            {
                stowf.chiortho->fix_k(ik);
                start_vec = stowf.chiortho->get_pointer();
            }
            else
            {
                stowf.chi0->fix_k(ik);
                start_vec = stowf.chi0->get_pointer();
            }
        }
        std::function<void(T*, T*, int)> apply_H = std::bind(&StoHamiltPW<T, Device>::hPsi, p_hamilt_sto, std::placeholders::_1,
                                 std::placeholders::_2, std::placeholders::_3);
        const std::function<void(std::complex<double>*, std::complex<double>*, const int)> fun
            = [&apply_H](std::complex<double>* in, std::complex<double>* out, const int n) {
                  apply_H(reinterpret_cast<T*>(in), reinterpret_cast<T*>(out), n);
              };
        int hpsi_calls = 0;
        double seconds = 0.0;
        double growth = 0.0;

        // ||T_M(H~) chi|| on the orbitals that are about to be integrated
        std::function<double(double, double)> certificate = [&](const double emin, const double emax) -> double {
            if (start_vec == nullptr || !(emax > emin))
            {
                return 0.0;
            }
            double g = 0.0;
            // two orbitals at the first decision, one afterwards (the interval only
            // grows, so a single probe is enough for the follow-up checks)
            const int n_orbitals = std::min(nchip[ik], (iter == 1) ? 2 : 1);
            for (int ichi = 0; ichi < n_orbitals; ++ichi)
            {
                const std::complex<double>* chi = nullptr;
                if (stowf.chiortho != nullptr)
                {
                    stowf.chiortho->fix_k(ik);
                    chi = &stowf.chiortho->operator()(ik, ichi, 0);
                }
                else
                {
                    stowf.chi0->fix_k(ik);
                    chi = &stowf.chi0->operator()(ik, ichi, 0);
                }
                const double measured = ModuleIO::chebyshev_growth_check<Device>(
                    fun, n_lanczos, m_cert, emin, emax, chi, npw_k);
                g = std::isfinite(measured) ? std::max(g, measured) : std::numeric_limits<double>::infinity();
            }
            hpsi_calls += m_cert * n_orbitals;
            return g;
        };

        // the stochastic orbitals are not available: nothing to validate against, the
        // deterministic bands (if any) still pin the bottom
        if (start_vec == nullptr)
        {
            if (first_decision && this->emax_analytic > 0.0)
            {
                *p_hamilt_sto->emax = this->emax_analytic;
            }
        }
        else
        {
            bool need_estimate = first_decision;

            if (need_estimate)
            {
                // ---- 1. candidate interval from the Lanczos estimate ---------------
                // The start vector decides what the Krylov space can see.  A stochastic
                // orbital has (numerically) no weight on some bound states - with the
                // orbital as start the lowest state of the small-cell case was missed by
                // 30 Ry - so a small *block* of random vectors is used instead: a random
                // vector has weight ~1/npw on every state, and taking the min/max over the
                // block makes missing a state exponentially unlikely.
                double emin_try = 0.0;
                double emax_try = 0.0;
                int steps_used = 0;
                bool have_estimate = false;
                bool upper_converged = true;
                // Block 0 starts from the stochastic orbital (it resolves the part of the
                // spectrum the SCF actually populates), blocks 1-2 from random vectors
                // (they typically have weight ~1/npw on every state, reducing the chance
                // of missing a bound state).  The interval is the union over the block.
                for (int blk = 0; blk < 3; ++blk)
                {
                    const std::complex<double>* blk_start = (blk == 0) ? start_vec : nullptr;
                    const unsigned block_seed = probe_seed + static_cast<unsigned>(blk);
                    const ModuleIO::RangeBounds b = ModuleIO::lanczos_spectral_bounds<Device>(
                            fun, n_lanczos, 30, 1.0e-4, 0.0, pool_rank, block_seed, true, true, blk_start, npw_k);
                    hpsi_calls += b.steps;
                    if (b.steps >= 2) { hpsi_calls += 2; } // explicit endpoint residuals
                    seconds += b.seconds;
                    steps_used += b.steps;
                    if (std::isfinite(b.emin) && std::isfinite(b.emax) && b.emax > b.emin)
                    {
                        // Keep the measured residual even when the Ritz value has not converged.
                        const double candidate_lo = b.emin;
                        const double candidate_hi = b.emax_change <= 1e-4 ? b.emax : b.ritz_max;
                        upper_converged = upper_converged && b.emax_change <= 1e-4;
                        emin_try = have_estimate ? std::min(emin_try, candidate_lo) : candidate_lo;
                        emax_try = have_estimate ? std::max(emax_try, candidate_hi) : candidate_hi;
                        have_estimate = true;
                    }
                }
                if (!have_estimate)
                {
                    emin_try = *p_hamilt_sto->emin;
                    emax_try = *p_hamilt_sto->emax;
                }
                // Use the local/kinetic estimate when the Ritz upper end has not converged.
                // The actual growth check below also sees nonlocal contributions.
                if (!upper_converged && this->emax_analytic > emax_try)
                {
                    emax_try = this->emax_analytic;
                }
                // exact eigenvalues of the deterministic bands pin the bottom
                if (this->p_elec_ctx != nullptr && this->p_elec_ctx->ekb.nc > 0)
                {
                    double e_min_ks = std::numeric_limits<double>::max();
                    const auto& ekb = this->p_elec_ctx->ekb;
                    for (int ik2 = 0; ik2 < ekb.nr; ++ik2)
                    {
                        for (int ib = 0; ib < ekb.nc; ++ib)
                        {
                            if (std::isfinite(ekb(ik2, ib)))
                            {
                                e_min_ks = std::min(e_min_ks, ekb(ik2, ib));
                            }
                        }
                    }
#ifdef __MPI
                    Parallel_Reduce::reduce_min_pool(pool_size, e_min_ks);
#endif
                    if (e_min_ks < std::numeric_limits<double>::max())
                    {
                        emin_try = std::min(emin_try, e_min_ks);
                    }
                }
                // keep the interval monotone: it may only grow during a run
                if (*p_hamilt_sto->emin != 0.0)
                {
                    emin_try = std::min(emin_try, *p_hamilt_sto->emin);
                }
                if (*p_hamilt_sto->emax != 0.0)
                {
                    emax_try = std::max(emax_try, *p_hamilt_sto->emax);
                }

                // ---- 2. validate, widen from the measured growth, validate again ---
                growth = certificate(emin_try, emax_try);
                // Random-state weight scale used to propose a widening. It is not
                // a lower bound on overlaps, so every proposal is checked again.
                const double w_min = 1.0 / std::max(1.0, probe_dimension * double(std::max(nchip[ik], 1)));
                bool validated = (growth <= cert_limit);
                int rounds = 0;
                while (!validated && rounds < 2)
                {
                    ++rounds;
                    // G >= sqrt(w_min) * cosh(M acosh|t|)  =>  solve for |t|
                    const double amp = std::max(growth / std::sqrt(w_min), 1.0 + 1.0e-12);
                    const double arg = std::acosh(amp) / double(m_cert);
                    // a single round may not widen by more than 4x the half span
                    const double t_abs = std::min(std::cosh(arg), 4.0);
                    const double e_center = 0.5 * (emin_try + emax_try);
                    const double e_half = 0.5 * (emax_try - emin_try);
                    emin_try = std::min(emin_try, e_center - t_abs * e_half);
                    emax_try = std::max(emax_try, e_center + t_abs * e_half);
                    growth = certificate(emin_try, emax_try);
                    validated = (growth <= cert_limit);
                }
                if (!validated)
                {
                    const ModuleIO::NonlocalBounds bracket = p_hamilt_sto->spectral_bounds(ik);
                    if (!bracket.ok)
                    {
                        ModuleBase::WARNING_QUIT("Stochastic_Iter", "Spectral bracket unavailable");
                    }
                    emin_try = bracket.lo;
                    emax_try = bracket.hi;
                    if (*p_hamilt_sto->emin != 0.0)
                    {
                        emin_try = std::min(emin_try, *p_hamilt_sto->emin);
                    }
                    if (*p_hamilt_sto->emax != 0.0)
                    {
                        emax_try = std::max(emax_try, *p_hamilt_sto->emax);
                    }
                }
                *p_hamilt_sto->emin = emin_try;
                *p_hamilt_sto->emax = emax_try;

                // ---- 4. was the expansion numerically resolved? ------------------
                const double span = *p_hamilt_sto->emax - *p_hamilt_sto->emin;
                const double sigma = smearing_sigma;
                if (sigma > 0.0 && norder > 0)
                {
                    const double nche_needed = 2.63 * span / sigma;
                    if (nche_needed > double(norder))
                    {
                        log << " WARNING: SDFT: nche_sto = " << norder << " is below the "
                                             << nche_needed << " orders the interval [" << *p_hamilt_sto->emin
                                             << ", " << *p_hamilt_sto->emax << "] Ry and smearing_sigma " << sigma
                                             << " Ry need; the interval itself is validated, but the expansion is "
                                                "under-resolved"
                                             << std::endl;
                    }
                }
                if (ik == 0)
                {
                    log << " SDFT: spectral interval [" << *p_hamilt_sto->emin << ", "
                                         << *p_hamilt_sto->emax << "] Ry (iter " << iter << ", " << steps_used
                                         << " Lanczos + " << rounds + 1 << " x M=" << m_cert
                                         << " certificates, growth " << growth << ", " << seconds << " s; "
                                         << hpsi_calls << " hPsi)" << std::endl;
                }
            }
        }
        change = true;
    }
    if (ik == nks - 1)
    {
#ifdef __MPI
        Parallel_Reduce::reduce_max(*p_hamilt_sto->emax);
        Parallel_Reduce::reduce_min(*p_hamilt_sto->emin);
        int changed = change;
        Parallel_Reduce::reduce_max(changed);
        change = changed != 0;
#endif
        if (change)
        {
            log << "New Emax Ry" << *p_hamilt_sto->emax << " ; new Emin " << *p_hamilt_sto->emin
                                 << " Ry" << std::endl;
        }
        change = false;
    }
    ModuleBase::timer::end("Stochastic_Iter", "checkemm");
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::check_precision(const double ref, const double thr, const std::string info)
{
    //==============================
    // precision check
    //==============================
    double error = 0;
    if (this->method == 1)
    {
        Real last_coef = 0;
        Real last_spolyv = 0;
        syncmem_var_d2h_op()(&last_coef, &p_che->coef_real[p_che->norder - 1], 1);
        syncmem_var_d2h_op()(&last_spolyv, &spolyv[p_che->norder - 1], 1);
        error = last_coef * last_spolyv;
    }
    else
    {
        const int norder = p_che->norder;
        // double last_coef = p_che->coef_real[norder - 1];
        // double last_spolyv = spolyv[norder * norder - 1];
        Real last_coef = 0;
        Real last_spolyv = 0;
        syncmem_var_d2h_op()(&last_coef, &p_che->coef_real[norder - 1], 1);
        syncmem_var_d2h_op()(&last_spolyv, &spolyv[norder * norder - 1], 1);
        Real dot1 = 0, dot2 = 0;
        this->dot(norder, p_che->coef_real, 1, spolyv + norder * (norder - 1), 1, dot1);
        this->dot(norder, p_che->coef_real, 1, spolyv + norder - 1, norder, dot2);
        error = last_coef * (dot1 + dot2 - last_coef * last_spolyv);
    }

#ifdef __MPI
    Parallel_Reduce::reduce_all(error);
#endif
    double relative_error = std::abs(error / ref);
    if (info.find("Ne") != std::string::npos)
    {
        // This last-term indicator diagnoses truncation; it does not establish spectral containment.
        this->ne_rel_error = relative_error;
    }
    GlobalV::ofs_running << info << "Relative Chebyshev Precision: " << relative_error * 1e9 << "E-09" << std::endl;
    if (relative_error > thr)
    {
        std::stringstream ss;
        ss << relative_error;
        std::string fractxt, tartxt;
        ss >> fractxt;
        ss.clear();
        ss << thr;
        ss >> tartxt;
        std::string warningtxt = "( " + info + " relative Chebyshev error = " + fractxt + " > threshold = " + tartxt
                                 + " ) Maybe you should increase the parameter \"nche_sto\" for more accuracy.";
        ModuleBase::WARNING("Stochastic_Chebychev", warningtxt);
    }
    //===============================
}

// Reuse the moments already computed by calPn; no additional Hamiltonian applications.
// For a contained spectrum, |<chi,T_n chi>| <= ||chi||^2 (method 1),
// and ||T_n chi||^2 <= ||chi||^2 (method 2).
template <typename T, typename Device>
double Stochastic_Iter<T, Device>::polynomial_growth() const
{
    const int n = p_che->norder;
    Real* diagonal = nullptr;
    resmem_var_op()(diagonal, n);
    const int stride = method == 1 ? 1 : n + 1;
    container::kernels::blas_copy<Real, ct_Device>()(n, spolyv, stride, diagonal, 1);
    std::vector<Real> moments(n);
    syncmem_var_d2h_op()(moments.data(), diagonal, n);
    delmem_var_op()(diagonal);
    Parallel_Reduce::reduce_all(moments.data(), n);
    double growth = 1.0;
    for (int i = 0; i < n; ++i)
    {
        if (!std::isfinite(moments[i]))
        {
            return std::numeric_limits<double>::infinity();
        }
        if (moments[0] > 0.0)
        {
            growth = std::max(growth, std::abs(double(moments[i] / moments[0])));
        }
    }
    return method == 1 ? growth : std::sqrt(growth);
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::itermu(const int iter, elecstate::ElecState* pes)
{
    ModuleBase::TITLE("Stochastic_Iter", "itermu");
    ModuleBase::timer::start("Stochastic_Iter", "itermu");
    double dmu = 0.0;
    if (iter == 1)
    {
        dmu = 2;
        th_ne = 0.1 * PARAM.inp.scf_thr * PARAM.inp.nelec;
        // std::cout<<"th_ne "<<th_ne<<std::endl;
    }
    else
    {
        dmu = 0.1;
        th_ne = 1e-2 * PARAM.inp.scf_thr * PARAM.inp.nelec;
        th_ne = std::min(th_ne, 1e-5);
    }
    this->stofunc.mu = mu0 - dmu;
    double ne1 = calne(pes);
    double mu1 = this->stofunc.mu;

    this->stofunc.mu = mu0 + dmu;
    double ne2 = calne(pes);
    double mu2 = this->stofunc.mu;
    double Dne = th_ne + 1;
    double ne3 = 0.0;
    double mu3 = 0.0;

    while (ne1 > targetne)
    {
        mu2 = mu1;
        mu1 -= dmu;
        this->stofunc.mu = mu1;
        ne1 = calne(pes);
        // std::cout<<"Reset mu1 from "<<mu1+dmu<<" to "<<mu1<<std::endl;
        dmu *= 2;
    }
    while (ne2 < targetne)
    {
        mu1 = mu2;
        mu2 += dmu;
        this->stofunc.mu = mu2;
        ne2 = calne(pes);
        // cout<<"Reset mu2 from "<<mu2-dmu<<" to "<<mu2<<endl;
        dmu *= 2;
    }
    int count = 0;
    while (Dne > th_ne)
    {
        mu3 = (mu2 + mu1) / 2;
        this->stofunc.mu = mu3;
        ne3 = calne(pes);
        if (ne3 < targetne)
        {
            mu1 = mu3;
        }
        else if (ne3 > targetne)
        {
            mu2 = mu3;
        }
        Dne = std::abs(targetne - ne3);

        count++;
        if (count > 60)
        {
            std::cout << "Fermi energy cannot be converged. Set THNE to " << th_ne << std::endl;
            th_ne *= 1e1;
            if (th_ne > 1e1)
            {
                ModuleBase::WARNING_QUIT("Stochastic_Iter",
                                         "Cannot converge feimi energy. Please retry with different random number");
            }
        }
    }
    pes->eferm.ef = this->stofunc.mu = mu0 = mu3;
    GlobalV::ofs_running << "Converge fermi energy = " << mu3 << " Ry in " << count << " steps." << std::endl;
    this->check_precision(targetne, 10 * PARAM.inp.scf_thr, "Ne");

    // Set wf.wg
    if (PARAM.globalv.nbands_l > 0)
    {
        for (int ikk = 0; ikk < this->pkv->get_nks(); ++ikk)
        {
            double* en = &pes->ekb(ikk, 0);
            for (int iksb = 0; iksb < PARAM.globalv.nbands_l; ++iksb)
            {
                pes->wg(ikk, iksb) = stofunc.fd(en[iksb]) * this->pkv->wk[ikk];
            }
        }
    }
    ModuleBase::timer::end("Stochastic_Iter", "itermu");
    return;
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::calPn(const int& ik, Stochastic_WF<T, Device>& stowf)
{
    ModuleBase::TITLE("Stochastic_Iter", "calPn");
    ModuleBase::timer::start("Stochastic_Iter", "calPn");

    const int norder = p_che->norder;
    const int nchip_ik = nchip[ik];
    const int npw = stowf.ngk[ik];
    const int npwx = stowf.npwx;
    if (ik == 0)
    {
        if (this->method == 1)
        {
            ModuleBase::GlobalFunc::ZEROS(spolyv_cpu, norder);
        }
        else
        {
            setmem_var_op()(spolyv, 0, norder * norder);
        }
    }
    // Empty stochastic groups contribute zero moments. Do not send a zero
    // leading dimension to BLAS; the later global reductions still include us.
    if (nchip_ik == 0)
    {
        if (this->method == 1 && ik == this->pkv->get_nks() - 1)
        {
            syncmem_var_h2d_op()(spolyv, spolyv_cpu, norder);
        }
        ModuleBase::timer::end("Stochastic_Iter", "calPn");
        return;
    }
    T* pchi = nullptr;
    if (PARAM.globalv.nbands_l > 0)
    {
        stowf.chiortho->fix_k(ik);
        pchi = stowf.chiortho->get_pointer();
    }
    else
    {
        stowf.chi0->fix_k(ik);
        pchi = stowf.chi0->get_pointer();
    }

    auto hchi_norm = std::bind(&StoHamiltPW<T, Device>::hPsi_norm,
                               p_hamilt_sto,
                               std::placeholders::_1,
                               std::placeholders::_2,
                               std::placeholders::_3);
    if (this->method == 1)
    {
        p_che->tracepolyA(hchi_norm, pchi, npw, npwx, nchip_ik);
        for (int i = 0; i < norder; ++i)
        {
            spolyv_cpu[i] += p_che->polytrace[i] * this->pkv->wk[ik];
        }
        if(ik == this->pkv->get_nks() - 1)
        {
            syncmem_var_h2d_op()(spolyv, spolyv_cpu, norder);
        }
    }
    else
    {
        p_che->calpolyvec_complex(hchi_norm, pchi, stowf.chiallorder[ik].get_pointer(), npw, npwx, nchip_ik);
        const Real* vec_all = (Real*)stowf.chiallorder[ik].get_pointer();
        const char trans = 'T';
        const char normal = 'N';
        const Real one = 1;
        const int LDA = npwx * nchip_ik * 2;
        const int M = npwx * nchip_ik * 2; // Do not use kv.ngk[ik]
        const int N = norder;
        const Real kweight = this->pkv->wk[ik];
        
        ModuleBase::gemm_op<Real, Device>()(trans, normal, N, N, M, &kweight, vec_all, LDA, vec_all, LDA, &one, spolyv, N);
        // dgemm_(&trans, &normal, &N, &N, &M, &kweight, vec_all, &LDA, vec_all, &LDA, &one, spolyv, &N);
    }
    ModuleBase::timer::end("Stochastic_Iter", "calPn");
    return;
}

template <typename T, typename Device>
double Stochastic_Iter<T, Device>::calne(elecstate::ElecState* pes)
{
    ModuleBase::TITLE("Stochastic_Iter", "calne");
    ModuleBase::timer::start("Stochastic_Iter", "calne");
    double totne = 0;
    KS_ne = 0;
    const int norder = p_che->norder;
    double sto_ne = 0.0;
    if (this->method == 1)
    {
        // Note: spolyv contains kv.wk[ik]
        auto nfd = std::bind(&Sto_Func<double>::nfd, &this->stofunc, std::placeholders::_1);
        p_che->calcoef_real(nfd);
        this->dot(norder, p_che->coef_real, 1, spolyv, 1, sto_ne);
    }
    else
    {
        auto nroot_fd = std::bind(&Sto_Func<double>::nroot_fd, &this->stofunc, std::placeholders::_1);
        p_che->calcoef_real(nroot_fd);
        sto_ne = vTMv<Real, Device>(p_che->coef_real, spolyv, norder);
    }
    if (PARAM.globalv.nbands_l > 0)
    {
        for (int ikk = 0; ikk < this->pkv->get_nks(); ++ikk)
        {
            double* en = &pes->ekb(ikk, 0);
            for (int iksb = 0; iksb < PARAM.globalv.nbands_l; ++iksb)
            {
                KS_ne += stofunc.fd(en[iksb]) * this->pkv->wk[ikk];
            }
        }
    }
    KS_ne /= GlobalV::NPROC_IN_POOL;
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, &KS_ne, 1, MPI_DOUBLE, MPI_SUM, INT_BGROUP);
    if(PARAM.globalv.all_ks_run)
    {
        MPI_Allreduce(MPI_IN_PLACE, &KS_ne, 1, MPI_DOUBLE, MPI_SUM, BP_WORLD);
    }
    Parallel_Reduce::reduce_all(sto_ne);
#endif

    totne = KS_ne + sto_ne;
    ModuleBase::timer::end("Stochastic_Iter", "calne");
    return totne;
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::calHsqrtchi(Stochastic_WF<T, Device>& stowf)
{
    ModuleBase::TITLE("Stochastic_Iter", "calHsqrtchi");
    ModuleBase::timer::start("Stochastic_Iter", "calHsqrtchi");
    auto nroot_fd = std::bind(&Sto_Func<double>::nroot_fd, &this->stofunc, std::placeholders::_1);
    p_che->calcoef_real(nroot_fd);
    for (int ik = 0; ik < this->pkv->get_nks(); ++ik)
    {
        this->calTnchi_ik(ik, stowf);
    }
    ModuleBase::timer::end("Stochastic_Iter", "calHsqrtchi");
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::sum_stoeband(Stochastic_WF<T, Device>& stowf,
                                             elecstate::ElecStatePW<T, Device>* pes,
                                             hamilt::Hamilt<T, Device>* pHamilt,
                                             ModulePW::PW_Basis_K* wfc_basis)
{
    ModuleBase::TITLE("Stochastic_Iter", "sum_stoeband");
    ModuleBase::timer::start("Stochastic_Iter", "sum_stoeband");
    const int npwx = wfc_basis->npwk_max;
    const int norder = p_che->norder;

    //---------------cal demet-----------------------
    Real stodemet;
    if (this->method == 1)
    {
        auto nfdlnfd = std::bind(&Sto_Func<double>::nfdlnfd, &this->stofunc, std::placeholders::_1);
        p_che->calcoef_real(nfdlnfd);
        this->dot(norder, p_che->coef_real, 1, spolyv, 1, stodemet);
    }
    else
    {
        auto nroot_fdlnfd = std::bind(&Sto_Func<double>::n_root_fdlnfd, &this->stofunc, std::placeholders::_1);
        p_che->calcoef_real(nroot_fdlnfd);
        stodemet = -vTMv<Real, Device>(p_che->coef_real, spolyv, norder);
    }

    if (PARAM.globalv.nbands_l > 0)
    {
        for (int ikk = 0; ikk < this->pkv->get_nks(); ++ikk)
        {
            double* enb = &pes->ekb(ikk, 0);
            // number of electrons in KS orbitals
            for (int iksb = 0; iksb < PARAM.globalv.nbands_l; ++iksb)
            {
                pes->f_en.demet += stofunc.fdlnfd(enb[iksb]) * this->pkv->wk[ikk];
            }
        }
    }
    pes->f_en.demet /= GlobalV::NPROC_IN_POOL;
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, &pes->f_en.demet, 1, MPI_DOUBLE, MPI_SUM, INT_BGROUP);
    if(PARAM.globalv.all_ks_run)
    {
        MPI_Allreduce(MPI_IN_PLACE, &pes->f_en.demet, 1, MPI_DOUBLE, MPI_SUM, BP_WORLD);
    }
    Parallel_Reduce::reduce_all(stodemet);
#endif
    pes->f_en.demet += stodemet;
    this->check_precision(pes->f_en.demet, 1e-4, "TS");
    pes->f_en.demet *= Occupy::gaussian_parameter;

    //--------------------cal eband------------------------
    double sto_eband = 0;
    if (this->method == 1)
    {
        auto nxfd = std::bind(&Sto_Func<double>::nxfd, &this->stofunc, std::placeholders::_1);
        p_che->calcoef_real(nxfd);
        this->dot(norder, p_che->coef_real, 1, spolyv, 1, sto_eband);
    }
    else
    {
        for (int ik = 0; ik < this->pkv->get_nks(); ++ik)
        {
            const int nchip_ik = nchip[ik];
            if (this->pkv->get_nks() > 1)
            {
                pHamilt->updateHk(ik); // can be merged with calTnchi_ik, but it does not nearly cost time.
                stowf.shchi->fix_k(ik);
            }
            const int npw = this->pkv->ngk[ik];
            const double kweight = this->pkv->wk[ik];
            T* hshchi = nullptr;
            resmem_complex_op()(hshchi, nchip_ik * npwx);
            T* tmpin = stowf.shchi->get_pointer();
            T* tmpout = hshchi;
            p_hamilt_sto->hPsi(tmpin, tmpout, nchip_ik);
            for (int ichi = 0; ichi < nchip_ik; ++ichi)
            {
                sto_eband += kweight * p_che->ddot_real(tmpin, tmpout, npw);
                tmpin += npwx;
                tmpout += npwx;
            }
            delmem_complex_op()(hshchi);
        }
    }
#ifdef __MPI
    Parallel_Reduce::reduce_all(sto_eband);
#endif
    pes->f_en.eband += sto_eband;
    ModuleBase::timer::end("Stochastic_Iter", "sum_stoeband");
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::cal_storho(const UnitCell& ucell,
                                             Stochastic_WF<T, Device>& stowf,
                                             elecstate::ElecStatePW<T, Device>* pes,
                                             ModulePW::PW_Basis_K* wfc_basis)
{
    ModuleBase::TITLE("Stochastic_Iter", "cal_storho");
    ModuleBase::timer::start("Stochastic_Iter", "cal_storho");
    //---------------------cal rho-------------------------
    const int nrxx = wfc_basis->nrxx;
    const int npwx = wfc_basis->npwk_max;
    const int nspin = PARAM.inp.nspin;

    T* porter = nullptr;
    resmem_complex_op()(porter, nrxx);

    std::vector<double*> sto_rho(nspin);
    std::vector<double> _tmprho;
    if (PARAM.globalv.nbands_l > 0)
    {
        // If there are KS orbitals, we need to allocate another memory for sto_rho
        _tmprho.resize(nrxx * nspin);
        for(int is = 0; is < nspin; ++is)
        {
            sto_rho[is] = _tmprho.data() + is * nrxx;
        }
    }
    else
    {
        for (int is = 0; is < nspin; ++is)
        {
            sto_rho[is] = pes->charge->rho[is];
        }
    }

    // pes->rho is a device memory, and when using cpu and double, we donot need to allocate memory for pes->rho 
    if (PARAM.inp.device != "gpu" && PARAM.inp.precision != "single") {
        pes->rho = reinterpret_cast<Real **>(sto_rho.data());
    }
    for (int is = 0; is < nspin; is++)
    {
        setmem_var_op()(pes->rho[is], 0, nrxx);
    }
    for (int ik = 0; ik < this->pkv->get_nks(); ++ik)
    {
        const int nchip_ik = nchip[ik];
        int current_spin = 0;
        if (nspin == 2)
        {
            current_spin = this->pkv->isk[ik];
        }
        stowf.shchi->fix_k(ik);
        T* tmpout = stowf.shchi->get_pointer();
        for (int ichi = 0; ichi < nchip_ik; ++ichi)
        {
            wfc_basis->recip_to_real(this->ctx, tmpout, porter, ik);
            const Real w1 = static_cast<Real>(this->pkv->wk[ik]);
            elecstate::elecstate_pw_op<Real, Device>()(this->ctx, current_spin, nrxx, pes->charge->nrxx, w1, pes->rho, porter);
            // for (int ir = 0; ir < nrxx; ++ir)
            // {
            //     pes->charge->rho[0][ir] += norm(porter[ir]) * this->pkv->wk[ik];
            // }
            tmpout += npwx;
        }
    }
    if (PARAM.inp.device == "gpu" || PARAM.inp.precision == "single") {
        for(int is = 0; is < nspin; ++is)
        {
            castmem_var_d2h_op()(sto_rho[is], pes->rho[is], nrxx);
        }
    }
    else
    {
        // We need to set pes->rho back to the original value
        pes->rho = reinterpret_cast<Real **>(pes->charge->rho);
    }

    delmem_complex_op()(porter);
#ifdef __MPI
    if(GlobalV::KPAR * PARAM.inp.bndpar > 1)
    {
        for (int is = 0; is < nspin; ++is)
        {
            module_charge::reduce_diff_pools(sto_rho[is],
                                             *pes->charge,
                                             GlobalV::KPAR,
                                             PARAM.globalv.all_ks_run,
                                             PARAM.inp.bndpar);
            if (!PARAM.globalv.all_ks_run && PARAM.inp.bndpar > 1)
            {
                MPI_Allreduce(MPI_IN_PLACE, sto_rho[is], nrxx, MPI_DOUBLE, MPI_SUM, BP_WORLD);
            }
        }
    }
#endif

    double sto_ne = 0;
    for(int is = 0; is < nspin; ++is)
    {
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : sto_ne)
#endif
        for (int ir = 0; ir < nrxx; ++ir)
        {
            sto_rho[is][ir] /= ucell.omega;
            sto_ne += sto_rho[is][ir];
        }
    }

    sto_ne *= ucell.omega / wfc_basis->nxyz;

#ifdef __MPI
    Parallel_Reduce::reduce_pool(sto_ne);
#endif
    double factor = targetne / (KS_ne + sto_ne);
    if (std::abs(factor - 1) > 1e-10)
    {
        GlobalV::ofs_running << "Renormalize rho from ne = " << sto_ne + KS_ne << " to targetne = " << targetne
                             << std::endl;
    }
    else
    {
        factor = 1;
    }

    for (int is = 0; is < 1; ++is)
    {
        if (PARAM.globalv.nbands_l > 0)
        {
#ifdef _OPENMP
#pragma omp parallel for
#endif
            for (int ir = 0; ir < nrxx; ++ir)
            {
                pes->charge->rho[is][ir] += sto_rho[is][ir];
                pes->charge->rho[is][ir] *= factor;
            }
        }
        else
        {
#ifdef _OPENMP
#pragma omp parallel for
#endif
            for (int ir = 0; ir < nrxx; ++ir)
            {
                pes->charge->rho[is][ir] *= factor;
            }
        }
    }

    ModuleBase::timer::end("Stochastic_Iter", "cal_storho");
    return;
}

template <typename T, typename Device>
void Stochastic_Iter<T, Device>::calTnchi_ik(const int& ik, Stochastic_WF<T, Device>& stowf)
{
    // This is a local projection; no output rows or collectives exist here
    // for an empty stochastic group.
    if (nchip[ik] == 0) { return; }
    const int npw = stowf.ngk[ik];
    const int npwx = stowf.npwx;
    stowf.shchi->fix_k(ik);
    T* out = stowf.shchi->get_pointer();
    T* pchi = nullptr;
    if (PARAM.globalv.nbands_l > 0)
    {
        stowf.chiortho->fix_k(ik);
        pchi = stowf.chiortho->get_pointer();
    }
    else
    {
        stowf.chi0->fix_k(ik);
        pchi = stowf.chi0->get_pointer();
    }
    if (this->method == 2)
    {
        const char transa = 'N';
        const T one = 1;
        const int inc = 1;
        const T zero = 0;
        const int LDA = npwx * nchip[ik];
        const int M = npwx * nchip[ik];
        const int N = p_che->norder;
        T* coef_real = nullptr;
        resmem_complex_op()(coef_real, N);
        castmem_d2z_op()(coef_real, p_che->coef_real, p_che->norder);
        gemv_op()(transa, M, N, &one, stowf.chiallorder[ik].get_pointer(), LDA, coef_real, inc, &zero, out, inc);
        // zgemv_(&transa, &M, &N, &one, stowf.chiallorder[ik].get_pointer(), &LDA, coef_real, &inc, &zero, out, &inc);
        delmem_complex_op()(coef_real);
    }
    else
    {
        if (this->pkv->get_nks() > 1)
        {
            p_hamilt_sto->updateHk(ik); // necessary, because itermu should be called before this function
        }
        auto hchi_norm = std::bind(&StoHamiltPW<T, Device>::hPsi_norm,
                                   p_hamilt_sto,
                                   std::placeholders::_1,
                                   std::placeholders::_2,
                                   std::placeholders::_3);
        p_che->calfinalvec_real(hchi_norm, pchi, out, npw, npwx, nchip[ik]);
    }
}

template class Stochastic_Iter<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class Stochastic_Iter<std::complex<double>, base_device::DEVICE_GPU>;
#endif
