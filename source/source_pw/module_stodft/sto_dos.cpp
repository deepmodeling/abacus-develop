#include "sto_dos.h"
#include <functional>

#include "source_base/fs_compat.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "sto_dos_quality.h"
#include "source_io/module_output/write_notice.h"
#include "sto_tool.h"

#include <algorithm>
#include <sstream>
#include <limits>
template <typename FPTYPE, typename Device>
Sto_DOS<FPTYPE, Device>::~Sto_DOS()
{
}

template <typename FPTYPE, typename Device>
Sto_DOS<FPTYPE, Device>::Sto_DOS(ModulePW::PW_Basis_K* p_wfcpw_in,
                                 K_Vectors* p_kv_in,
                                 elecstate::ElecState* p_elec_in,
                                 psi::Psi<std::complex<double>>* p_psi_in,
                                 hamilt::Hamilt<std::complex<double>>* p_hamilt_in,
                                 StoChe<FPTYPE, Device>& stoche,
                                 Stochastic_WF<std::complex<double>, base_device::DEVICE_CPU>* p_stowf_in)
{
    this->p_wfcpw = p_wfcpw_in;
    this->p_kv = p_kv_in;
    this->p_elec = p_elec_in;
    this->p_psi = p_psi_in;
    this->p_hamilt = p_hamilt_in;
    this->p_hamilt_sto = static_cast<StoHamiltPW<std::complex<double>>*>(p_hamilt_in);
    this->p_stowf = p_stowf_in;
    this->nbands_ks = p_psi_in->get_nbands();
    this->nbands_sto = p_stowf_in->nchi;
    this->method_sto = stoche.method_sto;
    this->stofunc.set_E_range((double*)&stoche.emin_sto, (double*)&stoche.emax_sto);
}

template <typename FPTYPE, typename Device>
void Sto_DOS<FPTYPE, Device>::decide_param(const int& dos_nche,
                                           const double& emin_sto,
                                           const double& emax_sto,
                                           const bool& dos_setemin,
                                           const bool& dos_setemax,
                                           const double& dos_emin_ev,
                                           const double& dos_emax_ev,
                                           const double& dos_scale,
                                           const double& dos_sigma,
                                           std::ofstream& running_log)
{
    this->dos_nche = dos_nche;

    // 1) The interval is a property of the spectrum: inherit the one the SCF stage
    //    decided (and refined while the density evolved).  When the input provides
    //    emin_sto/emax_sto explicitly, those are kept and only widened if needed.
    double try_emin = *p_hamilt_sto->emin;
    if (emin_sto != 0.0) { try_emin = std::min(try_emin, emin_sto); }
    double try_emax = std::max(*p_hamilt_sto->emax, emax_sto);
    *p_hamilt_sto->emin = try_emin;
    *p_hamilt_sto->emax = try_emax;
    if (!(try_emax > try_emin))
    {
        check_che_op<FPTYPE, Device>()(this->dos_nche, try_emin, try_emax,
            this->p_kv, reinterpret_cast<Stochastic_WF<std::complex<FPTYPE>, Device>*>(this->p_stowf),
            reinterpret_cast<StoHamiltPW<std::complex<FPTYPE>, Device>*>(this->p_hamilt_sto), running_log);
    }
    this->refresh_bounds();
    this->fixed_emin = dos_setemin;
    this->fixed_emax = dos_setemax;
    this->window_scale = dos_scale;
    this->emin = dos_emin_ev;
    this->emax = dos_emax_ev;
    this->update_window(dos_sigma);
}

template <typename FPTYPE, typename Device>
void Sto_DOS<FPTYPE, Device>::refresh_bounds()
{
    ModuleBase::timer::start("Sto_DOS", "refresh_bounds");
    // SCF updates the potential after its last spectral estimate. Track those
    // endpoint shifts even when they are too small for a growth probe to resolve.
    for (int ik = 0; ik < p_kv->get_nks(); ++ik)
    {
        p_hamilt_sto->updateHk(ik);
        std::function<void(std::complex<double>*, std::complex<double>*, int)> apply = [this](std::complex<double>* in, std::complex<double>* out, const int bands) {
            p_hamilt_sto->hPsi(in, out, bands);
        };
        const unsigned probe_seed = static_cast<unsigned>(ik);
        const ModuleIO::RangeBounds bounds = ModuleIO::lanczos_spectral_bounds<base_device::DEVICE_CPU>(
            apply, p_wfcpw->npwk_max, 30, 1e-4, 0.0, p_wfcpw->poolrank, probe_seed, false, true, nullptr, p_kv->ngk[ik]);
        *p_hamilt_sto->emin = std::min(*p_hamilt_sto->emin, bounds.emin);
        *p_hamilt_sto->emax = std::max(*p_hamilt_sto->emax, bounds.emax);
    }
    Parallel_Reduce::reduce_min(*p_hamilt_sto->emin);
    Parallel_Reduce::reduce_max(*p_hamilt_sto->emax);
    ModuleBase::timer::end("Sto_DOS", "refresh_bounds");
}

template <typename FPTYPE, typename Device>
void Sto_DOS<FPTYPE, Device>::update_window(const double dos_sigma)
{
    const double spectral_min = *p_hamilt_sto->emin * ModuleBase::Ry_to_eV;
    const double spectral_max = *p_hamilt_sto->emax * ModuleBase::Ry_to_eV;
    const ModuleIO::DosWindow window = ModuleIO::dos_energy_window(spectral_min, spectral_max,
                                                   fixed_emin, fixed_emax, emin, emax,
                                                   window_scale, dos_sigma);
    this->emin = window.emin;
    this->emax = window.emax;

    if (!std::isfinite(this->emin) || !std::isfinite(this->emax) || this->emax <= this->emin)
    {
        ModuleBase::WARNING_QUIT("Sto_DOS", "Invalid DOS energy range: dos_emax_ev must be larger than dos_emin_ev.");
    }
}

namespace
{
// Check the same first two local orbitals as the former standalone probe, using
// the highest order actually needed by DOS. Padding is excluded from each norm.
double dos_polynomial_growth(const std::complex<double>* initial,
                             const std::complex<double>* last,
                             const int npw,
                             const int lda,
                             const int probes)
{
    double norms[4] = {0.0, 0.0, 0.0, 0.0};
    for (int ib = 0; ib < probes; ++ib)
    {
        for (int ig = 0; ig < npw; ++ig)
        {
            norms[2 * ib] += std::norm(initial[ib * lda + ig]);
            norms[2 * ib + 1] += std::norm(last[ib * lda + ig]);
        }
    }
    Parallel_Reduce::reduce_pool(norms, 2 * probes);
    double growth = 0.0;
    for (int ib = 0; ib < probes; ++ib)
    {
        if (!std::isfinite(norms[2 * ib + 1])) { return std::numeric_limits<double>::infinity(); }
        if (norms[2 * ib] > 0.0)
        {
            growth = std::max(growth, std::sqrt(norms[2 * ib + 1] / norms[2 * ib]));
        }
    }
    return growth;
}
}

template <typename FPTYPE, typename Device>
double Sto_DOS<FPTYPE, Device>::trace_moments(ModuleBase::Chebyshev<double>& che,
                                            std::vector<double>& spolyv,
                                            const int npart)
{
    ModuleBase::timer::start("Sto_DOS", "trace_moments");
    const int nk = p_kv->get_nks();
    const int npwx = p_wfcpw->npwk_max;

    std::fill(spolyv.begin(), spolyv.end(), 0.0);
    double growth = 0.0;
    std::vector<std::complex<double>> allorderchi;
    if (this->method_sto == 1)
    {
        spolyv.resize(dos_nche, 0);
    }
    else
    {
        spolyv.resize(static_cast<size_t>(dos_nche) * dos_nche, 0);
        int nchip_new = ceil((double)this->p_stowf->nchip_max / npart);
        allorderchi.resize(static_cast<size_t>(nchip_new) * npwx * dos_nche);
    }
    std::cout << "1. TracepolyA:" << std::endl;
    for (int ik = 0; ik < nk; ik++)
    {
        std::cout << "ik: " << ik + 1 << std::endl;
        this->p_hamilt->updateHk(ik);
        const int npw = p_kv->ngk[ik];
        const int nchipk = this->p_stowf->nchip[ik];
        if (nchipk == 0) { continue; }


        std::complex<double>* pchi;
        if (this->nbands_ks > 0)
        {
            p_stowf->chiortho->fix_k(ik);
            pchi = p_stowf->chiortho->get_pointer();
        }
        else
        {
            p_stowf->chi0->fix_k(ik);
            pchi = p_stowf->chi0->get_pointer();
        }
        auto hchi_norm = std::bind(&StoHamiltPW<std::complex<double>>::hPsi_norm,
                                   p_hamilt_sto,
                                   std::placeholders::_1,
                                   std::placeholders::_2,
                                   std::placeholders::_3);
        if (this->method_sto == 1)
        {
            const int probes = std::min(nchipk, 2);
            const std::function<void(const std::complex<double>*)> observe_final = [&](const std::complex<double>* last) {
                const double measured = dos_polynomial_growth(pchi, last, npw, npwx, probes);
                growth = std::max(growth, measured);
            };
            che.tracepolyA(hchi_norm, pchi, npw, npwx, nchipk, observe_final);
            for (int i = 0; i < dos_nche; ++i)
            {
                spolyv[i] += che.polytrace[i] * p_kv->wk[ik] / 2;
            }
        }
        else
        {
            int N = dos_nche;
            double kweight = p_kv->wk[ik] / 2;
            char trans = 'T';
            char upper = 'U';
            double one = 1;
            for (int ipart = 0; ipart < npart; ++ipart)
            {
                int nchipk_new = nchipk / npart;
                int start_nchipk = ipart * nchipk_new + nchipk % npart;
                if (ipart < nchipk % npart)
                {
                    nchipk_new++;
                    start_nchipk = ipart * nchipk_new;
                }
                if (nchipk_new == 0) { continue; }
                ModuleBase::GlobalFunc::ZEROS(allorderchi.data(), nchipk_new * npwx * dos_nche);
                std::complex<double>* tmpchi = pchi + start_nchipk * npwx;
                che.calpolyvec_complex(hchi_norm, tmpchi, allorderchi.data(), npw, npwx, nchipk_new);
                const int probes = std::min(nchipk_new, std::max(0, 2 - start_nchipk));
                if (probes > 0)
                {
                    const auto* last = allorderchi.data() + static_cast<size_t>(dos_nche - 1) * npwx * nchipk_new;
                    const double measured = dos_polynomial_growth(tmpchi, last, npw, npwx, probes);
                    growth = std::max(growth, measured);
                }
                double* vec_all = (double*)allorderchi.data();
                int LDA = npwx * nchipk_new * 2;
                int M = npwx * nchipk_new * 2;
                // Polynomial vectors are columns of a real M-by-N matrix.
                dsyrk_(&upper, &trans, &N, &M, &kweight, vec_all, &LDA, &one, spolyv.data(), &N);
            }
        }
    }

    if (this->method_sto == 2)
    {
        // Complete the lower triangle once, after all partitions and k points.
        for (int col = 0; col < dos_nche; ++col)
        {
            for (int row = col + 1; row < dos_nche; ++row)
            {
                spolyv[row + static_cast<size_t>(col) * dos_nche] = spolyv[col + static_cast<size_t>(row) * dos_nche];
            }
        }
    }

    // Every pool and stochastic group must retry together, with one common interval.
    Parallel_Reduce::reduce_max(growth);
    ModuleBase::timer::end("Sto_DOS", "trace_moments");
    return growth;
}

template <typename FPTYPE, typename Device>
void Sto_DOS<FPTYPE, Device>::caldos(const double sigmain, const double de, const int npart,
                                    const std::string& out_dir, const int istep, const int out_app_flag,
                                    const int rank, std::ofstream& running_log)
{
    ModuleBase::TITLE("Sto_DOS", "caldos");
    ModuleBase::timer::start("Sto_DOS", "caldos");
    std::cout << "=========================" << std::endl;
    std::cout << "###Calculating Dos....###" << std::endl;
    std::cout << "=========================" << std::endl;
    const int partition_bands = p_stowf->nchip_max / npart + (p_stowf->nchip_max % npart != 0);
    if (method_sto == 2 && !ModuleIO::dos_method2_dimensions_supported(dos_nche, p_wfcpw->npwk_max, partition_bands))
    {
        ModuleBase::WARNING_QUIT("Sto_DOS", "DOS method 2 exceeds int indexing/BLAS limits. Reduce dos_nche, increase npart_sto for vector storage, or use method_sto=1.");
    }
    ModuleBase::Chebyshev<double> che(dos_nche);
    const int nk = p_kv->get_nks();
    std::vector<double> spolyv;
    for (int attempt = 0; ; ++attempt)
    {
        const double growth = this->trace_moments(che, spolyv, npart);
        running_log << " DOS: refreshed spectral interval [" << *p_hamilt_sto->emin
                             << ", " << *p_hamilt_sto->emax << "] Ry\n"
                             << " DOS: growth from computed moments " << growth << std::endl;
        if (growth <= 1.5) { break; }
        if (attempt == 2)
        {
            ModuleBase::WARNING_QUIT("Sto_DOS", "DOS polynomial growth persists after interval recovery");
        }
        const double previous_lo = *p_hamilt_sto->emin;
        const double previous_hi = *p_hamilt_sto->emax;
        // Only an observed failure pays for the existing interval recovery probes.
        check_che_op<FPTYPE, Device>()(this->dos_nche, previous_lo, previous_hi,
            this->p_kv, reinterpret_cast<Stochastic_WF<std::complex<FPTYPE>, Device>*>(this->p_stowf),
            reinterpret_cast<StoHamiltPW<std::complex<FPTYPE>, Device>*>(this->p_hamilt_sto), running_log);
        int needs_bracket = (*p_hamilt_sto->emin == previous_lo && *p_hamilt_sto->emax == previous_hi);
        Parallel_Reduce::reduce_max(needs_bracket);
        if (needs_bracket)
        {
            // The old probe uses order n, whereas DOS ends at n-1. If only the
            // latter detects growth, use the existing operator bracket to recover.
            for (int ik = 0; ik < nk; ++ik)
            {
                p_hamilt_sto->updateHk(ik);
                const ModuleIO::NonlocalBounds bracket = p_hamilt_sto->spectral_bounds(ik);
                if (!bracket.ok) { ModuleBase::WARNING_QUIT("Sto_DOS", "Spectral bracket unavailable"); }
                *p_hamilt_sto->emin = std::min(*p_hamilt_sto->emin, bracket.lo);
                *p_hamilt_sto->emax = std::max(*p_hamilt_sto->emax, bracket.hi);
            }
            Parallel_Reduce::reduce_min(*p_hamilt_sto->emin);
            Parallel_Reduce::reduce_max(*p_hamilt_sto->emax);
        }
        running_log << " DOS: rebuilding moments on [" << *p_hamilt_sto->emin
                             << ", " << *p_hamilt_sto->emax << "] Ry" << std::endl;
    }
    this->update_window(sigmain);
    this->under_resolved = false;
    // Under-resolved parameters must be reported, not silently accepted: resolving a
    //    Gaussian of width sigma over a range R needs about 0.5*R/sigma*sqrt(2 ln 1e6)
    //    Chebyshev orders, i.e. ~2.63*R/sigma.
    {
        const double span_ev = (*p_hamilt_sto->emax - *p_hamilt_sto->emin) * ModuleBase::Ry_to_eV;
        const double sigma_ev = std::fabs(sigmain);
        if (sigma_ev > 0.0 && span_ev > 0.0)
        {
            this->nche_needed = 2.63 * span_ev / sigma_ev;
            if (this->nche_needed > static_cast<double>(this->dos_nche))
            {
                this->under_resolved = true;
                std::ostringstream msg;
                msg << "dos_nche = " << this->dos_nche << " is too small: resolving dos_sigma = " << sigma_ev
                    << " eV over a range of " << span_ev << " eV needs about "
                    << static_cast<long long>(this->nche_needed) << " Chebyshev orders. Increase dos_nche, use a "
                       "larger dos_sigma; narrowing the output window does not reduce the expansion order required. The DOS written for this run is "
                       "marked as untrustworthy.";
                running_log << " WARNING: DOS: " << msg.str() << std::endl;
                std::cout << " WARNING: DOS: " << msg.str() << std::endl;
            }
        }
    }


    if (ModuleIO::dos_grid_too_coarse(de, sigmain))
    {
        running_log << " WARNING: DOS: dos_edelta_ev exceeds 3*dos_sigma; Gaussian peaks can fall between grid points. Reduce dos_edelta_ev.\n";
    }
    std::ofstream ofsdos;
    int ndos = int((emax - emin) / de) + 1;
    this->stofunc.sigma = sigmain / ModuleBase::Ry_to_eV;

    std::cout << "2. Dos:" << std::endl;
    int n10 = std::max(ndos / 10, 1);
    int percent = 10;
    std::vector<double> sto_dos(ndos);
    std::vector<double> ks_dos(ndos);
    std::vector<double> error(ndos);
    // Reuse coefficient/product storage and read the Gram matrix once per batch.
    const int batch_size = 32;
    std::vector<double> coefficients(dos_nche * batch_size);
    std::vector<double> products;
    if (this->method_sto == 2) { products.resize(dos_nche * batch_size); }
    for (int first = 0; first < ndos; first += batch_size)
    {
        const int count = std::min(batch_size, ndos - first);
        for (int column = 0; column < count; ++column)
        {
            this->stofunc.targ_e = (emin + (first + column) * de) / ModuleBase::Ry_to_eV;
            if (this->method_sto == 1)
            {
                std::function<double(double)> ngauss = std::bind(&Sto_Func<double>::ngauss, &this->stofunc, std::placeholders::_1);
                che.calcoef_real(ngauss);
            }
            else
            {
                std::function<double(double)> nroot_gauss = std::bind(&Sto_Func<double>::nroot_gauss, &this->stofunc, std::placeholders::_1);
                che.calcoef_real(nroot_gauss);
            }
            std::copy(che.coef_real, che.coef_real + dos_nche, coefficients.data() + column * dos_nche);
        }
        if (this->method_sto == 2)
        {
            BlasConnector::gemm_cm('N', 'N', dos_nche, count, dos_nche, 1.0,
                                   spolyv.data(), dos_nche, coefficients.data(), dos_nche,
                                   0.0, products.data(), dos_nche);
        }
        for (int column = 0; column < count; ++column)
        {
            const int ie = first + column;
            const double* coef = coefficients.data() + column * dos_nche;
            const double* moments = spolyv.data();
            if (this->method_sto == 2) { moments = products.data() + column * dos_nche; }
            const double tmpsto = BlasConnector::dot(dos_nche, coef, 1, moments, 1);
            double tmpks = 0;
            this->stofunc.targ_e = (emin + ie * de) / ModuleBase::Ry_to_eV;
            if (this->nbands_ks > 0)
            {
                for (int ik = 0; ik < nk; ++ik)
                {
                    double* en = &(this->p_elec->ekb(ik, 0));
                    for (int ib = 0; ib < this->nbands_ks; ++ib)
                    {
                        tmpks += this->stofunc.gauss(en[ib]) * p_kv->wk[ik] / 2;
                    }
                }
            }
            tmpks /= p_wfcpw->poolnproc;

            double tmperror = 0;
            if (this->method_sto == 1)
            {
                tmperror = coef[dos_nche - 1] * spolyv[dos_nche - 1];
            }
            else
            {
                const int norder = dos_nche;
                double last_coef = coef[norder - 1];
                double last_spolyv = spolyv[static_cast<size_t>(norder) * norder - 1];
                tmperror = last_coef
                           * (BlasConnector::dot(norder, coef, 1, spolyv.data() + static_cast<size_t>(norder) * (norder - 1), 1)
                              + BlasConnector::dot(norder, coef, 1, spolyv.data() + norder - 1, norder)
                              - last_coef * last_spolyv);
            }

            if (ie % n10 == n10 - 1)
            {
                std::cout << percent << "%"
                          << " ";
                percent += 10;
            }
            sto_dos[ie] = tmpsto;
            ks_dos[ie] = tmpks;
            error[ie] = tmperror;
        }
    }
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, ks_dos.data(), ndos, MPI_DOUBLE, MPI_SUM, INT_BGROUP);
    Parallel_Reduce::reduce_all(sto_dos.data(), ndos);
    Parallel_Reduce::reduce_all(error.data(), ndos);
    #endif
    if (rank == 0)
    {
        if (!ModuleBase::ensure_directory(out_dir))
        {
            ModuleBase::WARNING_QUIT("Sto_DOS::caldos", "Cannot create output directory: " + out_dir);
        }
        // Final-only output uses a fixed name in modes 0/1 and the ionic step in mode 2.
        std::string dosfile = out_dir + "dos_sdft";
        if (out_app_flag == 2)
        {
            dosfile += "g" + std::to_string(istep + 1);
        }
        dosfile += ".txt";
        ofsdos.open(dosfile.c_str());
        if (!ofsdos) { ModuleBase::WARNING_QUIT("Sto_DOS", "Cannot open DOS output file"); }
        ModuleIO::write_notice(running_log, "Stochastic DOS", dosfile);
        double maxerror = 0;
        double sum = 0;
        bool non_finite = false;
        double minimum_dos = std::numeric_limits<double>::infinity();

        ofsdos << ndos << " # number of points";
        if (this->under_resolved)
        {
            // The marker is part of the header line's comment so that existing readers,
            // which take the first field as the number of points, keep working.
            ofsdos << "  # WARNING: THIS DOS IS NOT TRUSTWORTHY: dos_nche = " << this->dos_nche
                   << " is too small (about " << static_cast<long long>(this->nche_needed)
                   << " orders are needed for this range/dos_sigma)";
        }
        ofsdos << std::endl;
        ofsdos << "#" << std::setw(19) << "energy(eV)"
            << std::setw(20) << "dos(eV^-1)" << std::setw(20) << "sum"
            << std::setw(20) << "error(eV^-1)" << std::endl;
        for (int ie = 0; ie < ndos; ++ie)
        {
            double tmperror = 2.0 * std::abs(error[ie]) / ModuleBase::Ry_to_eV;
            if (maxerror < tmperror)
            {
                maxerror = tmperror;
            }
            double dos = 2.0 * (ks_dos[ie] + sto_dos[ie]) / ModuleBase::Ry_to_eV;
            if (!std::isfinite(dos))
            {
                non_finite = true;
            }
            minimum_dos = std::min(minimum_dos, dos);
            sum += dos;
            ofsdos << std::setw(20) << emin + ie * de << std::setw(20) << dos << std::setw(20) << sum * de
                   << std::setw(20) << tmperror << std::endl;
        }
        std::cout << std::endl;
        std::cout << "Finish DOS" << std::endl;
        if (ModuleIO::dos_has_visible_negative_values(minimum_dos))
        {
            running_log << " WARNING: DOS: visible negative values; increase dos_nche or dos_sigma. Minimum DOS = "
                             << minimum_dos << " eV^-1\n";
        }
        if (non_finite)
        {
            running_log << " WARNING: DOS: the curve contains non-finite values: "
                                    "dos_nche = " << this->dos_nche
                                 << "; check the spectral interval and expansion convergence"
                                 << std::endl;
        }
        std::cout << std::scientific << "DOS max absolute Chebyshev Error: " << maxerror << std::endl;
        ofsdos.close();
        if (!ofsdos) { ModuleBase::WARNING_QUIT("Sto_DOS", "Cannot write DOS output file"); }
    }
    ModuleBase::timer::end("Sto_DOS", "caldos");
    return;
}

template class Sto_DOS<double, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class Sto_DOS<double, base_device::DEVICE_GPU>;
#endif
