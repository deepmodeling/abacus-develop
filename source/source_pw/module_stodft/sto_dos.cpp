#include "sto_dos.h"

#include "source_base/fs_compat.h"
#include "source_base/module_out/filename.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_io/module_parameter/parameter.h"
#include "sto_tool.h"
#include "sto_dos_lanczos.h"
#include <utility>
#include <sstream>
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
    this->nbands_ks = PARAM.globalv.nbands_l; // KS states owned by this band group.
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
                                           const double& dos_scale)
{
    this->dos_nche = dos_nche;
    const double trial_min = std::min(emin_sto, *p_hamilt_sto->emin);
    const double trial_max = std::max(emax_sto, *p_hamilt_sto->emax);
    if (this->method_sto == 1)
    {
        check_che_op<FPTYPE, Device>()(
            this->dos_nche,
            trial_min,
            trial_max,
            this->nbands_sto,
            this->p_kv,
            reinterpret_cast<Stochastic_WF<std::complex<FPTYPE>, Device>*>(this->p_stowf),
            reinterpret_cast<StoHamiltPW<std::complex<FPTYPE>, Device>*>(this->p_hamilt_sto));
    }
    else
    {
        // Physical Lanczos uses H itself, not a normalized recurrence.
        // Keep the valid SCF interval as a proposal for automatic output.
        *p_hamilt_sto->emin = trial_min;
        *p_hamilt_sto->emax = trial_max;
    }
    this->set_emin = dos_setemin;
    this->set_emax = dos_setemax;
    this->scale = dos_scale;
    if (set_emin) { this->emin = dos_emin_ev; }
    if (set_emax) { this->emax = dos_emax_ev; }
    if (nbands_ks > 0)
    {
        double ks_min = std::numeric_limits<double>::infinity();
        double ks_max = -std::numeric_limits<double>::infinity();
        for (int ik = 0; ik < p_kv->get_nks(); ++ik)
        {
            for (int ib = 0; ib < this->nbands_ks; ++ib)
            {
                ks_min = std::min(ks_min, this->p_elec->ekb(ik, ib));
                ks_max = std::max(ks_max, this->p_elec->ekb(ik, ib));
            }
        }
#ifdef __MPI
        Parallel_Reduce::reduce_min(ks_min);
        Parallel_Reduce::reduce_max(ks_max);
#endif
        if (ks_min < *p_hamilt_sto->emin) { *p_hamilt_sto->emin = ks_min - 2.0; }
        if (ks_max > *p_hamilt_sto->emax) { *p_hamilt_sto->emax = ks_max + 2.0; }
    }
    update_output_range();
}

template <typename FPTYPE, typename Device>
void Sto_DOS<FPTYPE, Device>::update_output_range()
{
    if (!set_emin) { this->emin = *p_hamilt_sto->emin * ModuleBase::Ry_to_eV; }
    if (!set_emax) { this->emax = *p_hamilt_sto->emax * ModuleBase::Ry_to_eV; }
    if (!set_emax && !set_emin)
    {
        const double delta = (emax - emin) * scale / 2;
        this->emax += delta;
        this->emin -= delta;
    }
}

template <typename FPTYPE, typename Device>
void Sto_DOS<FPTYPE, Device>::caldos(const double sigmain, const double de, const int npart,
                                     const std::string& out_dir, const int istep, const int out_app_flag)
{
    ModuleBase::TITLE("Sto_DOS", "caldos");
    ModuleBase::timer::start("Sto_DOS", "caldos");
    std::cout << "=========================" << std::endl;
    std::cout << "###Calculating Dos....###" << std::endl;
    std::cout << "=========================" << std::endl;
    const bool writer = GlobalV::MY_RANK == 0;
    const int pool_size = GlobalV::NPROC_IN_POOL;
    const bool all_ks_run = PARAM.globalv.all_ks_run;
    std::ofstream& log = GlobalV::ofs_running;
    if (this->method_sto == 2)
    {
        if (dos_nche < 1)
        {
            ModuleBase::WARNING_QUIT("Sto_DOS", "The DOS expansion order should be at least 1!");
        }
        caldos_lanczos(sigmain, de, npart, out_dir, istep, out_app_flag, writer, pool_size, all_ks_run, log);
        ModuleBase::timer::end("Sto_DOS", "caldos");
        return;
    }
    ModuleBase::Chebyshev<double> che(dos_nche);
    const int nk = p_kv->get_nks();
    const int npwx = p_wfcpw->npwk_max;
    std::vector<double> spolyv(dos_nche, 0);
    ModuleBase::timer::start("Sto_DOS", "Tracepoly");
    std::cout << "1. TracepolyA:" << std::endl;
    double padding;
    do
    {
        padding = 0;
        const double radius = (*p_hamilt_sto->emax - *p_hamilt_sto->emin) / 2;
        std::fill(spolyv.begin(), spolyv.end(), 0.0);
        for (int ik = 0; ik < nk; ik++)
        {
            std::cout << "ik: " << ik + 1 << std::endl;
            if (nk > 1)
            {
                this->p_hamilt->updateHk(ik);
            }
            const int npw = p_kv->ngk[ik];
            const int nchipk = this->p_stowf->nchip[ik];
            if (nchipk == 0) { continue; }

            std::complex<double>* pchi;
            if (nbands_ks > 0)
            {
                p_stowf->chiortho->fix_k(ik);
                pchi = p_stowf->chiortho->get_pointer();
            }
            else
            {
                p_stowf->chi0->fix_k(ik);
                pchi = p_stowf->chi0->get_pointer();
            }
            const std::function<void(std::complex<double>*, std::complex<double>*, const int)> hchi_norm
                = std::bind(&StoHamiltPW<std::complex<double>>::hPsi_norm,
                                       p_hamilt_sto,
                                       std::placeholders::_1,
                                       std::placeholders::_2,
                                       std::placeholders::_3);
            const double local = che.tracepolyA_checked(hchi_norm, pchi, npw, npwx, nchipk, radius, 2.0);
            padding = std::max(padding, local);
            if (local > 0) { continue; }
            for (int i = 0; i < dos_nche; ++i)
            {
                spolyv[i] += che.polytrace[i] * p_kv->wk[ik] / 2;
            }
        }
#ifdef __MPI
        Parallel_Reduce::reduce_max(padding);
#endif
        if (padding > 0)
        {
            *p_hamilt_sto->emin -= padding;
            *p_hamilt_sto->emax += padding;
            log << "New Emax " << *p_hamilt_sto->emax << " Ry; new Emin "
                                << *p_hamilt_sto->emin << " Ry (actual DOS recurrence)" << std::endl;
        }
    } while (padding > 0);
    update_output_range();

    const int ndos = int((emax - emin) / de) + 1;
    this->stofunc.sigma = sigmain / ModuleBase::Ry_to_eV;
    ModuleBase::timer::end("Sto_DOS", "Tracepoly");
    std::cout << "2. Dos:" << std::endl;
    ModuleBase::timer::start("Sto_DOS", "DOS Loop");
    int n10 = ndos / 10;
    int percent = 10;
    std::vector<double> sto_dos(ndos);
    std::vector<double> ks_dos(ndos);
    std::vector<double> error(ndos);
    for (int ie = 0; ie < ndos; ++ie)
    {
        double tmpks = 0;
        this->stofunc.targ_e = (emin + ie * de) / ModuleBase::Ry_to_eV;
        const std::function<double(double)> ngauss = std::bind(&Sto_Func<double>::ngauss, &this->stofunc, std::placeholders::_1);
        che.calcoef_real(ngauss);
        const double tmpsto = BlasConnector::dot(dos_nche, che.coef_real, 1, spolyv.data(), 1);
        if (nbands_ks > 0)
        {
            for (int ik = 0; ik < nk; ++ik)
            {
                double* en = &(this->p_elec->ekb(ik, 0));
                for (int ib = 0; ib < nbands_ks; ++ib)
                {
                    tmpks += this->stofunc.gauss(en[ib]) * p_kv->wk[ik] / 2;
                }
            }
        }
        tmpks /= pool_size;

        const double tmperror = che.coef_real[dos_nche - 1] * spolyv[dos_nche - 1];

        if (n10 > 0 && ie % n10 == n10 - 1)
        {
            std::cout << percent << "%"
                      << " ";
            percent += 10;
        }
        sto_dos[ie] = tmpsto;
        ks_dos[ie] = tmpks;
        error[ie] = tmperror;
    }
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, ks_dos.data(), ndos, MPI_DOUBLE, MPI_SUM, INT_BGROUP);
    if (all_ks_run) { MPI_Allreduce(MPI_IN_PLACE, ks_dos.data(), ndos, MPI_DOUBLE, MPI_SUM, BP_WORLD); }
    Parallel_Reduce::reduce_all(sto_dos.data(), ndos);
    Parallel_Reduce::reduce_all(error.data(), ndos);
 #endif
    if (writer)
    {
        for (int ie = 0; ie < ndos; ++ie)
        {
            sto_dos[ie] = 2.0 * (ks_dos[ie] + sto_dos[ie]) / ModuleBase::Ry_to_eV;
            error[ie] = 2.0 * std::abs(error[ie]) / ModuleBase::Ry_to_eV;
        }
        write_dos(sto_dos, error, de, out_dir, istep, out_app_flag, nullptr);
    }
    ModuleBase::timer::end("Sto_DOS", "DOS Loop");
    ModuleBase::timer::end("Sto_DOS", "caldos");
}
template <typename FPTYPE, typename Device>
void Sto_DOS<FPTYPE, Device>::caldos_lanczos(double sigma, double de, int npart, const std::string& out_dir,
                                             int istep, int out_app_flag, bool writer, int pool_size,
                                             bool all_ks_run, std::ofstream& log)
{
    using Complex = std::complex<double>;
    using Sto_DOS_Lanczos::Spectrum;
    const int nk = p_kv->get_nks();
    const int npwx = p_wfcpw->npwk_max;
    Spectrum spectrum, previous;
    long double stochastic_mass = 0;
    long double single_order_variation = 0;
    int steps = 0;

    ModuleBase::timer::start("Sto_DOS", "Tracepoly");
    std::cout << "1. Physical-H Lanczos:" << std::endl;
    for (int ik = 0; ik < nk; ++ik)
    {
        const int nchip = p_stowf->nchip[ik];
        const int npw = p_kv->ngk[ik];
        const double kweight = p_kv->wk[ik];
        if (nchip == 0 || kweight == 0) { continue; }
        if (nk > 1) { p_hamilt->updateHk(ik); }
        psi::Psi<Complex, base_device::DEVICE_CPU>* chi = nbands_ks > 0 ? p_stowf->chiortho : p_stowf->chi0;
        chi->fix_k(ik);
        const Complex* src = chi->get_pointer();
        // Each orbital defines its own positive spectral measure. Batching
        // affects only the work arrays, never the order or nodes of a chain.
        for (int part = 0; part < std::min(npart, nchip); ++part)
        {
            const int rem = nchip % npart;
            const int count = nchip / npart + (part < rem);
            if (count == 0) { continue; }
            const int first = part * (nchip / npart) + std::min(part, rem);
            std::vector<Complex> q(static_cast<size_t>(count) * npwx);
            for (int col = 0; col < count; ++col)
            {
                const Complex* in = src + static_cast<size_t>(first + col) * npwx;
                std::copy(in, in + npw, q.begin() + static_cast<size_t>(col) * npwx);
            }
            const std::function<void(const std::vector<Complex>&, std::vector<Complex>&)> apply = [&](const std::vector<Complex>& x, std::vector<Complex>& y)
            {
                std::fill(y.begin(), y.end(), Complex{});
                p_hamilt_sto->hPsi(x.data(), y.data(), count);
                for (int col = 0; col < count; ++col)
                {
                    const size_t start = static_cast<size_t>(col) * npwx;
                    std::fill(y.begin() + start + npw, y.begin() + start + npwx, Complex{});
                }
            };
            const std::function<void(const std::vector<Complex>&, const std::vector<Complex>&,
                                     std::vector<double>&, bool)> dot
                = [&](const std::vector<Complex>& x, const std::vector<Complex>& y,
                      std::vector<double>& products, bool with_norm)
            {
                products.resize(with_norm ? 2 * count : count);
                for (int col = 0; col < count; ++col)
                {
                    const size_t start = static_cast<size_t>(col) * npwx;
                    const double* xv = npw == 0 ? nullptr : reinterpret_cast<const double*>(x.data() + start);
                    const double* yv = npw == 0 ? nullptr : reinterpret_cast<const double*>(y.data() + start);
                    products[col] = npw == 0 ? 0. : BlasConnector::dot(2 * npw, xv, 1, yv, 1);
                    if (with_norm)
                    {
                        products[count + col] = npw == 0 ? 0. : BlasConnector::dot(2 * npw, xv, 1, xv, 1);
                    }
                }
#ifdef __MPI
                Parallel_Reduce::reduce_pool(products.data(), static_cast<int>(products.size()));
#endif
            };
            const std::vector<Sto_DOS_Lanczos::DOSMeasure> measures = Sto_DOS_Lanczos::calculate_batch(std::move(q), npwx, count, dos_nche,
                                                                   kweight, apply, dot);
            // A pooled orbital is distributed over PW ranks, not duplicated
            // physical spectral contributions. Use one pool representative.
            if (GlobalV::RANK_IN_POOL == 0)
            {
                for (const Sto_DOS_Lanczos::DOSMeasure& measure : measures)
                {
                    spectrum.append(measure.spectrum);
                    previous.append(measure.previous);
                    stochastic_mass += measure.mass;
                    if (dos_nche == 1) { single_order_variation += std::abs(measure.mass) * measure.first_residual; }
                    steps = std::max(steps, measure.steps);
                }
            }
        }
    }
    double low = std::numeric_limits<double>::infinity();
    double high = -low;
    for (double energy : spectrum.energies)
    {
        low = std::min(low, energy / ModuleBase::Ry_to_eV);
        high = std::max(high, energy / ModuleBase::Ry_to_eV);
    }
#ifdef __MPI
    Parallel_Reduce::reduce_min(low);
    Parallel_Reduce::reduce_max(high);
    Parallel_Reduce::reduce_max(steps);
#endif
    if (low < *p_hamilt_sto->emin) { *p_hamilt_sto->emin = low - 2.; }
    if (high > *p_hamilt_sto->emax) { *p_hamilt_sto->emax = high + 2.; }
    update_output_range();
    if (writer)
    {
        log << "New Emax " << *p_hamilt_sto->emax << " Ry; new Emin "
                             << *p_hamilt_sto->emin << " Ry (physical DOS observed bounds)" << std::endl;
    }
    ModuleBase::timer::end("Sto_DOS", "Tracepoly");
    ModuleBase::timer::start("Sto_DOS", "DOS Loop");
    std::cout << "2. Dos:" << std::endl;
    // Match SCF KS ownership: local states; replicated groups are not summed.
    Spectrum ks;
    long double ks_weight = 0;
    for (int ik = 0; ik < nk; ++ik)
    {
        const long double weight = static_cast<long double>(p_kv->wk[ik]) / pool_size;
        for (int ib = 0; ib < nbands_ks; ++ib)
        {
            ks.energies.push_back(p_elec->ekb(ik, ib) * ModuleBase::Ry_to_eV);
            ks.weights.push_back(weight);
            ks_weight += weight;
        }
    }
    const int ndos = int((emax - emin) / de) + 1;
    std::vector<double> stodos(ndos), dos(ndos), error(ndos);
    for (int ie = 0; ie < ndos; ++ie)
    {
        const double energy = emin + ie * de;
        dos[ie] = ks.density(energy, sigma);
        stodos[ie] = spectrum.density(energy, sigma);
        if (dos_nche > 1) { error[ie] = stodos[ie] - previous.density(energy, sigma); }
    }
    long double ks_totals[3] = {ks_weight, ks.integral(emin, emax, sigma), ks.first_moment()};
    long double stochastic_totals[5] = {stochastic_mass, spectrum.total_weight(), spectrum.integral(emin, emax, sigma),
                                       single_order_variation, spectrum.first_moment()};
#ifdef __MPI
    MPI_Allreduce(MPI_IN_PLACE, dos.data(), ndos, MPI_DOUBLE, MPI_SUM, INT_BGROUP);
    MPI_Allreduce(MPI_IN_PLACE, ks_totals, 3, MPI_LONG_DOUBLE, MPI_SUM, INT_BGROUP);
    if (all_ks_run)
    {
        MPI_Allreduce(MPI_IN_PLACE, dos.data(), ndos, MPI_DOUBLE, MPI_SUM, BP_WORLD);
        MPI_Allreduce(MPI_IN_PLACE, ks_totals, 3, MPI_LONG_DOUBLE, MPI_SUM, BP_WORLD);
    }
    MPI_Allreduce(MPI_IN_PLACE, stochastic_totals, 5, MPI_LONG_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    Parallel_Reduce::reduce_all(stodos.data(), ndos);
    if (dos_nche > 1) { Parallel_Reduce::reduce_all(error.data(), ndos); }
#endif
    if (writer)
    {
        const double bound = static_cast<double>(Sto_DOS_Lanczos::single_order_bound(stochastic_totals[3], sigma));
        for (int ie = 0; ie < ndos; ++ie)
        {
            dos[ie] += stodos[ie];
            error[ie] = dos_nche > 1 ? std::abs(error[ie]) : bound;
        }
        const char* estimate = steps == 0 ? "no stochastic contribution"
                             : dos_nche == 1 ? "single-order Gaussian Lipschitz bound"
                                              : "Lanczos successive-requested-order difference";
        const double sampled = write_dos(dos, error, de, out_dir, istep, out_app_flag, estimate);
        // Preserve the sampled file sum. Report the distinct continuous
        // integrals of the physical Gaussian measure with full precision.
        std::ostringstream diagnostics;
        diagnostics << std::setprecision(17)
                    << "DOS physical Lanczos maximum chain steps: " << steps << '\n'
                    << "DOS input trace plus KS weight: " << stochastic_totals[0] + ks_totals[0] << '\n'
                    << "DOS continuous full-axis state weight: " << stochastic_totals[1] + ks_totals[0] << '\n'
                    << "DOS continuous energy first moment (eV * states): " << stochastic_totals[4] + ks_totals[2] << '\n'
                    << "DOS continuous physical-window integral [" << emin << ", " << emax << "] eV: "
                    << stochastic_totals[2] + ks_totals[1] << '\n'
                    << "DOS sampled cumulative (file sum): " << sampled << '\n'
                    << "DOS error column: " << estimate << " (eV^-1)\n";
        std::cout << diagnostics.str();
        log << diagnostics.str();
    }
    ModuleBase::timer::end("Sto_DOS", "DOS Loop");
}

template <typename FPTYPE, typename Device>
double Sto_DOS<FPTYPE, Device>::write_dos(const std::vector<double>& dos, const std::vector<double>& error,
                                           double de, const std::string& out_dir, int istep, int out_app_flag,
                                           const char* estimate)
{
    const int ndos = static_cast<int>(dos.size());
    if (!ModuleBase::ensure_directory(out_dir))
    {
        ModuleBase::WARNING("Sto_DOS::caldos", "Cannot create output directory: " + out_dir);
    }
    // Modes 0 and 1 reuse the fixed name (this final-only output writes once),
    // while mode 2 embeds the ionic step like the other DOS files.
    const std::vector<int> no_k;
    // The stochastic DOS is a single spin-degenerate, k-point-free text
    // file, so every optional filename field is passed explicitly.
    const int dos_ik_local = -1;
    const int dos_nspin = 1;
    const int dos_nkstot = 1;
    const int dos_out_type = 1;
    const bool dos_gamma_only = false;
    const int dos_iter = -1;
    const int dos_band = 0;
    const std::string dos_component = "";
    const int dos_band_group = 0;
    const std::string dos_variant = "sdft";
    const int dos_spin = 0;
    const std::string dosfile = ModuleIO::filename_output(
        out_dir, "dos", "", dos_ik_local, no_k, dos_nspin, dos_nkstot,
        dos_out_type, out_app_flag, dos_gamma_only, istep, dos_iter,
        dos_band, dos_component, dos_band_group, dos_variant, dos_spin);
    std::ofstream ofsdos(dosfile.c_str());
    if (!ofsdos.is_open())
    {
        ModuleBase::WARNING("Sto_DOS::caldos", "Cannot open DOS file: " + dosfile);
    }
    double maxerror = 0;
    double sum = 0;

    ofsdos << ndos << " # number of points" << std::endl;
    ofsdos << "#" << std::setw(19) << "energy(eV)"
        << std::setw(20) << "dos(eV^-1)" << std::setw(20) << "sum"
        << std::setw(20) << "error(eV^-1)" << std::endl;
    for (int ie = 0; ie < ndos; ++ie)
    {
        const double tmperror = error[ie];
        maxerror = std::max(maxerror, tmperror);
        const double density = dos[ie];
        sum += density;
        ofsdos << std::setw(20) << emin + ie * de << std::setw(20) << density << std::setw(20) << sum * de
               << std::setw(20) << tmperror << std::endl;
    }
    ofsdos.close();
    if (ofsdos.fail())
    {
        ModuleBase::WARNING("Sto_DOS::caldos", "Failed writing DOS file: " + dosfile);
    }
    std::cout << "\nFinish DOS" << std::endl;
    std::cout << std::scientific << "DOS max absolute Chebyshev Error: " << maxerror;
    if (estimate) { std::cout << " (legacy label; " << estimate << ")"; }
    std::cout << std::endl;
    return sum * de;
}

template class Sto_DOS<double, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class Sto_DOS<double, base_device::DEVICE_GPU>;
#endif
