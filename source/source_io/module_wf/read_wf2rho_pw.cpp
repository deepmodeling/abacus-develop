#include "source_io/module_wf/read_wf2rho_pw.h"

#include "source_base/module_container/ATen/core/tensor_reserve.h"
#include "source_base/module_device/memory_op.h"
#include "source_base/module_out/filename.h"
#include "source_base/timer.h"
#include "source_estate/kernels/elecstate_op.h"
#include "source_estate/module_charge/chg_parallel.h"
#include "source_estate/module_charge/chg_symm.h"
#include "source_io/module_parameter/parameter.h"
#include "source_io/module_wf/read_wfc_pw.h"

#include <algorithm>
#include <type_traits>

namespace
{
// File coefficients and the accumulated charge are double precision. Match the transform to the PW FFT plan.
template <typename Real, typename Device>
void add_k_density(
    const ModulePW::PW_Basis_K &basis,
    int ik,
    int spin,
    int npol,
    const ModuleBase::ComplexMatrix &wfc,
    const double *weights,
    std::complex<double> *wave,
    ct::Tensor *fft,
    ct::Tensor *staging,
    double **rho)
{
    using CPU = base_device::DEVICE_CPU;
    using Complex = std::complex<Real>;
    using Wide = std::complex<double>;
    constexpr bool cpu = std::is_same<Device, CPU>::value;
    constexpr bool single = std::is_same<Real, float>::value;
    const int nrxx = basis.nrxx;
    const int npw = basis.npwk[ik];
    const Device *ctx = nullptr;
    const CPU *host = nullptr;
    Complex *coeff = nullptr;
    Complex *values = nullptr;
    Complex *buffer = nullptr;
    if (single || !cpu)
    {
        ct::reserve_buffer<Complex, Device>(fft, static_cast<int64_t>(basis.npwk_max) + nrxx);
        coeff = fft->data<Complex>();
        values = coeff + basis.npwk_max;
    }
    if (single && !cpu)
    {
        // Share host storage between upload and download so both transfers use the FFT precision.
        ct::reserve_buffer<Complex, CPU>(staging, std::max(basis.npwk_max, nrxx));
        buffer = staging->data<Complex>();
    }

    for (int ib = 0; ib < wfc.nr; ++ib)
    {
        const double weight = weights[ib] / basis.omega;
        if (weight == 0.0)
        {
            continue;
        }
        for (int pol = 0; pol < npol; ++pol)
        {
            const Wide *input = &wfc(ib, pol * basis.npwk_max);
            Wide *output = wave + pol * nrxx;
            if (cpu && !single)
            {
                basis.recip2real(input, output, ik);
                continue;
            }
            if (single && !cpu)
            {
                base_device::memory::cast_memory_op<Complex, Wide, CPU, CPU>()(buffer, input, npw);
                base_device::memory::synchronize_memory_op<Complex, Device, CPU>()(coeff, buffer, npw);
                basis.recip_to_real(ctx, coeff, values, ik);
                base_device::memory::synchronize_memory_op<Complex, CPU, Device>()(buffer, values, nrxx);
                base_device::memory::cast_memory_op<Wide, Complex, CPU, CPU>()(output, buffer, nrxx);
            }
            else
            {
                base_device::memory::cast_memory_op<Complex, Wide, Device, CPU>()(coeff, input, npw);
                basis.recip_to_real(ctx, coeff, values, ik);
                base_device::memory::cast_memory_op<Wide, Complex, CPU, Device>()(output, values, nrxx);
            }
        }
        if (npol == 2)
        {
            elecstate::elecstate_pw_op<double, CPU>()(
                host, PARAM.globalv.domag, PARAM.globalv.domag_z, nrxx, nrxx, weight, rho, wave, wave + nrxx);
        }
        else
        {
            elecstate::elecstate_pw_op<double, CPU>()(host, spin, nrxx, nrxx, weight, rho, wave);
        }
    }
}
} // namespace

template <typename Device>
void ModuleIO::read_wf2rho_pw_impl(
    const ModulePW::PW_Basis_K *pw_wfc,
    ModuleSymmetry::Symmetry &symm,
    Charge &chg,
    const std::string &readin_dir,
    const int kpar,
    const int my_pool,
    const int my_rank,
    const int nproc_in_pool,
    const int rank_in_pool,
    const int nbands,
    const int nspin,
    const int npol,
    const int nkstot,
    const std::vector<int> &ik2iktot,
    const std::vector<int> &isk,
    std::ofstream &ofs_running)
{
    ModuleBase::TITLE("ModuleIO", "read_wf2rho_pw");
    ModuleBase::timer::start("ModuleIO", "read_wf2rho_pw");

    ofs_running << " READING WAVE FUNCTIONS" << std::endl;
    ofs_running << " >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>" << std::endl;
    ofs_running << " |                                                                    |" << std::endl;
    ofs_running << " | Reading electronic wave functions in plane wave basis set and      |" << std::endl;
    ofs_running << " | evaluate charge density based on these wave functions              |" << std::endl;
    ofs_running << " |                                                                    |" << std::endl;
    ofs_running << " <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<" << std::endl;

    assert(kpar >= 1);
    assert(my_pool >= 0);
    assert(my_rank >= 0);
    assert(nbands > 0);
    assert(nspin > 0);
    assert(npol == 1 || npol == 2);

    const int nrxx = pw_wfc->nrxx;
    assert(nrxx >= 0);

    for (int is = 0; is < nspin; ++is)
    {
        ModuleBase::GlobalFunc::ZEROS(chg.rho[is], nrxx);
    }

    const int ng_npol = pw_wfc->npwk_max * npol;

    ModuleBase::ComplexMatrix wfc_tmp(nbands, ng_npol);
    std::vector<std::complex<double>> wave(static_cast<size_t>(npol) * nrxx);
    ct::Tensor fft;
    ct::Tensor staging;
    using AddDensity = decltype(&add_k_density<double, Device>);
    const AddDensity add_density =
        pw_wfc->get_precision() == "single" ? add_k_density<float, Device> : add_k_density<double, Device>;

    // read occupation numbers
    ModuleBase::matrix wg_tmp(nkstot, nbands);
    if (my_rank == 0)
    {
        std::string filename = readin_dir + "eig.txt";
        std::ifstream ifs(filename);

        if (!ifs)
        {
            std::stringstream sss;
            sss << "Cannot find file " << filename;
            ModuleBase::WARNING_QUIT("ModuleIO::read_wf2rho_pw", sss.str());
        }
        else
        {
            ofs_running << " Find file containing weights of wave function: " << filename << std::endl;
        }

        std::string useless;
        getline(ifs, useless);
        getline(ifs, useless);
        for (int ik_tot = 0; ik_tot < nkstot; ++ik_tot)
        {
            ifs >> useless;
            getline(ifs, useless);
            for (int ib = 0; ib < nbands; ++ib)
            {
                ifs >> useless >> useless >> wg_tmp(ik_tot, ib);
            }
        }
    }

#ifdef __MPI
    MPI_Bcast(wg_tmp.c, nkstot * nbands, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif

    for (int ik = 0; ik < pw_wfc->nks; ++ik)
    {
        int is = 0;
        if (nspin == 2)
        {
            is = isk[ik];
        }
        const int ikstot = ik2iktot[ik];

        // mohan add 2025-05-17
        // .dat file
        // NOTE: reads the fixed-name binary file from its first frame. Files
        // accumulated across ionic steps under out_app_flag == 1 hold one
        // frame per step (MD trajectories); only the first frame is seen
        // here, so use out_app_flag = 2 (per-step files) when the charge
        // density of a specific step is to be reconstructed.
        const int out_type = 2;
        const int out_app_flag = 0;
        const bool gamma_only = false;
        const int istep = -1;
        // The wavefunction file holds every band and both components, so the
        // optional blocks are switched off explicitly.
        const int band = 0;
        const std::string component = "";
        const int band_group = 0;
        const std::string variant = "";
        const int spin = 0;

        std::string fn = filename_output(
            readin_dir, "wf", "pw", ik, ik2iktot, nspin, nkstot, out_type, out_app_flag, gamma_only, istep, -1, band,
            component, band_group, variant, spin);

        ofs_running << " Reading wave function from file: " << fn << std::endl;

        ModuleIO::read_wfc_pw(fn, pw_wfc, rank_in_pool, nproc_in_pool, nbands, npol, ik, ikstot, nkstot, wfc_tmp);

        add_density(*pw_wfc, ik, is, npol, wfc_tmp, &wg_tmp(ikstot, 0), wave.data(), &fft, &staging, chg.rho);
    }

#ifdef __MPI
    for (int is = 0; is < nspin; ++is)
    {
        module_charge::reduce_diff_pools(chg.rho[is], chg, kpar, PARAM.globalv.all_ks_run, PARAM.inp.bndpar);
    }
#endif

    // Since rho is calculated by psi^2, it is not symmetric. We need to rearrange it.
    for (int is = 0; is < nspin; is++)
    {
        module_charge::cal_rhog_symm(is, chg, chg.rhopw, symm);
    }

    ModuleBase::timer::end("ModuleIO", "read_wf2rho_pw");
}

void ModuleIO::read_wf2rho_pw(
    const ModulePW::PW_Basis_K *pw_wfc,
    ModuleSymmetry::Symmetry &symm,
    Charge &chg,
    const std::string &readin_dir,
    const int kpar,
    const int my_pool,
    const int my_rank,
    const int nproc_in_pool,
    const int rank_in_pool,
    const int nbands,
    const int nspin,
    const int npol,
    const int nkstot,
    const std::vector<int> &ik2iktot,
    const std::vector<int> &isk,
    std::ofstream &ofs_running)
{
#if defined(__CUDA) || defined(__ROCM)
    if (pw_wfc->get_device() == "gpu")
    {
        read_wf2rho_pw_impl<base_device::DEVICE_GPU>(
            pw_wfc, symm, chg, readin_dir, kpar, my_pool, my_rank, nproc_in_pool, rank_in_pool, nbands, nspin, npol,
            nkstot, ik2iktot, isk, ofs_running);
        return;
    }
#endif
    read_wf2rho_pw_impl<base_device::DEVICE_CPU>(
        pw_wfc, symm, chg, readin_dir, kpar, my_pool, my_rank, nproc_in_pool, rank_in_pool, nbands, nspin, npol, nkstot,
        ik2iktot, isk, ofs_running);
}

template void ModuleIO::read_wf2rho_pw_impl<base_device::DEVICE_CPU>(
    const ModulePW::PW_Basis_K *pw_wfc,
    ModuleSymmetry::Symmetry &symm,
    Charge &chg,
    const std::string &readin_dir,
    const int kpar,
    const int my_pool,
    const int my_rank,
    const int nproc_in_pool,
    const int rank_in_pool,
    const int nbands,
    const int nspin,
    const int npol,
    const int nkstot,
    const std::vector<int> &ik2iktot,
    const std::vector<int> &isk,
    std::ofstream &ofs_running);
#if defined(__CUDA) || defined(__ROCM)
template void ModuleIO::read_wf2rho_pw_impl<base_device::DEVICE_GPU>(
    const ModulePW::PW_Basis_K *pw_wfc,
    ModuleSymmetry::Symmetry &symm,
    Charge &chg,
    const std::string &readin_dir,
    const int kpar,
    const int my_pool,
    const int my_rank,
    const int nproc_in_pool,
    const int rank_in_pool,
    const int nbands,
    const int nspin,
    const int npol,
    const int nkstot,
    const std::vector<int> &ik2iktot,
    const std::vector<int> &isk,
    std::ofstream &ofs_running);
#endif
