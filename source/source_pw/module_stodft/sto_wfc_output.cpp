#include "sto_wfc_output.h"

#include "source_base/fs_compat.h"
#include "source_base/tool_quit.h"
#include "source_io/module_wf/write_wfc_pw.h"
#include <algorithm>

namespace ModuleIO
{
namespace
{
// SDFT/MDFT dumps once per selected ionic step, after the last electronic
// iteration, so the e block never enters the file name.
const int no_elec_step = -1;

// The dump is an inspection sample, not the full stochastic basis: both the raw
// orbitals of pure SDFT and the orthogonalized orbitals of MDFT keep the same
// row cap, so neither mode silently writes a larger sample than the other.
const int max_dumped_rows = 2;

void write_selected(const OutputContext& output, const Input_para& input,
                    const K_Vectors& kv, const ModulePW::PW_Basis_K& basis,
                    const psi::Psi<std::complex<double>>& source, const int rows,
                    const int istep, const int append_step, const int band_group,
                    const std::string& variant)
{
    const int npol = source.get_npol();
    write_wfc_pw(istep, no_elec_step, append_step, input.kpar, output.pool, output.rank, rows,
                 input.nspin, npol, basis.poolrank, basis.poolnproc, input.out_wfc_pw,
                 input.out_app_flag, input.ecutwfc, output.wavefunction_directory, source, kv, &basis,
                 output.log, variant, band_group);
}

template <typename T, typename Device>
void write_selected(const OutputContext& output, const Input_para& input,
                    const K_Vectors& kv, const ModulePW::PW_Basis_K& basis,
                    const psi::Psi<T, Device>& source, const int rows,
                    const int istep, const int append_step, const int band_group,
                    const std::string& variant)
{
    const int nks = kv.get_nks();
    const int stride = source.get_nbasis();
    psi::Psi<std::complex<double>> host(nks, rows, stride, kv.ngk, true);
    // Transfer only the selected rows. Empty groups still enter the shared
    // writer's collectives and produce a zero-band header.
    if (rows > 0)
    {
        const size_t count = static_cast<size_t>(rows) * stride;
        for (int ik = 0; ik < nks; ++ik)
        {
            source.fix_k(ik);
            host.fix_k(ik);
            std::complex<double>* destination = host.get_pointer();
            const T* origin = source.get_pointer();
            base_device::memory::cast_memory_op<std::complex<double>, T, base_device::DEVICE_CPU, Device>()(
                destination, origin, count);
        }
    }
    write_selected(output, input, kv, basis, host, rows, istep, append_step, band_group, variant);
}
}

template <typename T, typename Device>
void write_sto_wfc(const OutputContext& output, const Input_para& input,
                   const K_Vectors& kv, const ModulePW::PW_Basis_K& basis,
                   const psi::Psi<T, Device>& ks,
                   const Stochastic_WF<T, Device>& stochastic,
                   const int istep, const int append_step)
{
    if (!ModuleBase::ensure_directory(output.wavefunction_directory))
    {
        ModuleBase::WARNING_QUIT("write_sto_wfc", "Cannot create wavefunction output directory");
    }
    int stochastic_rows = 0;
    if (stochastic.nchip_max > 0)
    {
        int* end = stochastic.nchip + kv.get_nks();
        stochastic_rows = *std::min_element(stochastic.nchip, end);
    }
    // Only bndpar > 1 splits the stochastic orbitals into band groups; the
    // band group is 1-based in the file name (b1, b2, ...).
    const int band_group = (input.bndpar > 1) ? output.band_group + 1 : 0;
    const int rows = std::min(stochastic_rows, max_dumped_rows);
    if (input.nbands > 0)
    {
        // KS orbitals keep the plain KSDFT name, which has no band-group
        // block. With bndpar > 1 the plain name cannot describe the band
        // splitting, and write_wfc_pw's world-wide barriers assume every
        // band group enters the same number of calls, so the KS dump is
        // skipped instead of producing a partial or racy file.
        if (input.bndpar == 1)
        {
            write_selected(output, input, kv, basis, ks, ks.get_nbands(), istep, append_step, 0, "");
        }
        else if (output.rank == 0)
        {
            output.log << "KS orbitals in MDFT are written only when bndpar = 1; "
                          "skipping the KS dump, the orthogonalized stochastic orbitals are still written."
                       << std::endl;
        }
        write_selected(output, input, kv, basis, *stochastic.chiortho, rows, istep, append_step,
                       band_group, "sto_ortho");
    }
    else
    {
        write_selected(output, input, kv, basis, *stochastic.chi0, rows, istep, append_step,
                       band_group, "sto");
    }
}

template void write_sto_wfc(const OutputContext&, const Input_para&, const K_Vectors&,
                            const ModulePW::PW_Basis_K&,
                            const psi::Psi<std::complex<double>>&,
                            const Stochastic_WF<std::complex<double>>&,
                            const int, const int);
#if defined(__CUDA) || defined(__ROCM)
template void write_sto_wfc(const OutputContext&, const Input_para&, const K_Vectors&,
                            const ModulePW::PW_Basis_K&,
                            const psi::Psi<std::complex<double>, base_device::DEVICE_GPU>&,
                            const Stochastic_WF<std::complex<double>, base_device::DEVICE_GPU>&,
                            const int, const int);
#endif
}
