#include "sto_wfc_output.h"

#include "source_base/fs_compat.h"
#include "source_base/tool_quit.h"
#include "source_io/module_wf/write_wfc_pw.h"
#include <algorithm>

namespace ModuleIO
{
namespace
{
void write_selected(const OutputContext& output, const Input_para& input,
                    const K_Vectors& kv, const ModulePW::PW_Basis_K& basis,
                    const psi::Psi<std::complex<double>>& source, const int rows,
                    const std::string& tag)
{
    const int npol = source.get_npol();
    write_wfc_pw(-1, -1, -1, input.kpar, output.pool, output.rank, rows,
                 input.nspin, npol, basis.poolrank, basis.poolnproc, input.out_wfc_pw,
                 0, input.ecutwfc, output.wavefunction_directory, source, kv, &basis,
                 output.log, tag);
}

template <typename T, typename Device>
void write_selected(const OutputContext& output, const Input_para& input,
                    const K_Vectors& kv, const ModulePW::PW_Basis_K& basis,
                    const psi::Psi<T, Device>& source, const int rows, const std::string& tag)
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
    write_selected(output, input, kv, basis, host, rows, tag);
}
}

template <typename T, typename Device>
void write_sto_wfc(const OutputContext& output, const Input_para& input,
                   const K_Vectors& kv, const ModulePW::PW_Basis_K& basis,
                   const psi::Psi<T, Device>& ks, const Stochastic_WF<T, Device>& stochastic)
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
    const int ks_rows = std::min(ks.get_nbands(), 4);
    const int sampled_rows = std::min(stochastic_rows, 4);
    const int orthogonal_rows = std::min(stochastic_rows, 2);
    std::string group;
    if (input.bndpar > 1) { group = "bg" + std::to_string(output.band_group) + "_"; }
    const std::string ks_tag = group + "ks";
    const std::string sto_tag = group + "sto";
    const std::string filtered_tag = group + "shchi";
    const std::string orthogonal_tag = group + "chiortho";
    if (input.nbands > 0) { write_selected(output, input, kv, basis, ks, ks_rows, ks_tag); }
    if (input.nbands_sto > 0)
    {
        write_selected(output, input, kv, basis, *stochastic.chi0, sampled_rows, sto_tag);
    }
    write_selected(output, input, kv, basis, *stochastic.shchi, sampled_rows, filtered_tag);
    if (input.nbands > 0)
    {
        write_selected(output, input, kv, basis, *stochastic.chiortho, orthogonal_rows, orthogonal_tag);
    }
}

template void write_sto_wfc(const OutputContext&, const Input_para&, const K_Vectors&,
                            const ModulePW::PW_Basis_K&, const psi::Psi<std::complex<double>>&,
                            const Stochastic_WF<std::complex<double>>&);
#if defined(__CUDA) || defined(__ROCM)
template void write_sto_wfc(const OutputContext&, const Input_para&, const K_Vectors&,
                            const ModulePW::PW_Basis_K&, const psi::Psi<std::complex<double>, base_device::DEVICE_GPU>&,
                            const Stochastic_WF<std::complex<double>, base_device::DEVICE_GPU>&);
#endif
}
