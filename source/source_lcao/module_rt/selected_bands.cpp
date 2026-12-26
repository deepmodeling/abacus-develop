#include "selected_bands.h"

#include "source_base/module_external/scalapack_connector.h"
#include "source_io/module_parameter/input_parameter.h"

#include <algorithm>
#include <ostream>
#include <stdexcept>

namespace module_rt
{
bool needs_full_bands(const Input_para& input)
{
    return input.out_wfc_lcao != 0 || input.td_print_eij >= 0.0 || input.out_band[0] != 0
           || input.out_dos[0] != 0 || input.out_proj_band || input.out_bandgap || input.towannier90
           || !input.out_wfc_norm.empty() || !input.out_wfc_re_im.empty() || !input.out_pchg.empty();
}

void check_occupied_mode(const Input_para& input, std::ostream& log)
{
    if (input.td_orthonormal != "lowdin") { return; }
#ifndef __MPI
    throw std::invalid_argument("LCAO Lowdin requires an MPI build");
#else
    if (needs_full_bands(input))
    {
        log << " RT propagation: all bands for requested output, occupied Lowdin only." << std::endl;
    }
    else
    {
        log << " RT propagation: occupied bands only. Excluded energies in eig_occ are zero placeholders." << std::endl;
    }
#endif
}

#ifdef __MPI
using Complex = std::complex<double>;

void transfer_columns(const std::vector<int>& bands,
                      const Parallel_Blkcyclic& full,
                      Complex* all,
                      const Parallel_Blkcyclic& selected,
                      Complex* packed,
                      bool pack)
{
    const int count = bands.size();
    if (count != selected.ncglb() || full.nrglb() != selected.nrglb() || full.ictxt() != selected.ictxt())
    {
        throw std::invalid_argument("Mismatched RT band layouts");
    }
    bool leading = full.nb() == selected.nb();
    for (int i = 0; i < count; ++i)
    {
        if (bands[i] < 0 || bands[i] >= full.ncglb() || (i && bands[i] <= bands[i - 1]))
        {
            throw std::invalid_argument("Invalid RT band index");
        }
        leading = leading && bands[i] == i;
    }
    Complex* source = pack ? all : packed;
    Complex* target = pack ? packed : all;
    const int* source_desc = pack ? full.desc() : selected.desc();
    const int* target_desc = pack ? selected.desc() : full.desc();
    if (leading)
    {
        for (int j = 0; j < selected.ncloc(); ++j)
        {
            const Complex* from = source + j * source_desc[8];
            Complex* to = target + j * target_desc[8];
            std::copy_n(from, selected.nrloc(), to);
        }
        return;
    }
    // Coalesce runs of consecutive global indices into one redistribution.
    int begin = 0;
    while (begin < count)
    {
        int end = begin + 1;
        while (end < count && bands[end] == bands[end - 1] + 1)
        {
            ++end;
        }
        const int from = pack ? bands[begin] + 1 : begin + 1;
        const int to = pack ? begin + 1 : bands[begin] + 1;
        const int width = end - begin;
        Cpxgemr2d(full.nrglb(), width, source, 1, from, const_cast<int*>(source_desc),
                   target, 1, to, const_cast<int*>(target_desc), full.ictxt());
        begin = end;
    }
}

void SelectedBands::pack(const OccupiedBands& bands, const Parallel_Blkcyclic& full, Complex* previous)
{
    const int count = bands.indices.size();
    energies.resize(count);
    if (count == 0)
    {
        return;
    }
    if (wfc.ictxt() != full.ictxt() || wfc.nb() != full.nb()
        || wfc.nrglb() != full.nrglb() || wfc.ncglb() != count)
    {
        wfc.set(full.nrglb(), count, full.nb(), full.ictxt());
        mo.set(count, count, full.nb(), full.ictxt());
    }
    const std::size_t size = std::max<std::size_t>(1, wfc.size());
    left.resize(size);
    right.resize(size);
    transfer_columns(bands.indices, full, previous, wfc, left.data(), true);
}

void SelectedBands::unpack(const OccupiedBands& bands, const Parallel_Blkcyclic& full, Complex* current, double* ekb)
{
    std::fill_n(current, full.size(), Complex(0));
    std::fill_n(ekb, full.ncglb(), 0.0);
    if (!bands.indices.empty())
    {
        transfer_columns(bands.indices, full, current, wfc, right.data(), false);
        for (std::size_t i = 0; i < bands.indices.size(); ++i)
        {
            ekb[bands.indices[i]] = energies[i];
        }
    }
}
#endif
} // namespace module_rt
