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
    // A later band-resolved output needs those orbitals evolved from the first step.
    const bool gap_labels = input.deepks_out_labels > 0 && input.deepks_bandgap > 0;
    return input.out_eband || input.out_mat_xc[0] != 0 || input.rpa || gap_labels
           || input.out_wfc_lcao != 0 || input.td_print_eij >= 0.0 || input.out_band[0] != 0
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

void SelectedBands::bind(const OccupiedBands& bands, const Parallel_Blkcyclic& full, Complex* previous)
{
    const int count = bands.indices.size();
    if (!count)
    {
        return;
    }
    if (wfc.nrglb() > 0)
    {
        if (wfc.ictxt() != full.ictxt() || wfc.nb() != full.nb()
            || wfc.nrglb() != full.nrglb() || wfc.ncglb() != count)
        {
            throw std::logic_error("RT propagation layout changed after occupation freeze");
        }
        return;
    }
    wfc.set(full.nrglb(), count, full.nb(), full.ictxt());
    mo.set(count, count, full.nb(), full.ictxt());
    // Frozen indices are strictly increasing. A prefix has identical local
    // column owners and leading dimensions in the full and compact layouts.
    leading_ = bands.indices.back() == count - 1;
    if (!leading_)
    {
        trial_.resize(std::max<std::size_t>(1, wfc.size()));
        energies_.resize(count);
        transfer_columns(bands.indices, full, previous, wfc, trial_.data(), true);
        std::copy_n(trial_.data(), wfc.size(), previous);
    }
}

Complex* SelectedBands::trial(Complex* current)
{
    return leading_ ? current : trial_.data();
}

double* SelectedBands::energies(double* ekb)
{
    return leading_ ? ekb : energies_.data();
}

void SelectedBands::finish_energies(const OccupiedBands& bands, double* ekb) const
{
    if (!leading_)
    {
        for (std::size_t i = 0; i < bands.indices.size(); ++i)
        {
            ekb[bands.indices[i]] = energies_[i];
        }
    }
}

void SelectedBands::density(const OccupiedBands& bands, const Parallel_Blkcyclic& matrix,
                            Complex* current, Complex* dmk, std::vector<Complex>& weighted)
{
    if (bands.indices.empty())
    {
        std::fill_n(dmk, matrix.size(), Complex(0));
        return;
    }
    // C F C^H uses the compact column map, including on ranks with no columns.
    const int n = matrix.nrglb();
    Complex* c = trial(current);
    weighted.resize(std::max<std::size_t>(1, wfc.size()));
    const int rows = wfc.nrloc();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (wfc.size() >= 65536)
#endif
    for (int j = 0; j < wfc.ncloc(); ++j)
    {
        const double f = bands.weights[wfc.icglb(j)];
        const std::size_t offset = static_cast<std::size_t>(j) * wfc.desc()[8];
        for (int i = 0; i < rows; ++i)
        {
            weighted[offset + i] = f * c[offset + i];
        }
    }
    ScalapackConnector::gemm('N', 'C', n, n, wfc.ncglb(), 1.0, weighted.data(), 1, 1, wfc.desc(),
                             c, 1, 1, wfc.desc(), 0.0, dmk, 1, 1, matrix.desc());
}

void SelectedBands::accept(const OccupiedBands& bands, const Parallel_Blkcyclic& full,
                           Complex* current, Complex* previous)
{
    // Boundary phases act on basis rows, so they also apply to compact history.
    const std::size_t size = bands.indices.empty() ? 0 : wfc.size();
    if (size)
    {
        std::copy_n(trial(current), size, previous);
    }
    const std::size_t keep = leading_ ? size : 0;
    if (full.size() > keep)
    {
        std::fill(current + keep, current + full.size(), Complex(0));
    }
    if (!leading_)
    {
        transfer_columns(bands.indices, full, current, wfc, trial_.data(), false);
    }
}
#endif

bool PropagationBands::begin(const Input_para& input, int nks, bool use_tensor)
{
#ifdef __MPI
    if (!use_tensor && input.td_orthonormal == "lowdin" && !needs_full_bands(input))
    {
        if (selected.empty())
        {
            selected.resize(nks);
        }
        return true;
    }
#endif
    return false;
}

void PropagationBands::save(int ik, const Parallel_Blkcyclic& full, std::complex<double>* current,
                            std::complex<double>* previous, std::size_t size)
{
#ifdef __MPI
    if (!selected.empty())
    {
        selected[ik].accept(*occupations.at(ik), full, current, previous);
        return;
    }
#endif
    std::copy_n(current, size, previous);
}
} // namespace module_rt
