#ifndef MODULE_RT_SELECTED_BANDS_H
#define MODULE_RT_SELECTED_BANDS_H

#include "source_base/parallel_blkcyc.h"
#include "source_lcao/module_rt/fixed_occupied_set.h"

#include <complex>
#include <vector>

struct Input_para;

namespace module_rt
{
bool needs_full_bands(const Input_para& input);
void check_occupied_mode(const Input_para& input, std::ostream& log);

#ifdef __MPI
// Reuse storage across k points. A width of zero skips the solve on the
// entire grid. Ranks without local columns still enter all collectives.
class SelectedBands
{
  public:
    using Complex = std::complex<double>;

    void pack(const OccupiedBands& bands, const Parallel_Blkcyclic& full, Complex* previous);
    void unpack(const OccupiedBands& bands, const Parallel_Blkcyclic& full, Complex* current, double* ekb);

    Parallel_Blkcyclic wfc;
    Parallel_Blkcyclic mo;
    std::vector<Complex> left;
    std::vector<Complex> right;
    std::vector<double> energies;
};

void transfer_columns(const std::vector<int>& bands,
                      const Parallel_Blkcyclic& full,
                      std::complex<double>* all,
                      const Parallel_Blkcyclic& selected,
                      std::complex<double>* packed,
                      bool pack);
#endif
} // namespace module_rt
#endif
