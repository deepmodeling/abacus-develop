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
// Per-k layouts borrow the solver grid. The prefix of psi_laststep stores
// the accepted columns in compact order. Each trial reads that same prefix.
class SelectedBands
{
  public:
    using Complex = std::complex<double>;
    void bind(const OccupiedBands& bands, const Parallel_Blkcyclic& full, Complex* previous);
    Complex* trial(Complex* current);
    double* energies(double* ekb);
    void finish_energies(const OccupiedBands& bands, double* ekb) const;
    void density(const OccupiedBands& bands, const Parallel_Blkcyclic& matrix,
                 Complex* current, Complex* dmk, std::vector<Complex>& weighted);
    void accept(const OccupiedBands& bands, const Parallel_Blkcyclic& full, Complex* current, Complex* previous);

    Parallel_Blkcyclic wfc;
    Parallel_Blkcyclic mo;

  private:
    bool leading_ = true;
    std::vector<Complex> trial_;
    std::vector<double> energies_;
};

void transfer_columns(const std::vector<int>& bands,
                      const Parallel_Blkcyclic& full,
                      std::complex<double>* all,
                      const Parallel_Blkcyclic& selected,
                      std::complex<double>* packed,
                      bool pack);
#endif

class PropagationBands
{
  public:
    bool begin(const Input_para& input, int nks, bool use_tensor);
    FixedOccupiedSet occupations;
#ifdef __MPI
    std::vector<SelectedBands> selected;
    std::vector<std::complex<double>> weighted;
#endif
    void save(int ik, const Parallel_Blkcyclic& full, std::complex<double>* current,
              std::complex<double>* previous, std::size_t size);
};
} // namespace module_rt
#endif
