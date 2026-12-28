#ifndef WRITE_DOS_H
#define WRITE_DOS_H

#include "cal_dos.h"
#include <string>
#include "source_cell/klist.h"

namespace ModuleIO
{
void write_dos_npy(const std::string& path, const std::vector<DosSpectrum>& spectra);
/// Common total-DOS calculation and format dispatch for PW and LCAO.
void write_dos_spectra(const K_Vectors& kv, const ModuleBase::matrix& eigenvalues,
                       const ModuleBase::matrix& occupations, int nbands, int nspin,
                       double emin, double emax, double de, double sigma, int format,
                       int istep, int out_app_flag, int precision, int bndpar,
                       const std::string& directory, int rank, std::ofstream& log);
}
#endif
