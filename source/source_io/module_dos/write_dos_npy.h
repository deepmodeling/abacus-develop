#ifndef WRITE_DOS_NPY_H
#define WRITE_DOS_NPY_H

#include "cal_dos.h"
#include <string>

namespace ModuleIO
{
void write_dos_npy(const std::string& path, const std::vector<DosSpectrum>& spectra);
}
#endif
