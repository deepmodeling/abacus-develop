#ifndef WRITE_PDOS_TEXT_H
#define WRITE_PDOS_TEXT_H

#include "source_base/matrix.h"
#include "source_cell/unitcell.h"
#include <vector>
#include <utility>
#include <string>

#include <iosfwd>

namespace ModuleIO
{

/// Basis-independent orbital layout; repeated (l,m) channels are summed over zeta.
/// first is the first spectrum row (including spinor components for nspin=4).
struct PdosAtom
{
    std::string species;
    int first;
    std::vector<std::pair<int, int>> channels;
};

/// Write PDOS in the existing LCAO wide-table format.
/// File name: pdoss{spin}[g{geom}].txt, with g only for out_app_flag == 2.
/// Columns: energy(eV) atom species s p(3) d(5) ...; zetas are summed.
/// For nspin=4, the two spinor components are summed.
void write_pdos_text(
        const UnitCell& ucell,
        const ModuleBase::matrix* pdos,
        const int nspin,
        const int nlocal,
        const int npoints,
        const double& emin,
        const double& dos_edelta_ev,
        const std::string& out_dir,
        const int istep,
        const int out_app_flag,
        const int precision,
        std::ofstream& ofs_running);

/// Write one NPY array of atom- and orbital-projected spin spectra.
void write_pdos_npy(const UnitCell& cell, const std::vector<ModuleBase::matrix>& pdos,
                    int nspin, double emin, double de, const std::string& path);

/// Common writers used by both PW and LCAO; atoms and rows have matching order.
void write_pdos_text(const std::vector<PdosAtom>& atoms, const ModuleBase::matrix* pdos,
                    int nspin, int npoints, double emin, double de,
                    const std::string& out_dir, int istep, int out_app_flag,
                    int precision, std::ofstream& log);
void write_pdos_npy(const std::vector<PdosAtom>& atoms,
                   const std::vector<ModuleBase::matrix>& pdos,
                   int nspin, double emin, double de, const std::string& path);
}

#endif
