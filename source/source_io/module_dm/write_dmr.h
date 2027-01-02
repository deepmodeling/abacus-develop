#ifndef MODULE_IO_WRITE_DMR_H
#define MODULE_IO_WRITE_DMR_H

#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_cell/unitcell.h"

#include <array>
#include <fstream>
#include <string>

class K_Vectors;

namespace ModuleIO
{

/**
 * Generates a filename for the DMR output based on the given parameters.
 *
 * @param out_type The output type. 1: csr, 2: npz.
 * @param ispin    The spin value, starting from 0.
 * @param numbered Whether the ionic step is embedded in the filename as a g{step} suffix
 *                 (true for out_app_flag == 2).
 * @param istep    The ION step (default: -1), starting from 0.
 * @return         The generated filename as a string.
 */
std::string dmr_gen_fname(const int out_type,
    const int ispin,
    const bool numbered = false,
    const int istep = -1);

/**
 * Writes HContainer to a csr file.
 *
 * @param fname The name of the file to write the CSR representation to.
 * @param ucell stands for unitcell
 * @param precision Control the ouptut precision
 * @param dm_serial A pointer to the Hamiltonian container.
 * @param istep The current step number.
 * @param nspin Physical spin setting (1, 2 or 4).
 * @param kv Uniform source mesh for EXX restart, or nullptr if unavailable.
 * @param append Whether to append to the existing file. The first written step
 *               (istep <= 0) always truncates.
 */
void write_dmr_csr(std::string& fname,
                   const UnitCell* ucell,
                   const int precision,
                   hamilt::HContainer<double>* dm_serial,
                   const int istep,
                   const int ispin,
                   const int nspin,
                   const bool append,
                   const K_Vectors* kv);

/// A standalone HContainer carries no k-point provenance.
inline void write_dmr_csr(std::string& fname,
                          const UnitCell* ucell,
                          const int precision,
                          hamilt::HContainer<double>* dm_serial,
                          const int istep,
                          const int ispin,
                          const int nspin,
                          const bool append)
{
    write_dmr_csr(fname, ucell, precision, dm_serial, istep, ispin, nspin, append, nullptr);
}

/// Test the actual sampling points, including the half-step of even MP meshes.
bool is_gamma_centered_kmesh(const K_Vectors& kv);

/// Return an empty string if the first CSR frame matches the EXX mesh and spin channel.
std::string dmr_restart_error(const std::string& filename, const std::array<int, 3>& period, int nspin, int spin);

/// Check the spin file on rank zero and propagate the result to all ranks.
void check_dmr_restart(const std::string& filename, const std::array<int, 3>& period,
                       int nspin, int spin, int rank, std::ostream& log);

/**
 * Writes DMR to a file.
 *
 * @param dmr The 2D block parallel matrix representing the density matrix. The first dimension is the spin index.
 * @param ucell stands for unitcell
 * @param precision Control the output precision
 * @param paraV The parallel 2D object.
 * @param out_app_flag Output mode: 0 = fixed filename, overwritten at every write; 1 = fixed filename,
 *                    appended; 2 = per-step g{step} filename.
 * @param kv Uniform source mesh, or nullptr for a general k-point list.
 * @param nspin Physical spin setting (1, 2 or 4).
 * @param dmr_dir The directory the DM(R) files are written into.
 * @param istep The ION step, starting from 0.
 */
void write_dmr(const std::vector<hamilt::HContainer<double>*> dmr,
               const UnitCell *ucell,
               const int precision,
               const Parallel_Blkcyclic& paraV,
               const int out_app_flag,
               const std::string& dmr_dir,
               const int istep,
               const K_Vectors* kv,
               const int nspin,
               std::ofstream& ofs_running);
} // namespace ModuleIO

#endif
