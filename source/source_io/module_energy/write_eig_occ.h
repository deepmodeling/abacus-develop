#ifndef WRITE_EIG_OCC_H
#define WRITE_EIG_OCC_H
#include "source_base/matrix.h"
#include "source_cell/klist.h"

#include <string>

namespace ModuleIO
{
    //! Check the local eigenvalues and report excessive values across all MPI ranks.
    void check_eigenvalues(const ModuleBase::matrix& ekb);

    /// @brief print eigenvalues and occupations to the running log
    /// @param nbands number of bands requested by INPUT
    /// @param nspin number of spin channels
    void write_eig_iter(const ModuleBase::matrix &ekb,
        const ModuleBase::matrix &wg,
        const K_Vectors& kv,
        const int nbands,
        const int nspin);

    /// @brief Write eigenvalues and occupations to eig_occ.txt or eig_occg{step}.txt.
    /// @param nbands number of bands requested by INPUT
    /// @param nspin number of spin channels
    /// @param out_dir directory the file is written into
    /// @param istep zero-based ionic step index; printed one-based and used for
    ///        the g{step} filename suffix in out_app_flag mode 2
    /// @param out_app_flag output mode: 0 overwrites, 1 appends, 2 writes one
    ///        numbered file per written step
    /// @param iter final electronic iteration in the last SCF loop of this step
    void write_eig_file(const ModuleBase::matrix &ekb,
            const ModuleBase::matrix &wg,
            const K_Vectors& kv,
            const int nbands,
            const int nspin,
            const std::string& out_dir,
            const int istep,
            const int out_app_flag,
            const int iter);
}

#endif
