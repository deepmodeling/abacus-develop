#ifndef MODULE_RT_OCCUPIED_SCALAPACK_H
#define MODULE_RT_OCCUPIED_SCALAPACK_H

#include <complex>
#include <vector>

#ifdef __MPI
#include "source_base/module_external/scalapack_connector.h"

namespace module_rt
{
namespace occupied_scalapack
{
    enum class Mode { query, solve };

    // Keep ScaLAPACK sizes paired with the buffers they describe.
    struct Workspace
    {
        std::vector<std::complex<double>> work;
        std::vector<double> rwork;
        std::vector<int> iwork;
    };

    // Full square matrices sharing one block-cyclic descriptor.
    inline int heevd(const int n, std::complex<double>* a, const int* desc,
                     double* w, std::complex<double>* z, Workspace& scratch, Mode mode)
    {
        const char jobz = 'V';
        const char uplo = 'U';
        const int lwork = mode == Mode::query ? -1 : static_cast<int>(scratch.work.size());
        const int lrwork = mode == Mode::query ? -1 : static_cast<int>(scratch.rwork.size());
        const int liwork = mode == Mode::query ? -1 : static_cast<int>(scratch.iwork.size());
        int info = 0;
        ScalapackConnector::heevd(jobz, uplo, n, a, desc, w, z, scratch.work.data(), lwork,
                                  scratch.rwork.data(), lrwork, scratch.iwork.data(), liwork, &info);
        return info;
    }

    inline int gesvd(const int n, std::complex<double>* a, const int* desc,
                     double* s, std::complex<double>* u, std::complex<double>* vt,
                     Workspace& scratch, Mode mode)
    {
        const char jobu = 'V';
        const char jobvt = 'V';
        const int lwork = mode == Mode::query ? -1 : static_cast<int>(scratch.work.size());
        int info = 0;
        ScalapackConnector::gesvd(jobu, jobvt, n, a, desc, s, u, vt,
                                  scratch.work.data(), lwork, scratch.rwork.data(), &info);
        return info;
    }
} // namespace occupied_scalapack
} // namespace module_rt
#endif
#endif
