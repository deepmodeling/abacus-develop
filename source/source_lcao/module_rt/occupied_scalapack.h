#ifndef MODULE_RT_OCCUPIED_SCALAPACK_H
#define MODULE_RT_OCCUPIED_SCALAPACK_H

#include <complex>
#include <vector>

#ifdef __MPI
extern "C"
{
    void Cigamx2d(int context, char* scope, char* top, int m, int n, int* a,
                  int lda, int* ra, int* ca, int rcflag, int rdest, int cdest);
    void pzheevd_(const char* jobz, const char* uplo, const int* n,
        std::complex<double>* a, const int* ia, const int* ja, const int* desca,
        double* w, std::complex<double>* z, const int* iz, const int* jz, const int* descz,
        std::complex<double>* work, const int* lwork, double* rwork, const int* lrwork,
        int* iwork, const int* liwork, int* info);
    void pzgesvd_(const char* jobu, const char* jobvt, const int* m, const int* n,
        std::complex<double>* a, const int* ia, const int* ja, const int* desca,
        double* s, std::complex<double>* u, const int* iu, const int* ju, const int* descu,
        std::complex<double>* vt, const int* ivt, const int* jvt, const int* descvt,
        std::complex<double>* work, const int* lwork, double* rwork, int* info);
}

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
        const int first = 1;
        const int lwork = mode == Mode::query ? -1 : static_cast<int>(scratch.work.size());
        const int lrwork = mode == Mode::query ? -1 : static_cast<int>(scratch.rwork.size());
        const int liwork = mode == Mode::query ? -1 : static_cast<int>(scratch.iwork.size());
        int info = 0;
        pzheevd_(&jobz, &uplo, &n, a, &first, &first, desc, w, z, &first, &first,
                 desc, scratch.work.data(), &lwork, scratch.rwork.data(), &lrwork,
                 scratch.iwork.data(), &liwork, &info);
        return info;
    }

    inline int gesvd(const int n, std::complex<double>* a, const int* desc,
                     double* s, std::complex<double>* u, std::complex<double>* vt,
                     Workspace& scratch, Mode mode)
    {
        const char jobu = 'V';
        const char jobvt = 'V';
        const int first = 1;
        const int lwork = mode == Mode::query ? -1 : static_cast<int>(scratch.work.size());
        int info = 0;
        pzgesvd_(&jobu, &jobvt, &n, &n, a, &first, &first, desc, s,
                 u, &first, &first, desc, vt, &first, &first, desc,
                 scratch.work.data(), &lwork, scratch.rwork.data(), &info);
        return info;
    }
} // namespace occupied_scalapack
} // namespace module_rt
#endif
#endif
