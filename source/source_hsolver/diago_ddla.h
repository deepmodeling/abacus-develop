#ifndef HSOLVER_DIAGO_DDLA_H
#define HSOLVER_DIAGO_DDLA_H

#if defined(__DDLA) && defined(__MPI)
#include "source_base/matrix_block.h"
#include "source_psi/psi.h"

namespace hsolver
{
/** Optional distributed H C = S C e solver. All SDK state is local to diag().
 * H and S are preserved. The lowest bands eigenvectors are returned in the
 * existing host Psi layout; consumers need no DDLA context or buffer types.
 */
template <typename T>
class DiagoDdla
{
  public:
    DiagoDdla(int order, int bands, bool use_gpu) : order_(order), bands_(bands), use_gpu_(use_gpu)
    {
    }

    void diag(ModuleBase::MatrixBlock<T>& h,
              ModuleBase::MatrixBlock<T>& s,
              psi::Psi<T>& vectors,
              double* eigenvalues);

  private:
    const int order_;
    const int bands_;
    const bool use_gpu_;
};
} // namespace hsolver
#endif
#endif
