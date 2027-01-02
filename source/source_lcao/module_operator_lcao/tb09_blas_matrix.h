#ifndef ABACUS_TB09_BLAS_MATRIX_H
#define ABACUS_TB09_BLAS_MATRIX_H
#include "source_base/module_external/blas_connector.h"
namespace hamilt
{
namespace tb09
{
// Row-major C = op(A) op(B) + beta*C via the transposed Fortran view.
inline void multiply(
    char ta,
    char tb,
    int m,
    int n,
    int k,
    const double *a,
    int lda,
    const double *b,
    int ldb,
    double beta,
    double *c)
{
    const double one = 1.0;
    dgemm_(&tb, &ta, &n, &m, &k, &one, b, &ldb, a, &lda, &beta, c, &n);
}

} // namespace tb09
} // namespace hamilt
#endif
