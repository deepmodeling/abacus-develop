/** @file scalapack_lu.h
 * @brief Real distributed LU factorization and solves with stored pivots.
 */
#ifndef ABACUS_SCALAPACK_LU_H
#define ABACUS_SCALAPACK_LU_H
#ifdef __MPI
extern "C"
{
    void pdgetrf_(
        const int *m,
        const int *n,
        double *a,
        const int *ia,
        const int *ja,
        const int *desca,
        int *ipiv,
        int *info);
    void pdgetrs_(
        const char *trans,
        const int *n,
        const int *nrhs,
        const double *a,
        const int *ia,
        const int *ja,
        const int *desca,
        const int *ipiv,
        double *b,
        const int *ib,
        const int *jb,
        const int *descb,
        int *info);
}

namespace ScalapackLU
{
/** @brief Factor a real distributed matrix, retaining pivots for later RHS batches. */
inline void getrf(
    const int m,
    const int n,
    double *a,
    const int ia,
    const int ja,
    const int *desca,
    int *ipiv,
    int *info)
{
    pdgetrf_(&m, &n, a, &ia, &ja, desca, ipiv, info);
}

/** @brief Solve with a previously computed real distributed LU factorization. */
inline void getrs(
    const char trans,
    const int n,
    const int nrhs,
    const double *a,
    const int ia,
    const int ja,
    const int *desca,
    const int *ipiv,
    double *b,
    const int ib,
    const int jb,
    const int *descb,
    int *info)
{
    pdgetrs_(&trans, &n, &nrhs, a, &ia, &ja, desca, ipiv, b, &ib, &jb, descb, info);
}
} // namespace ScalapackLU
#endif
#endif
