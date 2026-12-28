#include "mpi.h"
#include "source_base/module_container/base/third_party/lapack.h"
#include "source_base/module_external/blacs_connector.h"
#include "source_base/module_external/scalapack_connector.h"

#include "gtest/gtest.h"

#include <algorithm>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <math.h>
#include <random>
#include <stdexcept>
#include <type_traits>
#include <vector>

#ifdef __ELPA
#include "source_hsolver/my_elpa.h"
#endif

namespace LCAO_DIAGO_TEST
{
void process_2d(
    int &nprows,
    int &npcols,
    int &myprow,
    int &mypcol,
    int &icontxt) // map the processes to 2D matrix
{
    int nprocs, mypnum;
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    MPI_Comm_rank(MPI_COMM_WORLD, &mypnum);

    for (npcols = int(sqrt(double(nprocs))); npcols >= 1; --npcols)
    {
        if (nprocs % npcols == 0)
        {
            break;
        }
    }
    nprows = nprocs / npcols;

    int *usermap = new int[nprocs];
    for (int i = 0; i < nprows; i++)
    {
        for (int j = 0; j < npcols; j++)
        {
            usermap[j * nprows + i] = i * npcols + j;
        }
    }

    int what = 0, ic = 0;
    BlacsConnector::get(ic, what, icontxt);
    BlacsConnector::pinfo(mypnum, nprocs);
    BlacsConnector::gridmap(
        icontxt,
        usermap,
        nprows,
        nprows,
        npcols);
    BlacsConnector::gridinfo(
        icontxt,
        nprows,
        npcols,
        myprow,
        mypcol);
    delete[] usermap;
}

inline int na_rc(
    int n,
    int nblk,
    int nprows,
    int myprow) // calculate the row/column number in each process
{
    int i, na = 0;
    for (i = 0; i < n; i++)
    {
        if ((i % (nblk * nprows)) / nblk == myprow)
        {
            na++;
        }
    }
    return na;
}

// distribute hmatrix to each process
// hmatrix is row-first, and new_matrix is column-first
template <class T>
void distribute_data(
    T *hmatrix,
    T *new_matrix,
    int &nFull,
    int &nblk,
    int &na_rows,
    int &na_cols,
    int &icontxt)
{
    int mypnum;
    MPI_Comm_rank(MPI_COMM_WORLD, &mypnum);
    int nprows, npcols, myprow, mypcol;
    BlacsConnector::gridinfo(
        icontxt,
        nprows,
        npcols,
        myprow,
        mypcol);

    int SENDPROW = 0, SENDPCOL = 0, tag = 0;
    T *tmp = new T[nblk];

    // do iteration for matrix, distribute old_matrix to each process, pass a block each time
    for (int row = 0; row < nFull; row++)
    {
        int recv_prow = (row / nblk) % nprows;                    // the row number of recive process
        int nm_row = ((row / nblk) / nprows) * nblk + row % nblk; // row number of block in new_matrix
        for (int col = 0; col < nFull; col += nblk)
        {
            int recv_pcol = (col / nblk) % npcols; // the column number of recive process
            int nm_col = ((col / nblk) / npcols) * nblk + col % nblk;
            int pass_length = std::min(nFull - col, nblk); // nFull may not be devided by nblk;

            if (myprow == SENDPROW && mypcol == SENDPCOL)
            {
                if (myprow == recv_prow && mypcol == recv_pcol)
                {
                    for (int i = 0; i < pass_length; i++)
                    {
                        new_matrix[(nm_col + i) * na_rows + nm_row] = hmatrix[nFull * row + col + i];
                    }
                }
                else
                {
                    if (std::is_same<T, double>::value)
                    {
                        MPI_Send(
                            &(hmatrix[nFull * row + col]),
                            pass_length,
                            MPI_DOUBLE,
                            recv_prow * npcols + recv_pcol,
                            tag,
                            MPI_COMM_WORLD);
                    }
                    else
                    {
                        MPI_Send(
                            &(hmatrix[nFull * row + col]),
                            pass_length,
                            MPI_DOUBLE_COMPLEX,
                            recv_prow * npcols + recv_pcol,
                            tag,
                            MPI_COMM_WORLD);
                    }
                }
            }
            else if (myprow == recv_prow && mypcol == recv_pcol)
            {
                if (std::is_same<T, double>::value)
                {
                    MPI_Recv(
                        tmp,
                        pass_length,
                        MPI_DOUBLE,
                        0,
                        tag,
                        MPI_COMM_WORLD,
                        MPI_STATUS_IGNORE);
                }
                else
                {
                    MPI_Recv(
                        tmp,
                        pass_length,
                        MPI_DOUBLE_COMPLEX,
                        0,
                        tag,
                        MPI_COMM_WORLD,
                        MPI_STATUS_IGNORE);
                }
                for (int i = 0; i < pass_length; i++)
                {
                    new_matrix[(nm_col + i) * na_rows + nm_row] = tmp[i];
                }
            }
        }
    }
    delete[] tmp;
}

template <class T>
inline void print_matrix(
    std::ofstream &fp,
    T *matrix,
    int &nrow,
    int &ncol,
    bool row_first)
{
    int coef_row = row_first ? ncol : 1;
    int coef_col = row_first ? 1 : nrow;
    for (int i = 0; i < nrow; i++)
    {
        for (int j = 0; j < ncol; j++)
        {
            fp << std::setw(15) << matrix[i * coef_row + j * coef_col] << " ";
        }
        fp << std::endl;
    }
}

template <class T> bool read_hs(std::string fname, T &matrix)
{
    int ndim;
    std::ifstream inf(fname);
    if (!inf.is_open())
    {
        std::cout << "Error: open file " << fname << " failed, skip!" << std::endl;
        return false;
    }
    inf >> ndim;
    matrix.resize(ndim * ndim);
    for (int i = 0; i < ndim; i++)
    {
        for (int j = i; j < ndim; j++)
        {
            inf >> matrix[i * ndim + j];
            if (i != j)
            {
                matrix[j * ndim + i] = matrix[i * ndim + j];
            }
        }
    }
    inf.close();
    return true;
}

void lapack_diago(
    double *hmatrix,
    double *smatrix,
    double *e,
    int &nFull)
{
    const int itype = 1;   // solve A*X=(lambda)*B*X
    const char jobz = 'V'; // 'N':only calc eigenvalue, 'V': eigenvalues and eigenvectors
    const char uplo = 'U'; // Upper triangles
    int lwork = (nFull + 2) * nFull, info = 0;
    double *ev = new double[lwork];

    double *a = new double[nFull * nFull];
    double *b = new double[nFull * nFull];
    for (int i = 0; i < nFull * nFull; i++)
    {
        a[i] = hmatrix[i];
        b[i] = smatrix[i];
    }

    container::lapackConnector::hegv(
        itype,
        jobz,
        uplo,
        nFull,
        a,
        nFull,
        b,
        nFull,
        e,
        ev,
        lwork,
        info);
    if (info != 0)
    {
        std::cout << "ERROR: solvered by LAPACK error, info=" << info << std::endl;
        exit(1);
    }

    delete[] a;
    delete[] b;
    delete[] ev;
}

void lapack_diago(
    std::complex<double> *hmatrix,
    std::complex<double> *smatrix,
    double *e,
    int &nFull)
{
    const int itype = 1;   // solve A*X=(lambda)*B*X
    const char jobz = 'V'; // 'N':only calc eigenvalue, 'V': eigenvalues and eigenvectors
    const char uplo = 'U'; // Upper triangles
    int lwork = (nFull + 1) * nFull, info = 0;
    double *rwork = new double[3 * nFull - 2];
    std::complex<double> *ev = new std::complex<double>[lwork];

    std::complex<double> *a = new std::complex<double>[nFull * nFull];
    std::complex<double> *b = new std::complex<double>[nFull * nFull];
    for (int i = 0; i < nFull * nFull; i++)
    {
        a[i] = hmatrix[i];
        b[i] = smatrix[i];
    }

    container::lapackConnector::hegv(
        itype,
        jobz,
        uplo,
        nFull,
        a,
        nFull,
        b,
        nFull,
        e,
        ev,
        lwork,
        rwork,
        info);
    if (info != 0)
    {
        std::cout << "ERROR: solvered by LAPACK error, info=" << info << std::endl;
        exit(1);
    }

    delete[] a;
    delete[] b;
    delete[] ev;
    delete[] rwork;
}

/**
 * The eigenproblem H Z = Z E (S = I) with a cluster of close eigenvalues, for the
 * tests of the ScaLAPACK p?sygvx / p?hegvx wrappers.
 *
 * D holds the known eigenvalues in ascending order: 180 of them 1e-11 apart, the
 * others 0.1 apart. H = P D P is dense, with P = I - 2 u u^T and all u_i equal.
 *
 * p?stein reorthogonalizes the eigenvectors of neighbouring eigenvalues closer
 * than ORFAC * norm(T), where norm(T) is at least the largest eigenvalue, 39.9.
 * The spacing is below this bound for the default SCALAPACK_ORFAC (1e-3) and for
 * the __KML one (2e-12).
 *
 * With reference ScaLAPACK 2.2.3 in double precision, the cluster outgrows the
 * workspace from the p?sygvx query on 4, 6 and 8 processes, not on 1, 2 and 3.
 */
class ClusteredEigenproblem
{
  public:
    const int dimension = 400;
    const int band_count = 200;
    int local_rows = 0;
    int local_cols = 0;
    int descriptor[9] = {};

    /// All processes as a BLACS grid with a cyclic distribution (block size 1).
    ClusteredEigenproblem()
    {
        process_2d(process_rows, process_cols, my_row, my_col, blacs_context);
        local_rows = na_rc(dimension, 1, process_rows, my_row);
        local_cols = na_rc(dimension, 1, process_cols, my_col);
        int info = 0;
        ScalapackConnector::descinit(descriptor, dimension, dimension, 1, 1, 0, 0, blacs_context, local_rows, info);
        if (info != 0)
        {
            throw std::runtime_error("descinit failed for the test matrix");
        }
        for (int i = 0; i < dimension; ++i)
        {
            mean_eigenvalue += eigenvalue(i) / dimension;
        }
    }
    ~ClusteredEigenproblem() { Cblacs_gridexit(blacs_context); }
    ClusteredEigenproblem(const ClusteredEigenproblem &) = delete;
    ClusteredEigenproblem &operator=(const ClusteredEigenproblem &) = delete;

    /// The local column-major parts of H and S.
    template <class T>
    void fill_local(std::vector<T> &h_local, std::vector<T> &s_local) const
    {
        h_local.clear();
        s_local.clear();
        for (int col = 0; col < local_cols; ++col)
        {
            for (int row = 0; row < local_rows; ++row)
            {
                const int i = global_row(row);
                const int j = global_col(col);
                const double identity = (i == j) ? 1.0 : 0.0;
                const double reflection = 4.0 * mean_eigenvalue - 2.0 * (eigenvalue(i) + eigenvalue(j));
                const double element = eigenvalue(i) * identity + reflection / dimension;
                h_local.push_back(static_cast<T>(element));
                s_local.push_back(static_cast<T>(identity));
            }
        }
    }

    template <class Real>
    void expect_eigenvalues(const std::vector<Real> &computed, const double tolerance) const
    {
        for (int band = 0; band < band_count; ++band)
        {
            EXPECT_NEAR(computed[band], eigenvalue(band), tolerance) << "band " << band;
        }
    }

    /// Check max |Z^H Z - I| over the requested bands. `Accumulator` is double or std::complex<double>.
    template <class Accumulator, class T>
    void expect_orthonormal(const T *eigenvectors, const double tolerance) const
    {
        const std::size_t local_size = static_cast<std::size_t>(local_rows) * local_cols;
        const std::vector<Accumulator> z(eigenvectors, eigenvectors + local_size);
        std::vector<Accumulator> product(local_size, Accumulator(0.0));
        const Accumulator one(1.0);
        const Accumulator zero(0.0);
        ScalapackConnector::gemm(
            'C', 'N', band_count, band_count, dimension, one, z.data(), 1, 1, descriptor, z.data(), 1, 1, descriptor,
            zero, product.data(), 1, 1, descriptor);
        double max_deviation = 0.0;
        for (int col = 0; col < local_cols; ++col)
        {
            for (int row = 0; row < local_rows; ++row)
            {
                const int i = global_row(row);
                const int j = global_col(col);
                const bool requested = (i < band_count) && (j < band_count);
                const double expected = (requested && i == j) ? 1.0 : 0.0;
                const double deviation = std::abs(product[col * local_rows + row] - expected);
                max_deviation = std::max(max_deviation, deviation);
            }
        }
        EXPECT_LT(max_deviation, tolerance);
    }

  private:
    int process_rows = 0;
    int process_cols = 0;
    int my_row = 0;
    int my_col = 0;
    int blacs_context = 0;
    double mean_eigenvalue = 0.0;

    int global_row(const int row) const { return row * process_rows + my_row; }
    int global_col(const int col) const { return col * process_cols + my_col; }

    static double eigenvalue(const int index)
    {
        const bool in_cluster = (index >= 10) && (index < 190);
        return in_cluster ? 1.0 + 1.0e-11 * (index - 10) : 0.1 * index;
    }
};

} // namespace LCAO_DIAGO_TEST
