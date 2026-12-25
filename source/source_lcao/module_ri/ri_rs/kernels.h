#ifndef ABACUS_RIRS_KERNELS_H
#define ABACUS_RIRS_KERNELS_H

#include "partition.h"
#include "translations.h"
#include <cublas_v2.h>
#include <memory>

/// Host entry points for real-space evaluation and its ionic adjoint.
void sample_batch(int s, int m, int p, int count, const double* points, const double* images,
                  const double* tables, double* phi, double* psi, const double* mapping);

void point_response(int rows, int count, int stress_offset, const double* q,
                    const double* images, const double* tables, const double* bars, double* forces);

void split_grid(cublasHandle_t h, const rirs::PotentialData& field, int s, int p, int count,
                   double* points, double* images, double* tables, double* phi, double* psi,
                   double* mapping, int m, int owner, const double* center, std::vector<double>* forces,
                   int nat, const rirs::TranslationGrid& grid, std::shared_ptr<rirs::SitePotential>& sites);

void fine_batch(cublasHandle_t handle, int n, int m, int p, int s, int count,
                   double* points, double* images, double* tables, double* phi, double* psi,
                   double* x, double* o, double* rhs, double* mapping, int active,
                   double* packed, bool reverse, bool ionic);

void linear_quad_batch(cublasHandle_t handle, int n_act, int m_act, int p_act, int s,
                       int img_count, const double* points, const double* images,
                       const double* tables, const int* ao_map, const int* aux_map,
                       double* phi, double* psi, const double* xd_act, double* o_buf,
                       double* a_buf, int nblk, const int* blk_rows, const int* blk_cols,
                       const int* row_off, const int* col_off, const size_t* blk_off,
                       const double* c_dev, double* y_dev, double* back_dev,
                       double* grad_out, bool reverse, bool ionic);

void linear_point_response(int rows, int count, int stress_offset, const double* q,
                           const double* images, const double* tables, const int* ao_map,
                           const double* bars, double* forces);

void linear_square_gram(int rows, int cols, bool diagonal, double ridge,
                        const double* gmat, double* qmat);

void linear_gram_adjoint(int rows, int cols, bool diagonal, double ridge,
                         const double* gmat, double* wmat);

namespace rirs
{
struct SparseOrbitals
{
    int rows;
    int cols;
    int entries;
    const int* offsets;
    const int* indices;
    const double* values;
    bool complex;
};

// Keep the cuSPARSE handle and byte workspace private to the CUDA unit.
struct SparseWorkspaceOwner;
using SparseWorkspace = std::shared_ptr<SparseWorkspaceOwner>;

void sparse_multiply(SparseWorkspace& workspace, const SparseOrbitals& x, int columns, bool transpose, bool right,
                     const double* source, double* target);

void project_overlap(int rows, int n, int r, const double* ids, double* a, double* gram, const double* diagonal,
                     double* scale, double re, double im, bool complex_density, bool pair, bool reverse);

void periodic_integrate(cublasHandle_t h, int n, int m, int p, double* xd, double* rhs,
                        double* tables, const TranslationGrid& grid, bool reverse);

void periodic_response(cublasHandle_t h, int n, int m, int p, double* xd, double* tables,
                          TranslationGrid& grid, double* forces, double* strain, const BeckeGrid* becke);
}

/// Fourier projections, with paired real columns or complex transfer blocks.
void fourier_mode(cublasHandle_t h, int rows, int count, int stride, const double* waves,
                  const double* orbitals, double* chi, double* quadrature, double* derivative,
                  double* coefficients, size_t axis_stride, bool first);

void gamma_mode_strain(cublasHandle_t handle, int rows, int count, int stride,
                       const double* waves, const double* orbitals, double* chi,
                       double* rotated, double* back, const double* coefficients, double* stress);

void gamma_block(cublasHandle_t h, int rows, int cols, int count, int stride,
                 const double* waves, const double* rowmap, const double* colmap,
                 double* left, double* right, double* metric, double* back,
                 double* gradient, bool first, int stress_offset);

void transfer_block(cublasHandle_t h, int rows, int cols, int count, int stride,
                    const double* waves, const double* rowmap, const double* colmap,
                    double* left, double* right, double* metric, double* back,
                    double* gradient, bool first, int stress_offset);
#endif
