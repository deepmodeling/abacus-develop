#ifndef RIRS_DISTRIBUTED_FIT_H
#define RIRS_DISTRIBUTED_FIT_H

#include "distributed_linalg.h"
#include <memory>

namespace rirs
{
namespace distributed
{
constexpr double lambda = 1e-8;

inline Row diagonals(const Matrix& layout, const Row& gram)
{
    const int block = layout.grid.block;
    Row scale(layout.m);
    for (int j = 0; j < layout.cols; ++j)
    {
        const int d = layout.col(j);
        if (d / block % layout.grid.nr == layout.grid.ir)
        {
            const int i = d / block / layout.grid.nr * block + d % block;
            scale[d] = 1. / std::max(1e-15, gram[i + size_t(j) * layout.rows]);
        }
    }
    Parallel_Reduce::reduce_all(scale.data(), layout.m);
    return scale;
}

// A = diag(s) (G .* G) diag(s) + lambda I, s_i = 1/max(G_ii, 1e-15).
// Without scaling the same panels give the unregularized energy metric.
inline void square_gram(Matrix& a, const Row& gram, const Row* scale)
{
    if (!a.elements) return;
    const int block = std::min(a.grid.block, a.cols);
    Row panel(size_t(a.rows) * block);
    for (int first = 0; first < a.cols;)
    {
        const int width = std::min(block, a.cols - first);
        #pragma omp parallel for
        for (int j = 0; j < width; ++j)
        {
            const int col = a.col(j + first);
            for (int i = 0; i < a.rows; ++i)
            {
                const int row = a.row(i);
                const double g = gram[i + size_t(first + j) * a.rows];
                double value = g * g;
                if (scale)
                {
                    value *= (*scale)[row] * (*scale)[col];
                    if (row == col) value += lambda;
                }
                panel[i + size_t(j) * a.rows] = value;
            }
        }
        upload(a.ptr() + size_t(first) * a.rows, panel.data(), size_t(width) * a.rows);
        first += width;
    }
}

inline double contract_and_normalize(Matrix& w, const Row& gram)
{
    long double total = 0.;
    w.transform([&](double* panel, int first, int width) {
        long double sum = 0.;
        #pragma omp parallel for reduction(+:sum)
        for (int j = 0; j < width; ++j)
        {
            const int col = w.col(first + j);
            for (int i = 0; i < w.rows; ++i)
            {
                const double g = gram[i + size_t(first + j) * w.rows];
                double& value = panel[i + size_t(j) * w.rows];
                sum += value * g * g;
                if (w.row(i) == col) value /= 1. + lambda;
            }
        }
        total += sum;
    });
    double energy = total;
    Parallel_Reduce::reduce_all(energy);
    return energy;
}

inline void apply_gram(Matrix& w, const Row& gram)
{
    w.transform([&](double* panel, int first, int width) {
        #pragma omp parallel for
        for (int j = 0; j < width; ++j)
        {
            const int col = w.col(first + j);
            for (int i = 0; i < w.rows; ++i)
            {
                double& v = panel[i + size_t(j) * w.rows];
                v *= gram[i + size_t(first + j) * w.rows];
                if (w.row(i) == col) v *= 1. + lambda;
            }
        }
    });
}

inline void metric_response(const Row& kernel, Matrix& zth, Buffer& response)
{
    const int p = zth.m;
    Matrix t(zth.grid, p, p);
    load_whitening(t, kernel);
    Matrix right(zth.grid, p, p);
    product(right, zth, t, CUBLAS_OP_N, CUBLAS_OP_T, 1., 0.);
    product(zth, t, right, CUBLAS_OP_N, CUBLAS_OP_N, -1., 0.);
    if (!zth.elements)
    {
        response.clear();
        return;
    }
    std::swap(response.data, zth.storage.data);
    std::swap(response.capacity, zth.storage.capacity);
}

// On entry Y and XD have unique grid-row owners. On exit XD is followed
// by the matching rows of B T^T. No process ever owns a full G, Y or V.
inline double fit(Grid& grid, int n, int m, int p, const Row& kernel, Row& x,
                  Row& xd, Row& y, Row* u, Buffer* dv)
{
    Matrix z(grid, n, p);
    {
        Matrix rhs(grid, n, p);
        rhs.redistribute(y.data(), true);
        Row().swap(y);
        Matrix t(grid, p, p);
        load_whitening(t, kernel);
        product(z, rhs, t, CUBLAS_OP_N, CUBLAS_OP_N, 1., 0.);
    }
    Row gram;
    Matrix a(grid, n, n);
    {
        Matrix samples(grid, n, m);
        Matrix density(grid, n, m);
        samples.redistribute(x.data(), true);
        density.redistribute(xd.data(), true);
        product(a, density, samples, CUBLAS_OP_N, CUBLAS_OP_T, 1., 0.);
        a.save(gram);
    }
    const Row scale = diagonals(a, gram);
    Row local_scale(a.rows);
    for (int i = 0; i < a.rows; ++i) local_scale[i] = scale[a.row(i)];
    square_gram(a, gram, &scale);
    factor(a, "regularized G factorization");
    solve(a, z, local_scale);
    std::unique_ptr<Matrix> b;
    std::unique_ptr<Matrix> zth;
    if (u)
    {
        b.reset(new Matrix(grid, n, p));
        {
            Matrix g2(grid, n, n);
            square_gram(g2, gram, nullptr);
            product(*b, g2, z, CUBLAS_OP_N, CUBLAS_OP_N, 1., 0.);
        }
        if (dv)
        {
            zth.reset(new Matrix(grid, p, p));
            product(*zth, z, *b, CUBLAS_OP_T, CUBLAS_OP_N, 1., 0.);
        }
        solve(a, *b, local_scale);
    }
    a.release();
    Matrix w(grid, n, n);
    product(w, z, z, CUBLAS_OP_N, CUBLAS_OP_T, 1., 0.);
    const double energy = contract_and_normalize(w, gram);
    if (!u) return energy;
    product(w, *b, z, CUBLAS_OP_N, CUBLAS_OP_T, -1., 1.);
    product(w, z, *b, CUBLAS_OP_N, CUBLAS_OP_T, -1., 1.);
    z.release();
    apply_gram(w, gram);
    Row().swap(gram);
    const size_t local_n = x.size() / m;
    {
        Matrix samples(grid, n, m);
        Matrix result(grid, n, m);
        samples.redistribute(x.data(), true);
        product(result, w, samples, CUBLAS_OP_N, CUBLAS_OP_N, 1., 0.);
        u->resize(x.size());
        result.redistribute(u->data(), false);
    }
    w.release();
    {
        Matrix t(grid, p, p);
        load_whitening(t, kernel);
        Matrix adjoint(grid, n, p);
        product(adjoint, *b, t, CUBLAS_OP_N, CUBLAS_OP_T, 1., 0.);
        b.reset();
        xd.resize(local_n * (size_t(m) + p));
        double* tail = local_n ? xd.data() + x.size() : nullptr;
        adjoint.redistribute(tail, false);
    }
    if (dv) metric_response(kernel, *zth, *dv);
    return energy;
}
}
}
#endif
