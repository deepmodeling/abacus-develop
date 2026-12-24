#ifndef ABACUS_RIRS_TRANSFER_SOLVE_H
#define ABACUS_RIRS_TRANSFER_SOLVE_H

#include "distributed_fit.h"

namespace rirs
{
namespace distributed
{
// B and G enter as sample rows and leave as the corresponding adjoints.
// The zero-translation diagonal of the regularizer has no Fourier phase.
template<class T>
struct TransferRows
{
    std::vector<T> gram;
    std::vector<T> rhs;
    Row diagonal;
};

template<class T>
void prepare_gram(Tile<T>& a, const Row& scale)
{
    a.transform([&](T* panel, int first, int width) {
        #pragma omp parallel for
        for (int j = 0; j < width; ++j)
        {
            const int col = a.col(first + j);
            for (int i = 0; i < a.rows; ++i)
            {
                const int row = a.row(i);
                T& value = panel[i + size_t(j) * a.rows];
                value *= scale[row] * scale[col];
                if (row == col) value = std::real(value) + lambda;
            }
        }
    });
}

template<class T>
double contraction(const Tile<T>& a, const Tile<T>& b, Row& diagonal)
{
    long double energy = 0.;
    const int width = a.grid.panel_width(a.cols);
    std::vector<T> left(size_t(width) * a.rows);
    std::vector<T> right(left.size());
    for (int j = 0; j < a.cols; j += width)
    {
        const int cols = std::min(width, a.cols - j);
        const size_t count = size_t(cols) * a.rows;
        const size_t start = size_t(j) * a.rows;
        download(left.data(), a.ptr() + start, count);
        download(right.data(), b.ptr() + start, count);
        #pragma omp parallel for reduction(+:energy)
        for (int i = 0; i < a.rows; ++i)
        {
            double value = 0.;
            for (int k = 0; k < cols; ++k)
            {
                const size_t index = i + size_t(k) * a.rows;
                value += std::real(std::conj(left[index]) * right[index]);
            }
            if (diagonal.empty()) energy += value;
            else diagonal[a.row(i)] -= 2. * lambda * value;
        }
    }
    return energy;
}

// T = chol(V)^-H, Q = G + lambda diag(|A_0|^2), Z = Q^-1 B T,
// L = Q^-1 G Z. Compute -T Z^H G Z T^H before overwriting G Z.
template<class T>
double solve_transfer(Grid& grid, int n, int p, const Row& scale, TransferRows<T>& rows,
                      std::vector<T>& metric, std::vector<T>* response)
{
    const cublasOperation_t adjoint = Tile<T>::adjoint;
    std::vector<T> packed;
    Tile<T> z(grid, n, p);
    {
        Tile<T> v(grid, p, p);
        v.load(metric);
        std::vector<T>().swap(metric);
        whiten(v, packed);
        load_whitening(v, packed);
        Tile<T> b(grid, n, p);
        b.redistribute(rows.rhs.data(), true);
        product(z, b, v, CUBLAS_OP_N, CUBLAS_OP_N, 1., 0.);
    }
    Tile<T> a(grid, n, n);
    a.redistribute(rows.gram.data(), true);
    Row local_scale(a.rows);
    for (int i = 0; i < a.rows; ++i) local_scale[i] = scale[a.row(i)];
    prepare_gram(a, scale);
    factor(a, "Bloch regularized Gram is not positive definite");
    solve(a, z, local_scale);
    Tile<T> l(grid, n, p);
    {
        Tile<T> g(grid, n, n);
        g.redistribute(rows.gram.data(), true);
        product(l, g, z, CUBLAS_OP_N, CUBLAS_OP_N, 1., 0.);
    }
    Row empty;
    double energy = contraction(z, l, empty);
    Parallel::reduce_all(energy, grid.domain);
    std::unique_ptr<Tile<T>> dz;
    if (response)
    {
        dz.reset(new Tile<T>(grid, p, p));
        product(*dz, z, l, adjoint, CUBLAS_OP_N, 1., 0.);
    }
    solve(a, l, local_scale);
    a.release();
    rows.diagonal.assign(n, 0.);
    contraction(z, l, rows.diagonal);
    Parallel::reduce_all(rows.diagonal.data(), n, grid.domain);
    {
        Tile<T> w(grid, n, n);
        product(w, z, z, CUBLAS_OP_N, adjoint, 1., 0.);
        product(w, l, z, CUBLAS_OP_N, adjoint, -1., 1.);
        product(w, z, l, CUBLAS_OP_N, adjoint, -1., 1.);
        z.release();
        w.redistribute(rows.gram.data(), false);
    }
    Tile<T> t(grid, p, p);
    load_whitening(t, packed);
    std::vector<T>().swap(packed);
    {
        Tile<T> bar(grid, n, p);
        product(bar, l, t, CUBLAS_OP_N, adjoint, 1., 0.);
        l.release();
        bar.redistribute(rows.rhs.data(), false);
    }
    if (response)
    {
        Tile<T> right(grid, p, p);
        product(right, *dz, t, CUBLAS_OP_N, adjoint, 1., 0.);
        product(*dz, t, right, CUBLAS_OP_N, CUBLAS_OP_N, -1., 0.);
        dz->save(*response);
    }
    return energy;
}
}
}
#endif
