#ifndef ABACUS_RIRS_FIT_H
#define ABACUS_RIRS_FIT_H

#include "linalg.h"
#include <algorithm>
#include <complex>
#include <memory>
#include <utility>
#include <vector>

namespace rirs
{
namespace distributed
{
constexpr double lambda = 1e-8;

// B and G enter as sample rows and leave as the corresponding adjoints.
// The zero-translation diagonal of the regularizer has no Fourier phase.
template<class T>
struct TransferRows
{
    std::vector<T> gram;
    std::vector<T> rhs;
    Row diagonal;
};

// Only Gamma constructs A = XD X^T here. Its energy metric G is A .* A.
// For Bloch transfers the caller has already folded G with the q phase.
inline Row diagonals(const Matrix& a, const Row& gram)
{
    Row scale(a.m);
    for (int j = 0; j < a.cols; ++j)
    {
        const int d = a.col(j);
        const int i = a.grid.local_row(d);
        if (i < 0) continue;
        const double value = gram[i + size_t(j) * a.rows];
        scale[d] = 1. / std::max(1e-15, value);
    }
    Parallel::reduce_all(scale.data(), a.m, a.grid.domain);
    return scale;
}

// Factor S G S + lambda I and use S on both sides of each solve.
template<class T>
T regularized(T value, int row, int col, const Row& scale)
{
    value *= scale[row] * scale[col];
    if (row == col) value = std::real(value) + lambda;
    return value;
}

// Generate the squared panels from host A without retaining another device tile.
inline void square_gram(Matrix& a, const Row& gram, const Row* scale)
{
    if (!a.elements) return;
    const int block = a.grid.panel_width(a.cols);
    Row panel(size_t(a.rows) * block);
    for (int first = 0; first < a.cols;)
    {
        const int remaining = a.cols - first;
        const int width = std::min(block, remaining);
        const size_t offset = size_t(first) * a.rows;
        #pragma omp parallel for
        for (int j = 0; j < width; ++j)
        {
            const int column = first + j;
            const int col = a.col(column);
            for (int i = 0; i < a.rows; ++i)
            {
                const size_t index = i + size_t(j) * a.rows;
                const double g = gram[offset + index];
                const double value = g * g;
                const int row = a.row(i);
                panel[index] = scale ? regularized(value, row, col, *scale) : value;
            }
        }
        double* destination = a.ptr() + offset;
        const size_t count = size_t(width) * a.rows;
        upload(destination, panel.data(), count);
        first += width;
    }
}

template<class T>
void prepare_gram(Tile<T>& a, const Row& scale)
{
    a.transform([&](T* panel, int first, int width) {
        #pragma omp parallel for
        for (int j = 0; j < width; ++j)
        {
            const int column = first + j;
            const int col = a.col(column);
            for (int i = 0; i < a.rows; ++i)
            {
                const int row = a.row(i);
                T& value = panel[i + size_t(j) * a.rows];
                value = regularized(value, row, col, scale);
            }
        }
    });
}

// Accumulate Re <Z,GZ> or the derivative of the unphased regularizer.
// Empty tile owners contribute zero but still join reductions in their group.
template<class T>
double contraction(const Tile<T>& a, const Tile<T>& b, Row& diagonal)
{
    if (!a.elements) return 0.;
    long double energy = 0.;
    const int width = a.grid.panel_width(a.cols);
    std::vector<T> left(size_t(width) * a.rows);
    std::vector<T> right(left.size());
    for (int j = 0; j < a.cols;)
    {
        const int remaining = a.cols - j;
        const int cols = std::min(width, remaining);
        const size_t count = size_t(cols) * a.rows;
        const size_t start = size_t(j) * a.rows;
        const T* lhs = a.ptr() + start;
        const T* rhs = b.ptr() + start;
        download(left.data(), lhs, count);
        download(right.data(), rhs, count);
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
        j += cols;
    }
    return energy;
}

// Allocate each response when its operands are ready. Reuse the GZ tile for L.
template<class T>
struct FitResponse
{
    std::unique_ptr<Tile<T>> rhs;
    std::unique_ptr<Tile<T>> metric;
};

inline double reduce_energy(double energy, const Grid& grid)
{
    Parallel::reduce_all(energy, grid.domain);
    return energy;
}

// At Gamma the regularizer differentiates through A_ii^2. Remove its
// factor from ZZ^T only, then restore it on the full diagonal in apply_gram.
template<class T>
double contract_and_normalize(Tile<T>& w, const Row& gram)
{
    long double total = 0.;
    w.transform([&](T* panel, int first, int width) {
        long double sum = 0.;
        #pragma omp parallel for reduction(+:sum)
        for (int j = 0; j < width; ++j)
        {
            const int column = first + j;
            const int col = w.col(column);
            for (int i = 0; i < w.rows; ++i)
            {
                const double g = gram[i + size_t(column) * w.rows];
                T& value = panel[i + size_t(j) * w.rows];
                sum += std::real(value) * g * g;
                if (w.row(i) == col) value /= 1. + lambda;
            }
        }
        total += sum;
    });
    const double energy = total;
    return reduce_energy(energy, w.grid);
}

// Q = G + lambda S^-2, Z = Q^-1 B T, L = Q^-1 G Z.
// Reload the unregularized G only while forming G Z. Both solves use one factor.
template<class T, class LoadGram>
double solve_gram(Tile<T>& q, Tile<T>& z, const Row& scale, LoadGram load_gram,
                  FitResponse<T>* bars, bool metric, Row* diagonal, const Row* gamma)
{
    Grid& grid = q.grid;
    double energy = 0.;
    const int n = z.m;
    const int p = z.n;
    const cublasOperation_t adjoint = Tile<T>::adjoint;
    Row local_scale(q.rows);
    for (int i = 0; i < q.rows; ++i) local_scale[i] = scale[q.row(i)];
    load_gram(q, &scale);
    factor(q, "regularized Gram factorization");
    solve(q, z, local_scale);
    if (bars)
    {
        bars->rhs.reset(new Tile<T>(grid, n, p));
        Tile<T>& l = *bars->rhs;
        {
            Tile<T> g(grid, n, n);
            load_gram(g, nullptr);
            product(l, g, z, CUBLAS_OP_N, CUBLAS_OP_N, 1., 0.);
        }
        // Bloch already has G Z on the device. Gamma contracts ZZ^T with
        // the host Gram while normalizing its diagonal below.
        if (diagonal)
        {
            Row empty;
            energy = contraction(z, l, empty);
        }
        if (metric)
        {
            bars->metric.reset(new Tile<T>(grid, p, p));
            product(*bars->metric, z, l, adjoint, CUBLAS_OP_N, 1., 0.);
        }
        solve(q, l, local_scale);
        if (diagonal)
        {
            diagonal->assign(n, 0.);
            contraction(z, l, *diagonal);
            Parallel::reduce_all(diagonal->data(), n, grid.domain);
        }
    }
    // The factor and ZZ^H have identical layouts. Reuse the tile in place.
    product(q, z, z, CUBLAS_OP_N, adjoint, 1., 0.);
    if (gamma) energy = contract_and_normalize(q, *gamma);
    else energy = reduce_energy(energy, grid);
    if (bars)
    {
        product(q, *bars->rhs, z, CUBLAS_OP_N, adjoint, -1., 1.);
        product(q, z, *bars->rhs, CUBLAS_OP_N, adjoint, -1., 1.);
    }
    z.release();
    return energy;
}

// Transform Z^H G Z into -T (Z^H G Z) T^H in the original BLACS layout.
template<class T>
void metric_response(const Tile<T>& t, Tile<T>& zth)
{
    Tile<T> right(t.grid, t.m, t.n);
    product(right, zth, t, CUBLAS_OP_N, Tile<T>::adjoint, 1., 0.);
    product(zth, t, right, CUBLAS_OP_N, CUBLAS_OP_N, -1., 0.);
}

inline void take_metric(Matrix& zth, Buffer& response)
{
    if (!zth.elements)
    {
        response.clear();
        return;
    }
    std::swap(response.data, zth.storage.data);
    std::swap(response.capacity, zth.storage.capacity);
}

// Standalone Gamma response for callers holding only the packed factor.
inline void metric_response(const Row& kernel, Matrix& zth, Buffer& response)
{
    Matrix t(zth.grid, zth.m, zth.n);
    load_whitening(t, kernel);
    metric_response(t, zth);
    take_metric(zth, response);
}

// Reuse T for the RHS and metric adjoints. Return L T^H to the sample owners.
template<class T>
void backtransform(const std::vector<T>& packed, FitResponse<T>& bars, T* rhs)
{
    Grid& grid = bars.rhs->grid;
    const int n = bars.rhs->m;
    const int p = bars.rhs->n;
    const cublasOperation_t adjoint = Tile<T>::adjoint;
    Tile<T> t(grid, p, p);
    load_whitening(t, packed);
    {
        Tile<T> b(grid, n, p);
        product(b, *bars.rhs, t, CUBLAS_OP_N, adjoint, 1., 0.);
        bars.rhs.reset();
        b.redistribute(rhs, false);
    }
    if (bars.metric) metric_response(t, *bars.metric);
}

// Convert the Gamma Gram response back through G = A .* A.
inline void apply_gram(Matrix& w, const Row& gram)
{
    w.transform([&](double* panel, int first, int width) {
        #pragma omp parallel for
        for (int j = 0; j < width; ++j)
        {
            const int column = first + j;
            const int col = w.col(column);
            for (int i = 0; i < w.rows; ++i)
            {
                double& v = panel[i + size_t(j) * w.rows];
                v *= gram[i + size_t(column) * w.rows];
                if (w.row(i) == col) v *= 1. + lambda;
            }
        }
    });
}

// Y and XD start on their sample owners. Append L T^T to XD when
// derivatives are requested. The metric response stays on the BLACS grid.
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
    Matrix q(grid, n, n);
    {
        Matrix samples(grid, n, m);
        Matrix density(grid, n, m);
        samples.redistribute(x.data(), true);
        density.redistribute(xd.data(), true);
        product(q, density, samples, CUBLAS_OP_N, CUBLAS_OP_T, 1., 0.);
        q.save(gram);
    }
    const Row scale = diagonals(q, gram);
    FitResponse<double> bars;
    FitResponse<double>* response = u ? &bars : nullptr;
    const bool metric = dv != nullptr;
    const double energy = solve_gram(q, z, scale, [&](Matrix& a, const Row* weights) {
        square_gram(a, gram, weights);
    }, response, metric, nullptr, &gram);
    if (!u) return energy;
    apply_gram(q, gram);
    Row().swap(gram);
    {
        Matrix samples(grid, n, m);
        Matrix adjoint(grid, n, m);
        samples.redistribute(x.data(), true);
        product(adjoint, q, samples, CUBLAS_OP_N, CUBLAS_OP_N, 1., 0.);
        q.release();
        u->resize(x.size());
        adjoint.redistribute(u->data(), false);
    }
    const size_t local_n = x.size() / m;
    const size_t columns = size_t(m) + p;
    const size_t extent = checked_product(local_n, columns);
    xd.resize(extent);
    double* tail = local_n ? xd.data() + x.size() : nullptr;
    backtransform(kernel, bars, tail);
    if (dv) take_metric(*bars.metric, *dv);
    return energy;
}

template<class T>
std::vector<T> transfer_whitening(Grid& grid, int p, std::vector<T>& metric)
{
    Tile<T> v(grid, p, p);
    v.load(metric);
    std::vector<T>().swap(metric);
    std::vector<T> packed;
    whiten(v, packed);
    return packed;
}

// Each transfer has its own V. Preserve Z^H G Z before overwriting G Z.
template<class T>
double solve_transfer(Grid& grid, int n, int p, const Row& scale, TransferRows<T>& rows,
                      const std::vector<T>& packed, std::vector<T>* response)
{
    Tile<T> z(grid, n, p);
    {
        Tile<T> v(grid, p, p);
        load_whitening(v, packed);
        Tile<T> b(grid, n, p);
        b.redistribute(rows.rhs.data(), true);
        product(z, b, v, CUBLAS_OP_N, CUBLAS_OP_N, 1., 0.);
    }
    Tile<T> q(grid, n, n);
    FitResponse<T> bars;
    const bool need_metric = response != nullptr;
    const double energy = solve_gram(q, z, scale, [&](Tile<T>& a, const Row* weights) {
        a.redistribute(rows.gram.data(), true);
        if (weights) prepare_gram(a, *weights);
    }, &bars, need_metric, &rows.diagonal, nullptr);
    q.redistribute(rows.gram.data(), false);
    q.release();
    backtransform(packed, bars, rows.rhs.data());
    if (response) bars.metric->save(*response);
    return energy;
}
} // namespace distributed
} // namespace rirs
#endif
