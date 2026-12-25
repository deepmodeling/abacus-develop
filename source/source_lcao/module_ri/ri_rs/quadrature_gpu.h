#ifndef ABACUS_RIRS_QUADRATURE_GPU_H
#define ABACUS_RIRS_QUADRATURE_GPU_H

#include "gpu.h"
#include "orbital_grid.h"
#include "kernels.h"
#include <cmath>
#include <cublas_v2.h>
#include <cuda_runtime.h>
#include <stdexcept>
#include <vector>

// The last z slice may contain inactive image columns.
__device__ inline unsigned int sample_column()
{
    return blockIdx.y + blockIdx.z * gridDim.y;
}

__global__ void square(double* o, const double* q, int n);
__global__ void response(double* o, const double* a, const double* q, int n);
__global__ void ionic_pairs(double* o, double* back, const double* q, int n, double* dw);

namespace rirs
{
inline void transform(cublasHandle_t h, int rows, int cells, double* x, double* matrix, double* out, bool inverse)
{
    const double one = 1.0;
    const double zero = 0.0;
    const cublasOperation_t op = inverse ? CUBLAS_OP_T : CUBLAS_OP_N;
    if (cublasDgemm(h, CUBLAS_OP_N, op, rows, cells, cells, &one, x, rows, matrix, cells, &zero, out, rows))
        throw std::runtime_error("periodic basis transform");
}

// Dense tiles only remap AO columns. Local tiles independently compact AO
// and auxiliary columns. A negative mapped index drops the entire shell.
struct LocalColumns
{
    const int* ao;
    const int* aux;
};

__device__ inline int orbital_column(int raw, const double* mapping)
{
    if (raw < 0) return -raw - 1;
    return mapping ? int(mapping[raw]) : raw;
}

__device__ inline int orbital_column(int raw, LocalColumns columns)
{
    const int first = raw < 0 ? -raw - 1 : raw;
    const int* map = raw < 0 ? columns.aux : columns.ao;
    return map ? map[first] : first;
}

__device__ inline RadialSample sample_radial(const double* tables, const double* shell, double r)
{
    const double h = shell[1];
    const double q = r / h;
    const int j = int(q);
    const double t = q - j;
    const double* p = tables + size_t(shell[3]) + size_t(2) * j;
    return hermite_radial(p, h, t);
}

struct AngularDerivative
{
    double dx[orbital_harmonics];
    double dy[orbital_harmonics];
    double dz[orbital_harmonics];
};

// Use the same Legendre recurrence and real-harmonic order on both paths.
// Values keep the original polar-axis convention. Derivatives use Cartesian
// polynomials in the unit vector, avoiding division by sin(theta).
template<bool gradient>
__device__ inline void real_harmonics(int top, double x, double y, double z, double r,
                                     double* yl, AngularDerivative* d)
{
    double angle = 0.0;
    double diag = 1.0;
    double re = 1.0;
    double im = 0.0;
    double prev_re = 0.0;
    double prev_im = 0.0;
    if (!gradient)
    {
        z = r < 1.e-9 ? 0.0 : z / r;
        const double half_pi = M_PI / 2.0;
        if (fabs(x) > 1.e-9)
        {
            const double ratio = y / x;
            angle = atan(ratio) + (x < 0.0 ? M_PI : 0.0);
        }
        else angle = copysign(half_pi, y);
    }
    for (int m = 0; m <= top; ++m)
    {
        double a = 0.0;
        double b = gradient ? 1.0 : diag;
        double da = 0.0;
        double db = 0.0;
        double ratio = 1.0;
        for (int j = 1; j <= 2 * m; ++j) ratio /= j;
        const double rx = -m * (2 * m - 1) * prev_re;
        const double ix = -m * (2 * m - 1) * prev_im;
        const double phase = m * angle;
        if (!gradient) sincos(phase, &im, &re);
        for (int l = m; l <= top; ++l)
        {
            const int lm = l * l + (m ? 2 * m - 1 : 0);
            const double norm = (2 * l + 1) * (m ? 2.0 : 1.0) * ratio / (4.0 * M_PI);
            const double c = sqrt(norm);
            yl[lm] = c * b * re;
            if (m) yl[lm + 1] = c * b * im;
            if (gradient)
            {
                d->dx[lm] = c * b * rx;
                d->dy[lm] = -c * b * ix;
                d->dz[lm] = c * db * re;
                if (m)
                {
                    d->dx[lm + 1] = c * b * ix;
                    d->dy[lm + 1] = c * b * rx;
                    d->dz[lm + 1] = c * db * im;
                }
                const double dn = ((2 * l + 1) * (b + z * db) - (l + m) * da) / (l + 1 - m);
                da = db;
                db = dn;
            }
            const double next = ((2 * l + 1) * z * b - (l + m) * a) / (l + 1 - m);
            a = b;
            b = next;
            ratio *= double(l + 1 - m) / (l + 1 + m);
        }
        if (gradient)
        {
            prev_re = re;
            prev_im = im;
            re = -(2 * m + 1) * (x * prev_re - y * prev_im);
            im = -(2 * m + 1) * (y * prev_re + x * prev_im);
        }
        else
        {
            const double sin_sq = 1.0 - z * z;
            const double positive = fmax(0.0, sin_sq);
            diag *= -(2 * m + 1) * sqrt(positive);
        }
    }
}
} // namespace rirs

// Each image contributes to all m components of a shell. A second panel
// holds the imaginary part for translated Bloch samples.
template<class Columns>
__global__ void sample_grid(const double* points, int s, const double* images, const double* tables,
                            double* phi, double* psi, Columns mapping, int count,
                            const double* phases, size_t panel)
{
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    const unsigned int site = sample_column();
    if (k >= s || site >= count) return;
    const double* image = images + size_t(site) * 7;
    const double* q = points + size_t(4) * k;
    const double x = q[0] - image[0];
    const double y = q[1] - image[1];
    const double z = q[2] - image[2];
    const double radius_sq = x * x + y * y + z * z;
    const double r = sqrt(radius_sq);
    if (r >= image[6]) return;
    const int top = int(image[5]);
    double yl[rirs::orbital_harmonics];
    rirs::real_harmonics<false>(top, x, y, z, r, yl, nullptr);

    const double* tab = tables + size_t(image[3]);
    for (int i = 0; i < int(image[4]); ++i)
    {
        const double* shell = tab + 5 * i;
        if (r >= shell[0]) continue;
        const int raw = int(shell[4]);
        double* out = raw < 0 ? psi : phi;
        if (!out) continue;
        const int first = rirs::orbital_column(raw, mapping);
        if (first < 0) continue;
        const int l = int(shell[2]);
        const rirs::RadialSample radial = rirs::sample_radial(tables, shell, r);
        for (int m = 0; m <= 2 * l; ++m)
        {
            const double value = radial.value * yl[l * l + m];
            double* dst = out + k + size_t(first + m) * s;
            const double re = phases ? phases[2 * site] * value : value;
            atomicAdd(dst, re);
            if (panel)
            {
                const double im = phases[2 * site + 1] * value;
                double* imaginary = dst + panel;
                atomicAdd(imaginary, im);
            }
        }
    }
}

// The sampling point follows its owner. Even when the image belongs to the
// same atom, its separation from the owner contributes to the virial.
__device__ inline void point_gradient(const double* q, const double* image, const double* grad,
                                      double* forces, int stress_offset)
{
    const int owner = int(q[3]);
    const int atom = int(image[7]);
    double* image_force = forces + size_t(3) * atom;
    double* owner_force = forces + size_t(3) * owner;
    for (int i = 0; i < 3; ++i)
    {
        if (!grad[i]) continue;
        if (owner != atom)
        {
            const double opposite = -grad[i];
            atomicAdd(&image_force[i], grad[i]);
            atomicAdd(&owner_force[i], opposite);
        }
        if (stress_offset)
        {
            double* tensor_row = forces + stress_offset + 3 * i;
            for (int j = 0; j < 3; ++j)
            {
                const double moment = grad[i] * (image[j] - q[4 + j]);
                atomicAdd(&tensor_row[j], moment);
            }
        }
    }
}

// Periodic projection needs three derivative panels. Otherwise contract
// against the incoming orbital adjoints and accumulate per image or atom.
template<bool sample, bool point, class Columns>
__global__ void ionic_sample(const double* points, int s, const double* images, const double* tables,
                             const double* phi, const double* psi, double* result, Columns mapping,
                             int groups, size_t width, int count)
{
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    const unsigned int site = sample_column();
    if (k >= s || site >= count) return;
    const double* image = images + size_t(site) * (point ? 8 : 7);
    const double* q = points + size_t(point ? 7 : 4) * k;
    double x = q[0] - image[0];
    double y = q[1] - image[1];
    double z = q[2] - image[2];
    const double radius_sq = x * x + y * y + z * z;
    const double r = sqrt(radius_sq);
    if (r >= image[6] || (point ? !r : r < 1.e-12)) return;
    x /= r;
    y /= r;
    z /= r;
    const int top = int(image[5]);
    double yl[rirs::orbital_harmonics];
    rirs::AngularDerivative d;
    rirs::real_harmonics<true>(top, x, y, z, r, yl, &d);
    // Match grad_Ylm_Real near the origin, including the nonzero s orbital.
    if (point && r < 1.e-9)
    {
        for (int j = 0; j < (top + 1) * (top + 1); ++j)
        {
            if (j) yl[j] = 0.0;
            d.dx[j] = 0.0;
            d.dy[j] = 0.0;
            d.dz[j] = 0.0;
        }
    }
    double radial = 0.0;
    double gx = 0.0;
    double gy = 0.0;
    double gz = 0.0;
    const double* tab = tables + size_t(image[3]);
    for (int i = 0; i < int(image[4]); ++i)
    {
        const double* shell = tab + 5 * i;
        if (r >= shell[0]) continue;
        const int raw = int(shell[4]);
        const double* src = raw < 0 ? psi : phi;
        if (!sample && !src) continue;
        const int first = rirs::orbital_column(raw, mapping);
        if (first < 0) continue;
        const int l = int(shell[2]);
        const rirs::RadialSample f = rirs::sample_radial(tables, shell, r);
        for (int m = 0; m <= 2 * l; ++m)
        {
            const int lm = l * l + m;
            const size_t index = k + size_t(first + m) * s;
            if (sample)
            {
                const double dot = x * d.dx[lm] + y * d.dy[lm] + z * d.dz[lm];
                const double component = f.slope * yl[lm] - f.value * dot / r;
                const double dx = x * component + f.value * d.dx[lm] / r;
                const double dy = y * component + f.value * d.dy[lm] / r;
                const double dz = z * component + f.value * d.dz[lm] / r;
                double* x_panel = result + index;
                double* y_panel = x_panel + width;
                double* z_panel = y_panel + width;
                atomicAdd(x_panel, dx);
                atomicAdd(y_panel, dy);
                atomicAdd(z_panel, dz);
                continue;
            }
            const double weight = src[index];
            radial += f.slope * weight * yl[lm];
            gx += f.value * weight * d.dx[lm];
            gy += f.value * weight * d.dy[lm];
            gz += f.value * weight * d.dz[lm];
        }
    }
    if (sample) return;
    radial -= (x * gx + y * gy + z * gz) / r;
    const double grad[3] = {gx / r + x * radial, gy / r + y * radial, gz / r + z * radial};
    if (point)
    {
        point_gradient(q, image, grad, result, groups);
        return;
    }
    const size_t column = 3 * (size_t(site) * groups + k / width);
    double* image_gradient = result + column;
    for (int i = 0; i < 3; ++i) atomicAdd(&image_gradient[i], grad[i]);
}
#endif
