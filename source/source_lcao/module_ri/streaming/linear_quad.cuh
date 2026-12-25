#ifndef ABACUS_RIRS_LINEAR_QUAD_CUH
#define ABACUS_RIRS_LINEAR_QUAD_CUH

#include "sampling_grid.h"

__global__ void linear_sample_grid(const double* points, int s, const double* images,
                                   const double* tables, double* phi, double* psi,
                                   const int* ao_map, const int* aux_map, int count)
{
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    const unsigned int column = sample_column();
    if (k >= s || column >= count) return;
    const double* image = images + size_t(column) * 7;
    const double* q = points + size_t(4) * k;
    const double x = q[0] - image[0];
    const double y = q[1] - image[1];
    const double z = q[2] - image[2];
    const double r = sqrt(x * x + y * y + z * z);
    if (r >= image[6]) return;
    const double u = r < 1e-9 ? 0.0 : z / r;
    const double angle = fabs(x) > 1e-9 ? atan(y / x) + (x < 0.0 ? M_PI : 0.0) : copysign(M_PI / 2.0, y);
    double yl[121];
    double diag = 1.0;
    const int top = int(image[5]);
    for (int m = 0; m <= top; ++m)
    {
        double a = 0.0;
        double b = diag;
        double ratio = 1.0;
        for (int j = 1; j <= 2 * m; ++j) ratio /= j;
        double sn = 0.0;
        double cs = 0.0;
        sincos(m * angle, &sn, &cs);
        for (int l = m; l <= top; ++l)
        {
            const int lm = l * l + (m ? 2 * m - 1 : 0);
            const double c = b * sqrt((2 * l + 1) * (m ? 2.0 : 1.0) * ratio / (4.0 * M_PI));
            yl[lm] = c * cs;
            if (m) yl[lm + 1] = c * sn;
            const double next = ((2 * l + 1) * u * b - (l + m) * a) / (l + 1 - m);
            a = b;
            b = next;
            ratio *= double(l + 1 - m) / (l + 1 + m);
        }
        diag *= -(2 * m + 1) * sqrt(fmax(0.0, 1.0 - u * u));
    }
    const double* tab = tables + size_t(image[3]);
    for (int i = 0; i < int(image[4]); ++i, tab += 5)
    {
        if (r >= tab[0]) continue;
        const double h = tab[1];
        const int j = int(r / h);
        const int l = int(tab[2]);
        const double t = r / h - j;
        const double* p = tables + size_t(tab[3]) + size_t(2) * j;
        const double f = (1.0 - t) * (1.0 - t) * ((1.0 + 2.0 * t) * p[0] + h * t * p[1])
                         + t * t * ((3.0 - 2.0 * t) * p[2] + h * (t - 1.0) * p[3]);
        const int raw = int(tab[4]);
        double* out = nullptr;
        if (raw >= 0)
        {
            if (!phi) continue;
            const int mapped = ao_map ? ao_map[raw] : raw;
            if (mapped < 0) continue;
            out = phi + size_t(mapped) * s;
        }
        else
        {
            if (!psi) continue;
            const int aidx = -raw - 1;
            const int mapped = aux_map ? aux_map[aidx] : aidx;
            if (mapped < 0) continue;
            out = psi + size_t(mapped) * s;
        }
        for (int m = 0; m <= 2 * l; ++m) atomicAdd(out + k + size_t(m) * s, f * yl[l * l + m]);
    }
}

template<bool point>
__global__ void linear_ionic_sample(const double* points, int s, const double* images,
                                    const double* tables, const double* phi, const double* psi,
                                    double* result, const int* ao_map, const int* aux_map,
                                    int stress_offset, int count)
{
    const int k = blockIdx.x * blockDim.x + threadIdx.x;
    const unsigned int site = sample_column();
    if (k >= s || site >= count) return;
    const double* image = images + size_t(site) * (point ? 8 : 7);
    const double* q = points + size_t(point ? 7 : 4) * k;
    double x = q[0] - image[0];
    double y = q[1] - image[1];
    double z = q[2] - image[2];
    const double r = sqrt(x * x + y * y + z * z);
    if (r >= image[6] || (point ? !r : r < 1e-12)) return;
    x /= r;
    y /= r;
    z /= r;
    const int top = int(image[5]);
    double yl[121];
    double dx[121];
    double dy[121];
    double dz[121];
    double re = 1.0;
    double im = 0.0;
    double prev_re = 0.0;
    double prev_im = 0.0;
    for (int m = 0; m <= top; ++m)
    {
        double a = 0.0;
        double b = 1.0;
        double da = 0.0;
        double db = 0.0;
        double ratio = 1.0;
        for (int j = 1; j <= 2 * m; ++j) ratio /= j;
        const double rx = -m * (2 * m - 1) * prev_re;
        const double ix = -m * (2 * m - 1) * prev_im;
        for (int l = m; l <= top; ++l)
        {
            const int lm = l * l + (m ? 2 * m - 1 : 0);
            const double c = sqrt((2 * l + 1) * (m ? 2.0 : 1.0) * ratio / (4.0 * M_PI));
            yl[lm] = c * b * re;
            dx[lm] = c * b * rx;
            dy[lm] = -c * b * ix;
            dz[lm] = c * db * re;
            if (m)
            {
                yl[lm + 1] = c * b * im;
                dx[lm + 1] = c * b * ix;
                dy[lm + 1] = c * b * rx;
                dz[lm + 1] = c * db * im;
            }
            const double next = ((2 * l + 1) * z * b - (l + m) * a) / (l + 1 - m);
            const double dn = ((2 * l + 1) * (b + z * db) - (l + m) * da) / (l + 1 - m);
            a = b;
            b = next;
            da = db;
            db = dn;
            ratio *= double(l + 1 - m) / (l + 1 + m);
        }
        prev_re = re;
        prev_im = im;
        re = -(2 * m + 1) * (x * prev_re - y * prev_im);
        im = -(2 * m + 1) * (y * prev_re + x * prev_im);
    }
    if (point && r < 1e-9)
    {
        for (int j = 0; j < (top + 1) * (top + 1); ++j)
        {
            if (j) yl[j] = 0.0;
            dx[j] = 0.0;
            dy[j] = 0.0;
            dz[j] = 0.0;
        }
    }
    const double* tab = tables + size_t(image[3]);
    double radial = 0.0;
    double gx = 0.0;
    double gy = 0.0;
    double gz = 0.0;
    for (int i = 0; i < int(image[4]); ++i, tab += 5)
    {
        if (r >= tab[0]) continue;
        const double h = tab[1];
        const int j = int(r / h);
        const int l = int(tab[2]);
        const double t = r / h - j;
        const double* p = tables + size_t(tab[3]) + size_t(2) * j;
        const double f = (1.0 - t) * (1.0 - t) * ((1.0 + 2.0 * t) * p[0] + h * t * p[1])
                         + t * t * ((3.0 - 2.0 * t) * p[2] + h * (t - 1.0) * p[3]);
        const double df = 6.0 * t * (1.0 - t) * (p[2] - p[0]) / h
                          + (1.0 - t) * (1.0 - 3.0 * t) * p[1] + t * (3.0 * t - 2.0) * p[3];
        const int raw = int(tab[4]);
        const double* src = nullptr;
        int mapped = -1;
        if (raw >= 0)
        {
            if (!phi) continue;
            mapped = ao_map ? ao_map[raw] : raw;
            src = phi;
        }
        else
        {
            if (!psi) continue;
            const int aidx = -raw - 1;
            mapped = aux_map ? aux_map[aidx] : aidx;
            src = psi;
        }
        if (mapped < 0) continue;
        for (int m = 0; m <= 2 * l; ++m)
        {
            const int lm = l * l + m;
            const size_t index = k + size_t(mapped + m) * s;
            const double weight = src[index];
            radial += df * weight * yl[lm];
            gx += f * weight * dx[lm];
            gy += f * weight * dy[lm];
            gz += f * weight * dz[lm];
        }
    }
    radial -= (x * gx + y * gy + z * gz) / r;
    if (point)
    {
        const int a = int(q[3]);
        const int b = int(image[7]);
        const double grad[3] = {gx / r + x * radial, gy / r + y * radial, gz / r + z * radial};
        for (int i = 0; i < 3; ++i)
        {
            if (!grad[i]) continue;
            if (a != b)
            {
                atomicAdd(result + 3 * b + i, grad[i]);
                atomicAdd(result + 3 * a + i, -grad[i]);
            }
            if (stress_offset)
            {
                for (int j = 0; j < 3; ++j)
                {
                    const double moment = grad[i] * (image[j] - q[4 + j]);
                    atomicAdd(result + stress_offset + 3 * i + j, moment);
                }
            }
        }
        return;
    }
    const size_t column = size_t(3) * site;
    atomicAdd(result + column, gx / r + x * radial);
    atomicAdd(result + column + 1, gy / r + y * radial);
    atomicAdd(result + column + 2, gz / r + z * radial);
}

__global__ void linear_square_gram_kernel(int rows, int cols, bool diagonal, double ridge,
                                          const double* gmat, double* qmat)
{
    const size_t total = size_t(rows) * cols;
    const size_t idx = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= total) return;
    const double val = gmat[idx];
    double sq = val * val;
    if (diagonal)
    {
        const int i = int(idx % rows);
        const int j = int(idx / rows);
        if (i == j)
        {
            const double floor_val = sq > 1e-30 ? sq : 1e-30;
            sq += ridge * floor_val;
        }
    }
    qmat[idx] = sq;
}

__global__ void linear_gram_adjoint_kernel(int rows, int cols, bool diagonal, double ridge,
                                           const double* gmat, double* wmat)
{
    const size_t total = size_t(rows) * cols;
    const size_t idx = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= total) return;
    const double val = gmat[idx];
    double factor = -val;
    if (diagonal)
    {
        const int i = int(idx % rows);
        const int j = int(idx / rows);
        if (i == j && val * val > 1e-30) factor *= (1.0 + ridge);
    }
    wmat[idx] *= factor;
}

extern "C" void linear_quad_batch(cublasHandle_t handle, int n_act, int m_act, int p_act, int s,
                                  int img_count, const double* points, const double* images,
                                  const double* tables, const int* ao_map, const int* aux_map,
                                  double* phi, double* psi, const double* xd_act, double* o_buf,
                                  double* a_buf, int nblk, const int* blk_rows, const int* blk_cols,
                                  const int* row_off, const int* col_off, const size_t* blk_off,
                                  const double* c_dev, double* y_dev, double* back_dev,
                                  double* grad_out, bool reverse, bool ionic)
{
    if (!s || !n_act) return;
    sampling_clear(phi, size_t(s) * m_act);
    sampling_clear(psi, size_t(s) * p_act);
    if (img_count > 0)
    {
        const dim3 grid = sampling_grid((size_t(s) + 127) / 128, img_count);
        linear_sample_grid<<<grid, 128>>>(points, s, images, tables, phi, psi, ao_map, aux_map, img_count);
        sampling_check("RI-RS linear basis samples");
    }
    const double one = 1.0;
    const double zero = 0.0;
    if (cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_T, n_act, s, m_act, &one, xd_act, n_act,
                    phi, s, &zero, o_buf, n_act) != CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error("RI-RS linear AO sampling GEMM");
    if (!reverse)
    {
        square<<<dim3((size_t(n_act) + 255) / 256, s), 256>>>(o_buf, points, n_act);
        sampling_check("RI-RS linear square");
        for (int k = 0; k < nblk; ++k)
        {
            const int rk = blk_rows[k];
            const int ck = blk_cols[k];
            if (!rk || !ck) continue;
            const double* o_k = o_buf + row_off[k];
            const double* psi_k = psi + size_t(col_off[k]) * s;
            double* y_k = y_dev + blk_off[k];
            if (cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, rk, ck, s, &one, o_k, n_act,
                            psi_k, s, &one, y_k, rk) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS linear forward Y GEMM");
        }
        return;
    }
    for (int k = 0; k < nblk; ++k)
    {
        const int rk = blk_rows[k];
        const int ck = blk_cols[k];
        if (!rk || !ck) continue;
        const double* c_k = c_dev + blk_off[k];
        const double* psi_k = psi + size_t(col_off[k]) * s;
        double* a_k = a_buf + row_off[k];
        if (cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_T, rk, s, ck, &one, c_k, rk,
                        psi_k, s, &zero, a_k, n_act) != CUBLAS_STATUS_SUCCESS)
            throw std::runtime_error("RI-RS linear reverse A GEMM");
    }
    if (ionic)
    {
        sampling_clear(grad_out, size_t(s) + size_t(3) * img_count);
        ionic_pairs<<<dim3((size_t(n_act) + 255) / 256, s), 256>>>(o_buf, a_buf, points, n_act, grad_out);
        sampling_check("RI-RS linear ionic pairs");
        if (cublasDgemm(handle, CUBLAS_OP_T, CUBLAS_OP_N, s, m_act, n_act, &one, o_buf, n_act,
                        xd_act, n_act, &zero, phi, s) != CUBLAS_STATUS_SUCCESS)
            throw std::runtime_error("RI-RS linear phi_bar GEMM");
        for (int k = 0; k < nblk; ++k)
        {
            const int rk = blk_rows[k];
            const int ck = blk_cols[k];
            if (!rk || !ck) continue;
            const double* a_k = a_buf + row_off[k];
            const double* c_k = c_dev + blk_off[k];
            double* psi_k = psi + size_t(col_off[k]) * s;
            if (cublasDgemm(handle, CUBLAS_OP_T, CUBLAS_OP_N, s, ck, rk, &one, a_k, n_act,
                            c_k, rk, &zero, psi_k, s) != CUBLAS_STATUS_SUCCESS)
                throw std::runtime_error("RI-RS linear psi_bar GEMM");
        }
        if (img_count > 0)
        {
            const dim3 grid = sampling_grid((size_t(s) + 127) / 128, img_count);
            linear_ionic_sample<false><<<grid, 128>>>(points, s, images, tables, phi, psi,
                                                      grad_out + s, ao_map, aux_map, 0, img_count);
            sampling_check("RI-RS linear ionic samples");
        }
        return;
    }
    response<<<dim3((size_t(n_act) + 255) / 256, s), 256>>>(o_buf, a_buf, points, n_act);
    sampling_check("RI-RS linear response");
    if (cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, n_act, m_act, s, &one, o_buf, n_act,
                    phi, s, &one, back_dev, n_act) != CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error("RI-RS linear reverse back GEMM");
}

extern "C" void linear_point_response(int rows, int count, int stress_offset, const double* q,
                                      const double* images, const double* tables, const int* ao_map,
                                      const double* bars, double* forces)
{
    if (!rows || !count) return;
    const size_t blocks = (size_t(rows) + 127) / 128;
    const dim3 grid = sampling_grid(blocks, count);
    linear_ionic_sample<true><<<grid, 128>>>(q, rows, images, tables, bars, nullptr, forces,
                                             ao_map, nullptr, stress_offset, count);
    sampling_check("RI-RS linear point response");
}

extern "C" void linear_square_gram(int rows, int cols, bool diagonal, double ridge,
                                   const double* gmat, double* qmat)
{
    const size_t total = size_t(rows) * cols;
    if (!total) return;
    const size_t blocks = (total + 255) / 256;
    linear_square_gram_kernel<<<blocks, 256>>>(rows, cols, diagonal, ridge, gmat, qmat);
    sampling_check("RI-RS linear square gram");
}

extern "C" void linear_gram_adjoint(int rows, int cols, bool diagonal, double ridge,
                                    const double* gmat, double* wmat)
{
    const size_t total = size_t(rows) * cols;
    if (!total) return;
    const size_t blocks = (total + 255) / 256;
    linear_gram_adjoint_kernel<<<blocks, 256>>>(rows, cols, diagonal, ridge, gmat, wmat);
    sampling_check("RI-RS linear gram adjoint");
}
#endif
