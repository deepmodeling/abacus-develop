#include "source_base/kernels/math_ylm_op.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace ModuleBase
{

namespace
{

struct SolidHarmonicYlmTables
{
    std::size_t num_l = 0;
    std::vector<double> norm0;
    std::vector<double> normm;
    std::vector<double> diag_pi;
    std::vector<double> sub_coeff;
    std::vector<double> a_coeff;
    std::vector<double> b_coeff;
};

struct YlmPointContext
{
    std::int64_t ig = 0;
    std::int64_t stride = 0;
    double c_cur = 1.0;
    double s_cur = 0.0;
};

SolidHarmonicYlmTables build_ylm_tables(const int lmax, const double four_pi)
{
    SolidHarmonicYlmTables tables;
    const std::size_t num_l = static_cast<std::size_t>(lmax + 1);
    const std::size_t coeff_size = num_l * num_l;
    const double two_pi = 0.5 * four_pi;

    tables.num_l = num_l;
    tables.norm0.assign(num_l, 0.0);
    tables.normm.assign(num_l, 0.0);
    tables.diag_pi.assign(num_l, 0.0);
    tables.sub_coeff.assign(num_l, 0.0);
    tables.a_coeff.assign(coeff_size, 0.0);
    tables.b_coeff.assign(coeff_size, 0.0);

    for (int l = 0; l <= lmax; ++l)
    {
        const std::size_t idx = static_cast<std::size_t>(l);
        const double two_l_plus_1 = static_cast<double>(2 * l + 1);
        const double ratio0 = two_l_plus_1 / four_pi;
        const double ratiom = two_l_plus_1 / two_pi;
        tables.norm0[idx] = std::sqrt(ratio0);
        tables.normm[idx] = std::sqrt(ratiom);
        tables.sub_coeff[idx] = std::sqrt(two_l_plus_1);
    }

    tables.diag_pi[0] = 1.0;
    for (int m = 1; m <= lmax; ++m)
    {
        const std::size_t cur = static_cast<std::size_t>(m);
        const std::size_t prev = cur - 1;
        const double ratio = static_cast<double>(2 * m - 1) / static_cast<double>(2 * m);
        tables.diag_pi[cur] = -std::sqrt(ratio) * tables.diag_pi[prev];
    }

    for (int m = 0; m <= lmax; ++m)
    {
        for (int l = m + 2; l <= lmax; ++l)
        {
            const std::size_t pos = static_cast<std::size_t>(l) * num_l + static_cast<std::size_t>(m);
            const double denom = static_cast<double>((l - m) * (l + m));
            const double num_b = static_cast<double>((l - m - 1) * (l + m - 1));
            const double b_ratio = num_b / denom;
            tables.a_coeff[pos] = static_cast<double>(2 * l - 1) / std::sqrt(denom);
            tables.b_coeff[pos] = std::sqrt(b_ratio);
        }
    }

    return tables;
}

template <typename FPTYPE>
void store_ylm_channel(
    const int l,
    const int m,
    const double pi_val,
    const SolidHarmonicYlmTables &tables,
    const YlmPointContext &pt,
    FPTYPE *ylm)
{
    const std::size_t l_idx = static_cast<std::size_t>(l);
    const std::int64_t base_lm = static_cast<std::int64_t>(l * l);
    if (m == 0)
    {
        const double y_val = tables.norm0[l_idx] * pi_val;
        ylm[base_lm * pt.stride + pt.ig] = static_cast<FPTYPE>(y_val);
        return;
    }

    const double scale = tables.normm[l_idx] * pi_val;
    const std::int64_t lm_cos = base_lm + static_cast<std::int64_t>(2 * m - 1);
    const std::int64_t lm_sin = lm_cos + 1;
    ylm[lm_cos * pt.stride + pt.ig] = static_cast<FPTYPE>(scale * pt.c_cur);
    ylm[lm_sin * pt.stride + pt.ig] = static_cast<FPTYPE>(scale * pt.s_cur);
}

template <typename FPTYPE>
void eval_ylm_from_coords(
    const int ig,
    const std::int64_t row_stride,
    const int lmax,
    const SolidHarmonicYlmTables &tables,
    const double gx,
    const double gy,
    const double gz,
    FPTYPE *ylm)
{
    const double norm2 = gx * gx + gy * gy + gz * gz;
    const double norm = std::sqrt(norm2);

    double ux = 0.0;
    double uy = (gy >= 0.0) ? 1.0 : -1.0;
    double uz = 0.0;
    if (norm >= 1.0e-9)
    {
        const double inv_r = 1.0 / norm;
        ux = gx * inv_r;
        uy = gy * inv_r;
        uz = gz * inv_r;
    }

    YlmPointContext pt;
    pt.ig = static_cast<std::int64_t>(ig);
    pt.stride = row_stride;

    for (int m = 0; m <= lmax; ++m)
    {
        if (m > 0)
        {
            const double c_prev = pt.c_cur;
            const double s_prev = pt.s_cur;
            pt.c_cur = ux * c_prev - uy * s_prev;
            pt.s_cur = uy * c_prev + ux * s_prev;
        }

        const std::size_t m_idx = static_cast<std::size_t>(m);
        double pi_prev2 = tables.diag_pi[m_idx];
        store_ylm_channel(m, m, pi_prev2, tables, pt, ylm);

        if (m + 1 > lmax)
        {
            continue;
        }

        const int l1 = m + 1;
        double pi_prev1 = tables.sub_coeff[m_idx] * uz * pi_prev2;
        store_ylm_channel(l1, m, pi_prev1, tables, pt, ylm);

        for (int l = m + 2; l <= lmax; ++l)
        {
            const std::size_t pos = static_cast<std::size_t>(l) * tables.num_l + m_idx;
            const double pi_cur = tables.a_coeff[pos] * uz * pi_prev1 - tables.b_coeff[pos] * pi_prev2;
            store_ylm_channel(l, m, pi_cur, tables, pt, ylm);
            pi_prev2 = pi_prev1;
            pi_prev1 = pi_cur;
        }
    }
}

} // namespace

void eval_ylm_real_cpu_vec3(
    const int ng,
    const int lmax,
    const std::int64_t row_stride,
    const double four_pi,
    const double sqrt_inverse_four_pi,
    const Vector3<double> *g,
    double *ylm)
{
    if (ng <= 0 || lmax < 0)
    {
        return;
    }

    if (lmax == 0)
    {
#ifdef _OPENMP
#pragma omp parallel for
#endif
        for (int ig = 0; ig < ng; ++ig)
        {
            ylm[ig] = sqrt_inverse_four_pi;
        }
        return;
    }

    const SolidHarmonicYlmTables tables = build_ylm_tables(lmax, four_pi);

#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int ig = 0; ig < ng; ++ig)
    {
        const double gx = g[ig].x;
        const double gy = g[ig].y;
        const double gz = g[ig].z;
        eval_ylm_from_coords(ig, row_stride, lmax, tables, gx, gy, gz, ylm);
    }
}

template <typename FPTYPE>
struct cal_ylm_real_op<FPTYPE, base_device::DEVICE_CPU>
{
    void operator()(
        const base_device::DEVICE_CPU *ctx,
        const int &ng,
        const int &lmax,
        const FPTYPE &SQRT2,
        const FPTYPE &PI,
        const FPTYPE &PI_HALF,
        const FPTYPE &FOUR_PI,
        const FPTYPE &SQRT_INVERSE_FOUR_PI,
        const FPTYPE *g,
        FPTYPE *p,
        FPTYPE *ylm)
    {
        (void)ctx;
        (void)SQRT2;
        (void)PI;
        (void)PI_HALF;
        (void)p;

        if (ng <= 0 || lmax < 0)
        {
            return;
        }

        if (lmax == 0)
        {
#ifdef _OPENMP
#pragma omp parallel for
#endif
            for (int ig = 0; ig < ng; ++ig)
            {
                ylm[ig] = SQRT_INVERSE_FOUR_PI;
            }
            return;
        }

        const double four_pi = static_cast<double>(FOUR_PI);
        const SolidHarmonicYlmTables tables = build_ylm_tables(lmax, four_pi);
        const std::int64_t row_stride = static_cast<std::int64_t>(ng);

#ifdef _OPENMP
#pragma omp parallel for
#endif
        for (int ig = 0; ig < ng; ++ig)
        {
            const std::int64_t g_offset = static_cast<std::int64_t>(ig) * 3;
            const double gx = static_cast<double>(g[g_offset]);
            const double gy = static_cast<double>(g[g_offset + 1]);
            const double gz = static_cast<double>(g[g_offset + 2]);
            eval_ylm_from_coords(ig, row_stride, lmax, tables, gx, gy, gz, ylm);
        }
    }
};

template struct cal_ylm_real_op<float, base_device::DEVICE_CPU>;
template struct cal_ylm_real_op<double, base_device::DEVICE_CPU>;

} // namespace ModuleBase
