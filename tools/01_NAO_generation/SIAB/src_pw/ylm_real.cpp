#include "ylm_real.h"

#include "../src_spillage/common.h"

#include <cmath>
#include <cstddef>
#include <vector>

namespace
{

const double kFourPi = 4.0 * 3.14159265358979323846;
const double kTwoPi = 2.0 * 3.14159265358979323846;
const double kSqrtInvFourPi = 1.0 / std::sqrt(kFourPi);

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
    int ig = 0;
    double c_cur = 1.0;
    double s_cur = 0.0;
};

SolidHarmonicYlmTables build_ylm_tables(const int lmax)
{
    SolidHarmonicYlmTables tables;
    const std::size_t num_l = static_cast<std::size_t>(lmax + 1);
    const std::size_t coeff_size = num_l * num_l;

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
        const double ratio0 = two_l_plus_1 / kFourPi;
        const double ratiom = two_l_plus_1 / kTwoPi;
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

void store_ylm_channel(
    const int l,
    const int m,
    const double pi_val,
    const SolidHarmonicYlmTables &tables,
    const YlmPointContext &pt,
    matrix &ylm)
{
    const std::size_t l_idx = static_cast<std::size_t>(l);
    const int base_lm = l * l;
    if (m == 0)
    {
        ylm(base_lm, pt.ig) = tables.norm0[l_idx] * pi_val;
        return;
    }

    const double scale = tables.normm[l_idx] * pi_val;
    const int lm_cos = base_lm + 2 * m - 1;
    const int lm_sin = lm_cos + 1;
    ylm(lm_cos, pt.ig) = scale * pt.c_cur;
    ylm(lm_sin, pt.ig) = scale * pt.s_cur;
}

void eval_ylm_from_coords(
    const int ig,
    const int lmax,
    const SolidHarmonicYlmTables &tables,
    const double gx,
    const double gy,
    const double gz,
    matrix &ylm)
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
    pt.ig = ig;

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

// Evaluate real spherical harmonics Y_{lm}(g / |g|) up to lmax (with lmax2 = (lmax + 1)^2)
// via de-singularized Cartesian solid-harmonic recurrences.
void Ylm_Real(
    const int lmax2,
    const int ng,
    const Vector3<double> *g,
    matrix &ylm)
{
    if (ng < 1 || lmax2 < 1)
    {
        cout << "\n YLM_REAL: ng < 1 or lmax2 < 1";
        QUIT();
        return;
    }

    bool out_of_range = true;
    int lmax = 0;
    for (int l = 0; l < 30; ++l)
    {
        if ((l + 1) * (l + 1) == lmax2)
        {
            lmax = l;
            out_of_range = false;
            break;
        }
    }
    if (out_of_range)
    {
        WARNING_QUIT("YLM_REAL", "l>30 or l<0");
    }

    if (lmax == 0)
    {
        for (int ig = 0; ig < ng; ++ig)
        {
            ylm(0, ig) = kSqrtInvFourPi;
        }
        return;
    }

    const SolidHarmonicYlmTables tables = build_ylm_tables(lmax);
    for (int ig = 0; ig < ng; ++ig)
    {
        const double gx = g[ig].x;
        const double gy = g[ig].y;
        const double gz = g[ig].z;
        eval_ylm_from_coords(ig, lmax, tables, gx, gy, gz, ylm);
    }
}
