#ifndef MODULE_BASE_YLM_COEFF_H
#define MODULE_BASE_YLM_COEFF_H

#include "source_base/module_math/module_ylm/generated/ylm_device_coeff.h"
#include "source_base/module_math/module_ylm/generated/ylm_limits.h"
#include <cmath>
#include <cstddef>
#include <vector>

#if defined(__CUDACC__) || defined(__HIPCC__)
#define ABACUS_HARMONIC_HD __host__ __device__
#else
#define ABACUS_HARMONIC_HD
#endif

namespace ModuleBase
{
namespace harmonics
{
constexpr double y00 = 0.28209479177387814347;

//! Two coefficients of the normalized recurrence at fixed |m|.
template <typename Real>
struct Factors
{
    Real a;
    Real b;
};

//! The diagonal includes the real-basis factor sqrt(2) at l = 1.
template <typename Real>
ABACUS_HARMONIC_HD Factors<Real> factors(int l, int m)
{
    using std::sqrt;
#if defined(__CUDA_ARCH__) || defined(__HIP_DEVICE_COMPILE__)
    if (l <= device_lmax)
    {
        if (l == m)
        {
            return {Real(device_shell[l][2]), Real(0)};
        }
        const double a = device_shell[l][0] * device_norm[l - m][0] * device_norm[l + m][0];
        const double b = device_shell[l][1] * device_norm[l - m][1] * device_norm[l + m][1];
        return {Real(a), Real(b)};
    }
#endif
    const Real n = Real(l);
    const Real t = Real(2) * n + Real(1);
    if (l == m)
    {
        return {l == 1 ? -sqrt(Real(3)) : -sqrt(t / (t - Real(1))), Real(0)};
    }
    if (l == m + 1)
    {
        return {sqrt(t), Real(0)};
    }
    const Real den = Real(l - m) * Real(l + m);
    const Real num = Real(l - m - 1) * Real(l + m - 1);
    return {sqrt(t * (t - Real(2)) / den), sqrt(t * num / ((t - Real(4)) * den))};
}

//! Append only missing shells. The pointer is valid until this thread requests a higher degree.
template <typename Real>
const Factors<Real> *host_factors(int limit)
{
    thread_local std::vector<Factors<Real>> table;
    thread_local int highest = 0;
    if (limit > highest)
    {
        table.resize(std::size_t(limit + 1) * (limit + 2) / 2);
        for (int l = highest + 1; l <= limit; ++l)
        {
            for (int m = 0; m <= l; ++m)
            {
                table[std::size_t(l) * (l + 1) / 2 + m] = factors<Real>(l, m);
            }
        }
        highest = limit;
    }
    return table.data();
}

//! Host PW loops revisit the same (l,m) at successive wave vectors.
template <typename Real, int Order>
const Factors<Real> *column_factors(int l, int m)
{
    thread_local int last_m = -1;
    thread_local int last_l = -1;
    thread_local std::vector<Factors<Real>> columns;
    if (last_m != m || last_l != l)
    {
        columns.resize((l + 1) * (2 * Order + 2));
        for (int k = 1; k <= l; ++k)
        {
            columns[k] = factors<Real>(k, k);
        }
        for (int k = m - Order; k <= m + Order; ++k)
        {
            if (k < 0)
            {
                continue;
            }
            for (int n = k + 1; n <= l; ++n)
            {
                columns[(k - m + Order + 1) * (l + 1) + n] = factors<Real>(n, k);
            }
        }
        last_l = l;
        last_m = m;
    }
    return columns.data();
}

//! At fixed |m| the cosine and sine channels share three real coefficients.
template <typename Real>
struct Lower
{
    Real up;
    Real down;
    Real axial;
};

template <typename Real>
const Lower<Real> *lowering(int limit)
{
    using std::sqrt;
    thread_local std::vector<Lower<Real>> table;
    thread_local int highest = 0;
    if (limit > highest)
    {
        table.resize(std::size_t(limit + 1) * (limit + 2) / 2);
        for (int l = highest + 1; l <= limit; ++l)
        {
            const Real t = Real(2 * l + 1) / Real(2 * l - 1);
            for (int m = 0; m <= l; ++m)
            {
                const Real a = sqrt(t * (l - m) * (l - m - 1) * (m == 0 ? Real(0.5) : Real(0.25)));
                const Real b = -sqrt(t * (l + m) * (l + m - 1) * (m == 1 ? Real(0.5) : Real(0.25)));
                table[std::size_t(l) * (l + 1) / 2 + m] = {a, b, sqrt(t * (l - m) * (l + m))};
            }
        }
        highest = limit;
    }
    return table.data();
}

//! At most two channels in shell l-1 contribute to a Cartesian derivative.
template <typename Real>
struct LowerRow
{
    int first;
    int second;
    Real a;
    Real b;
};

template <typename Real>
LowerRow<Real> lower_row(
    int l,
    int i,
    int axis,
    const Lower<Real> *table)
{
    const int m = (i + 1) / 2;
    const Lower<Real> &c = table[l * (l + 1) / 2 + m];
    if (axis == 2)
    {
        return {m < l ? i : 0, 0, c.axial, Real(0)};
    }
    if (m == 0)
    {
        return {l >= 2 ? 1 + axis : 0, 0, c.up, Real(0)};
    }
    const bool sine = i % 2 == 0;
    const bool take_sine = axis == 0 ? sine : !sine;
    const int j = take_sine ? 2 * m : 2 * m - 1;
    const Real a = axis == 1 && sine ? -c.up : c.up;
    const Real b = m == 1 && take_sine ? Real(0) : (axis == 1 && !sine ? -c.down : c.down);
    return {m + 1 < l ? j + 2 : 0, m == 1 ? 0 : j - 2, a, b};
}
} // namespace harmonics
} // namespace ModuleBase
#endif
