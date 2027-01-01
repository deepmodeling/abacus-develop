#ifndef MODULE_BASE_YLM_DERIVATIVE_H
#define MODULE_BASE_YLM_DERIVATIVE_H

#include "source_base/module_math/module_ylm/generated/ylm_gradient.h"
#include "source_base/module_math/module_ylm/generated/ylm_hessian.h"
#include "source_base/module_math/module_ylm/ylm_angular.h"
#include "source_base/module_math/module_ylm/ylm_coeff.h"
#include "source_base/module_math/module_ylm/ylm_recurrence.h"
#include <cstddef>

namespace ModuleBase
{
namespace harmonics
{
template <typename Real>
Real lower(
    int l,
    int i,
    int axis,
    const Lower<Real> *table,
    const Real *v)
{
    const LowerRow<Real> row = lower_row(l, i, axis, table);
    const Real *p = v + (l - 1) * (l - 1);
    return row.a * p[row.first] + row.b * p[row.second];
}

//! Compose the two sparse rows without materializing intermediate gradients.
template <typename Real>
Real second(
    int l,
    int i,
    int a,
    int b,
    const Lower<Real> *table,
    const Real *v)
{
    const LowerRow<Real> row = lower_row(l, i, a, table);
    const Real first = row.a * lower(l - 1, row.first, b, table, v);
    return row.b == Real(0) ? first : first + row.b * lower(l - 1, row.second, b, table, v);
}

template <int Axis, bool Angular, typename Real, typename Output>
void gradients(
    int limit,
    const Real *v,
    const Real *u,
    Real inv,
    std::size_t stride,
    std::size_t pitch,
    const Lower<Real> *table,
    Output *out)
{
    low_grad<Real, Axis, Angular>(limit, v, u, inv, stride, pitch, out);
    if (limit <= low_lmax)
    {
        return;
    }
    for (int l = low_lmax + 1; l <= limit; ++l)
    {
        const int base = l * l;
        const Real *p = v + (l - 1) * (l - 1);
        const Lower<Real> *row = table + l * (l + 1) / 2;
        for (int d = 0; d < 3; ++d)
        {
            if (Axis == 3 || Axis == d)
            {
                const Real g = d == 2 ? row[0].axial * p[0] : row[0].up * p[1 + d];
                store_grad<Axis, Angular>(l, base, d, g, v, u, inv, stride, pitch, out);
            }
        }
        for (int m = 1; m <= l; ++m)
        {
            const Lower<Real> c = row[m];
            const int j = 2 * m - 1;
            const Real a = m + 1 < l ? c.up * p[j + 2] : Real(0);
            const Real b = m + 1 < l ? c.up * p[j + 3] : Real(0);
            const Real x = c.down * p[m == 1 ? 0 : j - 2];
            const Real y = m == 1 ? Real(0) : c.down * p[j - 1];
            const Real zc = m < l ? c.axial * p[j] : Real(0);
            const Real zs = m < l ? c.axial * p[j + 1] : Real(0);
            const int lm_cos = base + j;
            const int lm_sin = lm_cos + 1;
            const Real dx_cos = a + x;
            const Real dx_sin = b + y;
            const Real dy_cos = b - y;
            const Real dy_sin = x - a;
            store_grad<Axis, Angular>(l, lm_cos, 0, dx_cos, v, u, inv, stride, pitch, out);
            store_grad<Axis, Angular>(l, lm_sin, 0, dx_sin, v, u, inv, stride, pitch, out);
            store_grad<Axis, Angular>(l, lm_cos, 1, dy_cos, v, u, inv, stride, pitch, out);
            store_grad<Axis, Angular>(l, lm_sin, 1, dy_sin, v, u, inv, stride, pitch, out);
            store_grad<Axis, Angular>(l, lm_cos, 2, zc, v, u, inv, stride, pitch, out);
            store_grad<Axis, Angular>(l, lm_sin, 2, zs, v, u, inv, stride, pitch, out);
        }
    }
}

template <typename Real, typename Rows>
void hessians(int limit, const Real *v, Rows &out)
{
    low_hess(limit, v, out);
    if (limit <= low_lmax)
    {
        return;
    }
    const Lower<Real> *table = lowering<Real>(limit);
    for (int l = low_lmax + 1; l <= limit; ++l)
    {
        for (int i = 0; i <= 2 * l; ++i)
        {
            int d = 0;
            for (int a = 0; a < 3; ++a)
            {
                for (int b = a; b < 3; ++b)
                {
                    out[l * l + i][d++] = second(l, i, a, b, table, v);
                }
            }
        }
    }
}

//! Contiguous Hessian rows for the joint value, gradient and Hessian path.
template <typename Real>
class FlatRows
{
  public:
    Real *data;
    Real *operator[](int i) const { return data + 6 * i; }
};

//! Produce contiguous values and derivatives in ABACUS order.
template <typename Real, int Order, bool Angular>
void all(
    int limit,
    const Real *q,
    Real radius,
    Real *v,
    Real *g,
    Real *h)
{
    shells<Real, Angular>(limit, q, v);
    if (Order > 0)
    {
        const Lower<Real> *table = limit > low_lmax ? lowering<Real>(limit) : nullptr;
        gradients<3, false>(limit, v, q, Real(1), 3, 1, table, g);
    }
    if (Order == 2)
    {
        FlatRows<Real> rows{h};
        hessians(limit, v, rows);
    }
    if (Angular && Order > 0)
    {
        for (int l = 0; l <= limit; ++l)
        {
            for (int lm = l * l; lm < (l + 1) * (l + 1); ++lm)
            {
                Real f[width<Order>()] = {v[lm]};
                for (int d = 0; d < 3; ++d)
                {
                    f[1 + d] = g[3 * lm + d];
                }
                if (Order == 2)
                {
                    for (int d = 0; d < 6; ++d)
                    {
                        f[4 + d] = h[6 * lm + d];
                    }
                }
                angular<Real, Order>(l, q, radius, f);
                for (int d = 0; d < 3; ++d)
                {
                    g[3 * lm + d] = f[1 + d];
                }
                if (Order == 2)
                {
                    for (int d = 0; d < 6; ++d)
                    {
                        h[6 * lm + d] = f[4 + d];
                    }
                }
            }
        }
    }
}
} // namespace harmonics
} // namespace ModuleBase
#endif
