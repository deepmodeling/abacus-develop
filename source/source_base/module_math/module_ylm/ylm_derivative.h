#ifndef MODULE_BASE_YLM_DERIVATIVE_H
#define MODULE_BASE_YLM_DERIVATIVE_H

#include "source_base/module_math/module_ylm/generated/ylm_gradient.h"
#include "source_base/module_math/module_ylm/generated/ylm_hessian.h"
#include "source_base/module_math/module_ylm/generated/ylm_reduced.h"
#include "source_base/module_math/module_ylm/ylm_angular.h"
#include "source_base/module_math/module_ylm/ylm_coeff.h"
#include "source_base/module_math/module_ylm/ylm_recurrence.h"
#include "source_base/module_math/module_ylm/ylm_scale.h"
#include <cstddef>
#include <vector>

namespace ModuleBase
{
namespace harmonics
{
//! p points to shell l-1. A missing neighbor must never be read.
template <typename Number, typename Real>
Number lower(
    int l,
    int i,
    int axis,
    const Lower<Real> *table,
    const Number *p)
{
    const LowerRow<Real> row = lower_row(l, i, axis, table);
    // All inputs here are finite shell values or unrounded mantissas.
    return row.a * p[row.first] + row.b * p[row.second];
}

//! p points to shell l-2.
template <typename Number, typename Real>
Number second(
    int l,
    int i,
    int a,
    int b,
    const Lower<Real> *table,
    const Number *p)
{
    const LowerRow<Real> row = lower_row(l, i, a, table);
    const Number first = row.a * lower(l - 1, row.first, b, table, p);
    return row.b == 0 ? first : first + row.b * lower(l - 1, row.second, b, table, p);
}

//! Each thread uses one buffer across orders, directions and output types.
//! The store operation consumes a channel immediately and never starts another recurrence.
inline Scaled *shell_workspace(std::size_t width)
{
    thread_local std::vector<Scaled> work;
    work.resize(3 * width);
    return work.data();
}

//! Retain only the three shells needed for lowering. Round after all derivatives are formed.
template <int Order, bool Angular, bool HessOnly, typename Store>
void scaled_shells(int limit, const double *q, Store store)
{
    Scaled p[3] = {scaled(q[0]), scaled(q[1]), scaled(q[2])};
    const Scaled radius = Angular ? scaled_direction(p) : scaled(1);
    const int axis = Angular ? scaled_axis(p) : -1;
    const Scaled r2 = Angular ? scaled(1) : squared_norm(p);
    const Factors<double> *table = host_factors<double>(limit);
    const Lower<double> *deriv = lowering<double>(limit);
    const int width_shell = 2 * limit + 1;
    Scaled *cur = shell_workspace(width_shell);
    Scaled *prev = cur + width_shell;
    Scaled *older = prev + width_shell;
    Scaled re = scaled(y00);
    Scaled im = {};
    for (int l = 0; l <= limit; ++l)
    {
        if (!HessOnly || l <= limit - 2)
        {
            const Factors<double> *c = table + std::size_t(l) * (l + 1) / 2;
            for (int i = 0; i < 2 * l - 1; ++i)
            {
                const int m = (i + 1) / 2;
                const Scaled last = m + 1 < l ? older[i] : Scaled{};
                cur[i] = advance_col(c[m], p[2], r2, prev[i], last);
            }
            if (l > 0)
            {
                advance_diag(re, im, p, c[l].a);
            }
            cur[l == 0 ? 0 : 2 * l - 1] = re;
            if (l > 0)
            {
                cur[2 * l] = im;
            }
        }
        for (int i = 0; i <= 2 * l; ++i)
        {
            Scaled f[width<Order>()] = {};
            if (!HessOnly)
            {
                f[0] = cur[i];
                if (l > 0)
                {
                    for (int a = 0; a < 3; ++a)
                    {
                        f[a + 1] = lower(l, i, a, deriv, prev);
                    }
                }
            }
            if (Order == 2 && l >= 2)
            {
                int d = 4;
                for (int a = 0; a < 3; ++a)
                {
                    for (int b = a; b < 3; ++b)
                    {
                        f[d++] = second(l, i, a, b, deriv, older);
                    }
                }
            }
            const int lm = l * l + i;
            if (Angular)
            {
                scaled_angular<Order>(l, p, radius, axis, f);
            }
            else
            {
                reduced_derivs<Order, HessOnly>(lm, p, f);
            }
            store(lm, f);
        }
        Scaled *tmp = older;
        older = prev;
        prev = cur;
        cur = tmp;
    }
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
                    out[l * l + i][d++] = second(l, i, a, b, table, v + (l - 2) * (l - 2));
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
void all_derivatives(
    int limit,
    const Real *q,
    Real radius,
    Real *v,
    Real *g,
    Real *h)
{
    shells<Real, Angular>(limit, q, v);
    const int axis = Angular ? polar_axis(q) : -1;
    if (Order > 0)
    {
        const Lower<Real> *table = limit > low_lmax ? lowering<Real>(limit) : nullptr;
        if (Angular && Order == 1 && axis < 0)
        {
            const Real inv = Real(1) / radius;
            return gradients<3, true>(limit, v, q, inv, 3, 1, table, g);
        }
        gradients<3, false>(limit, v, q, Real(1), 3, 1, table, g);
    }
    if (Order == 2)
    {
        FlatRows<Real> rows{h};
        hessians(limit, v, rows);
    }
    if (Angular && Order > 0)
    {
        const Real inv = Real(1) / radius;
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
                project<Real, Order>(l, q, axis, f);
                for (int d = 0; d < 3; ++d)
                {
                    g[3 * lm + d] = f[1 + d] * inv;
                }
                if (Order == 2)
                {
                    for (int d = 0; d < 6; ++d)
                    {
                        h[6 * lm + d] = f[4 + d] * inv * inv;
                    }
                }
            }
        }
    }
}
} // namespace harmonics
} // namespace ModuleBase
#endif
