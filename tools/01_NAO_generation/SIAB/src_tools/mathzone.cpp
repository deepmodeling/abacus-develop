#include "mathzone.h"

#include "../../../../source/source_base/constants.h"

#include <vector>

double Mathzone::PI = ModuleBase::PI;

namespace
{

double sphbesj_series(const int l, const double x)
{
    const double tol = 1.0e-17;
    double term = 1.0;
    for (int i = 1; i <= l; ++i)
    {
        term *= x / static_cast<double>(2 * i + 1);
    }

    double sum = 0.0;
    const double half_x2 = 0.5 * x * x;
    int k = 0;
    do
    {
        sum += term;
        ++k;
        const double denom = static_cast<double>(k) * static_cast<double>(2 * (l + k) + 1);
        term *= -half_x2 / denom;
    } while (std::abs(term) > std::abs(tol * sum));

    return sum;
}

double sphbesj_ascending(const int l, const double x)
{
    const double inv_x = 1.0 / x;
    double j_prev = std::sin(x) * inv_x;
    if (l == 0)
    {
        return j_prev;
    }

    double j_cur = (j_prev - std::cos(x)) * inv_x;
    for (int i = 2; i <= l; ++i)
    {
        const double coeff = static_cast<double>(2 * i - 1) * inv_x;
        const double j_next = coeff * j_cur - j_prev;
        j_prev = j_cur;
        j_cur = j_next;
    }
    return j_cur;
}

double eval_spherical_bessel(const int l, const double x)
{
    if (x == 0.0)
    {
        return (l == 0) ? 1.0 : 0.0;
    }
    if (x < 0.0)
    {
        const double abs_val = eval_spherical_bessel(l, -x);
        return ((l & 1) != 0) ? -abs_val : abs_val;
    }
    if (x < static_cast<double>(l))
    {
        return sphbesj_series(l, x);
    }
    return sphbesj_ascending(l, x);
}

} // namespace

Mathzone::Mathzone() {}

Mathzone::~Mathzone() {}

void Mathzone::Spherical_Bessel(
    const int &msh,
    const double *r,
    const double &q,
    const int &l,
    double *jl)
{
    if (msh <= 0)
    {
        return;
    }

    if (l < -1)
    {
        cout << "\n Mathzone::Spherical_Bessel: invalid angular momentum l = " << l << endl;
        return;
    }

    if (l == -1)
    {
        for (int ir = 0; ir < msh; ++ir)
        {
            const double x = q * r[ir];
            if (std::abs(x) <= 1.0e-8)
            {
                jl[ir] = 0.0;
            }
            else
            {
                jl[ir] = std::cos(x) / x;
            }
        }
        return;
    }

    if (std::abs(q) < 1.0e-8)
    {
        const double zero_val = (l == 0) ? 1.0 : 0.0;
        for (int ir = 0; ir < msh; ++ir)
        {
            jl[ir] = zero_val;
        }
        return;
    }

    for (int ir = 0; ir < msh; ++ir)
    {
        const double x = q * r[ir];
        jl[ir] = eval_spherical_bessel(l, x);
    }
}

void Mathzone::Spherical_Bessel_Roots(
    const int &num,
    const int &l,
    const double &epsilon,
    double *eigenvalue,
    const double &rcut)
{
    if (num <= 0 || rcut <= 0.0)
    {
        return;
    }

    const double half_l = 0.5 * (static_cast<double>(l) + 0.5);
    const double shift = static_cast<double>(num) + half_l + 0.75;
    const double disc = shift * shift * PI * PI * 0.25 - (static_cast<double>(l) + 0.5) * (static_cast<double>(l) + 0.5) * 0.5;
    const double x_max = 2.0 * PI + shift * PI * 0.5 + std::sqrt(disc);

    const int msh = 10 * num;
    const double delta = x_max / static_cast<double>(msh);
    std::vector<double> r(static_cast<std::size_t>(msh), 0.0);
    std::vector<double> jl(static_cast<std::size_t>(msh), 0.0);
    for (int i = 0; i < msh; ++i)
    {
        r[static_cast<std::size_t>(i)] = static_cast<double>(i) * delta;
    }
    Mathzone::Spherical_Bessel(msh, r.data(), 1.0, l, jl.data());

    const int sub_grid = 100;
    std::vector<double> rad(static_cast<std::size_t>(sub_grid), 0.0);
    std::vector<double> jl_sub(static_cast<std::size_t>(sub_grid), 0.0);

    int root_idx = 0;
    for (int i = 0; i < msh - 1 && root_idx < num; ++i)
    {
        const std::size_t idx = static_cast<std::size_t>(i);
        if (i > 0 && jl[idx] == 0.0)
        {
            eigenvalue[root_idx] = r[idx] / rcut;
            ++root_idx;
            continue;
        }
        if (jl[idx] * jl[idx + 1] < 0.0)
        {
            double x_left = r[idx];
            double x_right = r[idx + 1];
            double y_left = jl[idx];
            double y_right = jl[idx + 1];
            double acc = std::abs(y_right - y_left);

            while (acc > epsilon)
            {
                const double prev_span = x_right - x_left;
                if (prev_span <= 0.0)
                {
                    break;
                }
                const double sub_delta = prev_span / static_cast<double>(sub_grid - 1);
                for (int j = 0; j < sub_grid; ++j)
                {
                    rad[static_cast<std::size_t>(j)] = x_left + static_cast<double>(j) * sub_delta;
                }
                Mathzone::Spherical_Bessel(sub_grid, rad.data(), 1.0, l, jl_sub.data());

                bool exact_zero = false;
                int bracket = -1;
                for (int k = 0; k < sub_grid - 1; ++k)
                {
                    const std::size_t b_idx = static_cast<std::size_t>(k);
                    if (jl_sub[b_idx] == 0.0)
                    {
                        x_left = rad[b_idx];
                        x_right = rad[b_idx];
                        exact_zero = true;
                        break;
                    }
                    if (jl_sub[b_idx] * jl_sub[b_idx + 1] < 0.0)
                    {
                        bracket = k;
                        break;
                    }
                }
                const std::size_t last_idx = static_cast<std::size_t>(sub_grid - 1);
                if (!exact_zero && jl_sub[last_idx] == 0.0)
                {
                    x_left = rad[last_idx];
                    x_right = rad[last_idx];
                    exact_zero = true;
                }
                if (exact_zero || bracket < 0)
                {
                    break;
                }

                const std::size_t b_idx = static_cast<std::size_t>(bracket);
                x_left = rad[b_idx];
                x_right = rad[b_idx + 1];
                y_left = jl_sub[b_idx];
                y_right = jl_sub[b_idx + 1];
                if (x_right - x_left >= prev_span)
                {
                    break;
                }
                acc = std::abs(y_right - y_left);
            }
            eigenvalue[root_idx] = 0.5 * (x_left + x_right) / rcut;
            ++root_idx;
        }
    }
}

void Mathzone::Pointwise_Product(
    const size_t mesh,
    const double *func1,
    const double *func2,
    double *mul_func)
{
    for (size_t i = 0; i < mesh; ++i)
    {
        mul_func[i] = func1[i] * func2[i];
    }
}

// Composite Simpson's 1/3 rule on an odd-length radial grid with Jacobian weights rab[i] = dr/di.
void Mathzone::Simpson_Integral(
    const int mesh,
    const double *func,
    const double *rab,
    double &asum)
{
    if (mesh <= 0 || (mesh % 2) == 0)
    {
        cout << "\n Mathzone::Simpson_Integral requires a positive odd mesh, got mesh = " << mesh << endl;
        return;
    }

    asum = 0.0;
    if (mesh == 1)
    {
        return;
    }

    const int last_odd = mesh - 2;
    for (int i = 1; i < last_odd; i += 2)
    {
        const double weighted_odd = func[i] * rab[i];
        asum += weighted_odd + weighted_odd + func[i + 1] * rab[i + 1];
    }
    const double trailing_odd = func[last_odd] * rab[last_odd];
    asum += trailing_odd + trailing_odd;
    asum += asum;
    asum += func[0] * rab[0] + func[mesh - 1] * rab[mesh - 1];
    asum /= 3.0;
}

double Mathzone::Boltzmann_dist(const double &value, const double &t)
{
    static const double small = 1.0e-20;
    assert(t > small);
    assert(value > 0.0);
    return std::exp(-value / t);
}
