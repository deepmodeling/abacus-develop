#include "rirs.h"

#include <cmath>
#include <stdexcept>

// LAPACK positive definite solve with multiple right-hand sides.
extern "C" void dposv_(const char*, const int*, const int*, double*, const int*, double*, const int*, int*);

namespace RIRS
{
Grid sample(const Point& center, const std::vector<Shell>& shells)
{
    Grid grid{};
    const double golden_angle = std::acos(-1.0) * (3.0 - std::sqrt(5.0));
    for (const Shell& shell : shells)
    {
        if (!std::isfinite(shell.radius) || shell.radius <= 0 || shell.coarse < 0 || shell.extra < 0)
        {
            throw std::invalid_argument("Invalid RI-RS shell radius or point count");
        }
        grid.coarse_size += shell.coarse;
    }
    for (int level = 0; level < 2; ++level)
    {
        double phase = level * golden_angle / 2;
        for (const Shell& shell : shells)
        {
            const int count = level == 0 ? shell.coarse : shell.extra;
            for (int i = 0; i < count; ++i)
            {
                const double z = 1.0 - (2.0 * i + 1.0) / count;
                const double rho = std::sqrt(1.0 - z * z);
                const double phi = phase + golden_angle * i;
                const double x = rho * std::cos(phi);
                const double y = rho * std::sin(phi);
                const Point direction(x, y, z);
                const Point point = center + direction * shell.radius;
                grid.points.push_back(point);
            }
            phase += golden_angle;
        }
    }
    return grid;
}

namespace
{
void square_entries(matrix& m)
{
    for (int i = 0; i < m.nr; ++i)
    {
        for (int j = 0; j < m.nc; ++j)
        {
            m(i, j) *= m(i, j);
        }
    }
}

void check_square(const matrix& m, int size)
{
    if (size <= 0 || m.nr != size || m.nc != size)
    {
        throw std::invalid_argument("Incompatible RI-RS square matrix");
    }
}
} // namespace

matrix fit(const matrix& fine, const matrix& coarse, double shift)
{
    if (fine.nr <= 0 || coarse.nr <= 0 || coarse.nc <= 0 || fine.nc != coarse.nc
        || !std::isfinite(shift) || shift < 0)
    {
        throw std::invalid_argument("Invalid RI-RS samples or diagonal shift");
    }
    const matrix xt = transpose(coarse);
    matrix gram = coarse * xt;
    matrix z = fine * xt;
    square_entries(gram);
    square_entries(z);
    for (int i = 0; i < gram.nr; ++i)
    {
        gram(i, i) += shift;
    }

    // Row-major Y is already column-major Y^T. Cholesky solves for Z^T in place.
    const char lower = 'L';
    int info = 0;
    dposv_(&lower, &gram.nr, &z.nr, gram.c, &gram.nr, z.c, &z.nc, &info);
    if (info != 0)
    {
        throw std::runtime_error("RI-RS Cholesky solve failed, check the diagonal shift");
    }
    return z;
}

matrix one_sided(const matrix& cross)
{
    check_square(cross, cross.nr);
    return 0.5 * (cross + transpose(cross));
}

matrix dunlap(const matrix& cross, const matrix& coefficients, const matrix& metric)
{
    check_square(cross, coefficients.nc);
    check_square(metric, coefficients.nr);
    return cross + transpose(cross) - transpose(coefficients) * metric * coefficients;
}

matrix exchange(const matrix& x, const matrix& density, const matrix& kernel)
{
    check_square(density, x.nr);
    check_square(kernel, x.nc);
    const matrix xt = transpose(x);
    matrix projected = xt * density * x;
    for (int i = 0; i < projected.nr; ++i)
    {
        for (int j = 0; j < projected.nc; ++j)
        {
            projected(i, j) *= -kernel(i, j);
        }
    }
    return x * projected * xt;
}
} // namespace RIRS
