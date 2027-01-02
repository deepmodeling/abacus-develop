#include "direct_2d_coulomb_detail.h"

#include "source_base/constants.h"
#include "source_base/module_external/lapack_connector.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace Direct2dCoulomb
{
namespace detail
{
double column_norm(const ModuleBase::Matrix3& matrix, const int column)
{
    if (column == 0)
    {
        return std::sqrt(matrix.e11 * matrix.e11 + matrix.e21 * matrix.e21 + matrix.e31 * matrix.e31);
    }
    if (column == 1)
    {
        return std::sqrt(matrix.e12 * matrix.e12 + matrix.e22 * matrix.e22 + matrix.e32 * matrix.e32);
    }
    return std::sqrt(matrix.e13 * matrix.e13 + matrix.e23 * matrix.e23 + matrix.e33 * matrix.e33);
}

std::string json_escape(const std::string& input)
{
    std::string output;
    output.reserve(input.size());
    for (const char c: input)
    {
        if (c == '\\' || c == '"')
        {
            output.push_back('\\');
        }
        output.push_back(c);
    }
    return output;
}

std::complex<double> minus_i_to_power(const int l)
{
    switch ((l % 4 + 4) % 4)
    {
    case 0:
        return {1.0, 0.0};
    case 1:
        return {0.0, -1.0};
    case 2:
        return {-1.0, 0.0};
    default:
        return {0.0, 1.0};
    }
}

double interpolate_radial(const RadialTable& radial, const double k_bohr)
{
    if (radial.l < 0 || radial.dk <= 0.0 || radial.values == nullptr || radial.size < 4)
    {
        throw std::invalid_argument("Direct mixed-Fourier Coulomb received an invalid auxiliary radial table.");
    }
    const double last_supported = radial.dk * static_cast<double>(radial.size - 4);
    if (k_bohr < -1.0e-14 || k_bohr > last_supported + 1.0e-12)
    {
        throw std::out_of_range("out_librpa_2d_direct_ecut exceeds the auxiliary reciprocal radial table; lower the cutoff or use a finer auxiliary radial mesh.");
    }
    const double position = std::max(0.0, k_bohr) / radial.dk;
    const std::size_t iq = static_cast<std::size_t>(position);
    if (iq > radial.size - 4)
    {
        return 0.0;
    }
    const double x0 = position - static_cast<double>(iq);
    const double x1 = 1.0 - x0;
    const double x2 = 2.0 - x0;
    const double x3 = 3.0 - x0;
    return x1 * x2 * (radial.values[iq] * x3 + radial.values[iq + 3] * x0) / 6.0
           + x0 * x3 * (radial.values[iq + 1] * x2 - radial.values[iq + 2] * x1) / 2.0;
}

double associated_legendre(const int l, const int m, const double x)
{
    double pmm = 1.0;
    if (m > 0)
    {
        const double root = std::sqrt(std::max(0.0, 1.0 - x * x));
        double factor = 1.0;
        for (int i = 1; i <= m; ++i)
        {
            pmm *= -factor * root;
            factor += 2.0;
        }
    }
    if (l == m)
    {
        return pmm;
    }
    double pmmp1 = x * static_cast<double>(2 * m + 1) * pmm;
    if (l == m + 1)
    {
        return pmmp1;
    }
    double pll = 0.0;
    for (int ll = m + 2; ll <= l; ++ll)
    {
        pll = (static_cast<double>(2 * ll - 1) * x * pmmp1
               - static_cast<double>(ll + m - 1) * pmm)
              / static_cast<double>(ll - m);
        pmm = pmmp1;
        pmmp1 = pll;
    }
    return pll;
}

std::vector<double> real_spherical_harmonics(const int lmax,
                                              const ModuleBase::Vector3<double>& vector)
{
    if (lmax < 0 || lmax > 30)
    {
        throw std::invalid_argument("Direct mixed-Fourier Coulomb supports auxiliary angular momentum 0 <= l <= 30.");
    }
    const double radius = vector.norm();
    if (radius <= 1.0e-14)
    {
        throw std::invalid_argument("Real spherical harmonics require non-zero momentum.");
    }
    const double cos_theta = std::max(-1.0, std::min(1.0, vector.z / radius));
    const double phi = std::atan2(vector.y, vector.x);
    std::vector<double> result(static_cast<std::size_t>((lmax + 1) * (lmax + 1)), 0.0);
    for (int l = 0; l <= lmax; ++l)
    {
        const double norm0 = std::sqrt(static_cast<double>(2 * l + 1) / ModuleBase::FOUR_PI);
        result[static_cast<std::size_t>(l * l)] = norm0 * associated_legendre(l, 0, cos_theta);
        for (int m = 1; m <= l; ++m)
        {
            const double log_ratio = std::lgamma(static_cast<double>(l - m + 1))
                                     - std::lgamma(static_cast<double>(l + m + 1));
            const double norm = std::sqrt(2.0 * static_cast<double>(2 * l + 1) / ModuleBase::FOUR_PI
                                          * std::exp(log_ratio));
            const double radial = associated_legendre(l, m, cos_theta);
            result[static_cast<std::size_t>(l * l + 2 * m - 1)] = norm * radial * std::cos(m * phi);
            result[static_cast<std::size_t>(l * l + 2 * m)] = norm * radial * std::sin(m * phi);
        }
    }
    return result;
}

bool reciprocal_line_less(const ReciprocalLine2D& lhs, const ReciprocalLine2D& rhs)
{
    // A tolerance tie-break is not transitive: three lengths spaced by less
    // than the tolerance can form a comparison cycle. Compare exact lengths
    // and break exact ties by the grid index, which is a strict weak ordering.
    if (lhs.k_parallel_bohr != rhs.k_parallel_bohr)
    {
        return lhs.k_parallel_bohr < rhs.k_parallel_bohr;
    }
    return lhs.g_direct < rhs.g_direct;
}

} // namespace detail

bool is_gamma_q_direct(const ModuleBase::Vector3<double>& q_direct)
{
    const double tolerance = 1.0e-10;
    const ModuleBase::Vector3<double> reduced(q_direct.x - std::round(q_direct.x),
                                               q_direct.y - std::round(q_direct.y),
                                               q_direct.z);
    return std::abs(reduced.x) <= tolerance && std::abs(reduced.y) <= tolerance
           && std::abs(reduced.z) <= tolerance;
}

ModuleBase::Vector3<double> cartesian_to_direct(
    const ModuleBase::Matrix3& reciprocal,
    const ModuleBase::Vector3<double>& cartesian)
{
    if (std::abs(reciprocal.Det()) <= 1.0e-14)
    {
        throw std::invalid_argument("Direct mixed-Fourier Coulomb received a singular reciprocal lattice.");
    }
    return cartesian * reciprocal.Inverse();
}
std::vector<QuadratureNode> gauss_legendre_interval(const int order,
                                                    const double lower_bohr,
                                                    const double upper_bohr)
{
    if (order <= 0 || !std::isfinite(lower_bohr) || !std::isfinite(upper_bohr)
        || !(lower_bohr < upper_bohr))
    {
        throw std::invalid_argument("Direct mixed-2D Coulomb received an invalid quadrature interval.");
    }
    const double midpoint = 0.5 * (lower_bohr + upper_bohr);
    const double half_width = 0.5 * (upper_bohr - lower_bohr);
    std::vector<QuadratureNode> result(static_cast<std::size_t>(order));
    const int half_order = (order + 1) / 2;
    for (int i = 0; i < half_order; ++i)
    {
        double root = std::cos(ModuleBase::PI * (static_cast<double>(i) + 0.75)
                               / (static_cast<double>(order) + 0.5));
        double derivative = 0.0;
        for (int iteration = 0; iteration < 100; ++iteration)
        {
            double pnm2 = 1.0;
            double pnm1 = root;
            for (int n = 2; n <= order; ++n)
            {
                const double pn = ((2.0 * n - 1.0) * root * pnm1 - (n - 1.0) * pnm2)
                                  / static_cast<double>(n);
                pnm2 = pnm1;
                pnm1 = pn;
            }
            const double pn = order == 1 ? root : pnm1;
            const double pnm1_final = order == 1 ? 1.0 : pnm2;
            derivative = static_cast<double>(order) * (root * pn - pnm1_final)
                         / (root * root - 1.0);
            const double update = pn / derivative;
            root -= update;
            if (std::abs(update) < 4.0 * std::numeric_limits<double>::epsilon())
            {
                break;
            }
        }
        const double weight = 2.0 / ((1.0 - root * root) * derivative * derivative);
        const int left = i;
        const int right = order - 1 - i;
        result[static_cast<std::size_t>(left)] = {midpoint - half_width * root, half_width * weight};
        result[static_cast<std::size_t>(right)] = {midpoint + half_width * root, half_width * weight};
    }
    return result;
}

std::vector<ReciprocalLine2D> enumerate_reciprocal_lines(
    const ModuleBase::Matrix3& reciprocal,
    const ModuleBase::Vector3<double>& q_direct,
    const double tpiba,
    const double ecut_ry)
{
    if (!std::isfinite(tpiba) || tpiba <= 0.0 || !std::isfinite(ecut_ry) || ecut_ry <= 0.0)
    {
        throw std::invalid_argument("Direct mixed-2D Coulomb requires positive tpiba and cutoff.");
    }
    if (std::abs(q_direct.z) > 1.0e-12)
    {
        throw std::invalid_argument("Direct mixed-2D Coulomb requires qz=0.");
    }
    if (std::abs(reciprocal.Det()) <= std::numeric_limits<double>::epsilon())
    {
        throw std::invalid_argument("Direct mixed-2D Coulomb received a singular reciprocal lattice.");
    }

    const double cart_radius = std::sqrt(ecut_ry) / tpiba;
    const ModuleBase::Matrix3 inverse = reciprocal.Inverse();
    std::array<int, 2> lower{};
    std::array<int, 2> upper{};
    for (int axis = 0; axis < 2; ++axis)
    {
        const double direct_bound = cart_radius * detail::column_norm(inverse, axis);
        lower[static_cast<std::size_t>(axis)]
            = static_cast<int>(std::ceil(-direct_bound - q_direct[axis] - 1.0e-12));
        upper[static_cast<std::size_t>(axis)]
            = static_cast<int>(std::floor(direct_bound - q_direct[axis] + 1.0e-12));
    }

    std::vector<ReciprocalLine2D> result;
    for (int i = lower[0]; i <= upper[0]; ++i)
    {
        for (int j = lower[1]; j <= upper[1]; ++j)
        {
            const ModuleBase::Vector3<double> qg_direct(q_direct.x + i, q_direct.y + j, 0.0);
            ModuleBase::Vector3<double> qg_cart = qg_direct * reciprocal;
            if (std::abs(qg_cart.z) > 1.0e-10)
            {
                throw std::invalid_argument(
                    "Direct mixed-2D Coulomb currently requires the reciprocal slab plane to be xy.");
            }
            qg_cart.z = 0.0;
            const double k_parallel_sq = qg_cart.norm2() * tpiba * tpiba;
            if (k_parallel_sq < ecut_ry - 1.0e-14)
            {
                result.push_back({{i, j},
                                  qg_cart,
                                  std::sqrt(std::max(0.0, k_parallel_sq)),
                                  std::sqrt(std::max(0.0, ecut_ry - k_parallel_sq))});
            }
        }
    }
    std::sort(result.begin(), result.end(), detail::reciprocal_line_less);
    return result;
}

std::vector<MixedFourierPoint> expand_mixed_fourier_points(
    const std::vector<ReciprocalLine2D>& lines,
    const double tpiba,
    const int kz_order)
{
    if (!std::isfinite(tpiba) || tpiba <= 0.0 || kz_order <= 0)
    {
        throw std::invalid_argument("Direct mixed-2D Coulomb received invalid kz quadrature settings.");
    }
    std::vector<MixedFourierPoint> result;
    result.reserve(lines.size() * static_cast<std::size_t>(kz_order));
    for (const ReciprocalLine2D& line : lines)
    {
        if (line.k_parallel_bohr <= 1.0e-14)
        {
            throw std::invalid_argument(
                "Direct mixed-2D regular quadrature requires separate treatment of the Gamma G_parallel=0 line.");
        }
        const double theta_max = std::atan(line.kz_max_bohr / line.k_parallel_bohr);
        const std::vector<QuadratureNode> quadrature = gauss_legendre_interval(kz_order, -theta_max, theta_max);
        for (const QuadratureNode& node : quadrature)
        {
            const double tangent = std::tan(node.coordinate_bohr);
            const double kz_bohr = line.k_parallel_bohr * tangent;
            const double jacobian = line.k_parallel_bohr * (1.0 + tangent * tangent);
            ModuleBase::Vector3<double> k_cart = line.q_plus_g_parallel_cart;
            k_cart.z = kz_bohr / tpiba;
            const double k_bohr = line.k_parallel_bohr * std::sqrt(1.0 + tangent * tangent);
            ReciprocalPoint point;
            point.g_direct = {line.g_direct[0], line.g_direct[1], 0};
            point.q_plus_g_cart = k_cart;
            point.k_bohr = k_bohr;
            point.bloch_cart = k_cart;
            result.push_back({point, node.weight_bohr * jacobian});
        }
    }
    return result;
}

std::vector<InPlaneQuadraturePoint> gamma_plane_quadrature(
    const ModuleBase::Matrix3& reciprocal,
    const double tpiba,
    const std::array<int, 3>& nmp,
    const int plane_order,
    const double massidda_chi)
{
    if (!std::isfinite(tpiba) || tpiba <= 0.0 || nmp[0] <= 0 || nmp[1] <= 0
        || nmp[2] != 1 || plane_order <= 0 || plane_order % 2 != 0
        || !std::isfinite(massidda_chi) || massidda_chi <= 0.0)
    {
        throw std::invalid_argument(
            "Direct mixed-2D Gamma quadrature requires a positive even plane order, "
            "a 2D mesh, and positive Massidda chi.");
    }
    if (std::abs(reciprocal.Det()) <= std::numeric_limits<double>::epsilon())
    {
        throw std::invalid_argument("Direct mixed-2D Gamma quadrature received a singular lattice.");
    }

    const double half_u = 0.5 / static_cast<double>(nmp[0]);
    const double half_v = 0.5 / static_cast<double>(nmp[1]);
    const std::vector<QuadratureNode> u_nodes = gauss_legendre_interval(plane_order, -half_u, half_u);
    const std::vector<QuadratureNode> v_nodes = gauss_legendre_interval(plane_order, -half_v, half_v);
    std::vector<InPlaneQuadraturePoint> result;
    result.reserve(static_cast<std::size_t>(plane_order * plane_order));
    double inverse_q_average = 0.0;
    for (const QuadratureNode& u : u_nodes)
    {
        for (const QuadratureNode& v : v_nodes)
        {
            ModuleBase::Vector3<double> q_cart
                = ModuleBase::Vector3<double>(u.coordinate_bohr, v.coordinate_bohr, 0.0)
                  * reciprocal;
            if (std::abs(q_cart.z) > 1.0e-10)
            {
                throw std::invalid_argument(
                    "Direct mixed-2D Gamma quadrature requires the reciprocal slab plane to be xy.");
            }
            q_cart.z = 0.0;
            const double q_bohr = q_cart.norm() * tpiba;
            if (q_bohr <= 1.0e-14)
            {
                throw std::invalid_argument(
                    "Direct mixed-2D Gamma quadrature contains q=0; use an even plane order.");
            }
            const double weight = u.weight_bohr * v.weight_bohr
                                  * static_cast<double>(nmp[0] * nmp[1]);
            result.push_back({q_cart, q_bohr, weight});
            inverse_q_average += weight / q_bohr;
        }
    }

    // Uniformly rescale the mesh-cell quadrature so that its leading 1/q
    // average is exactly the same Massidda value used by the Ewald route.
    // The weights stay positive, hence the resulting Gamma contribution can
    // still be accumulated as a positive Gram matrix.
    const double scale = inverse_q_average / massidda_chi;
    if (!std::isfinite(scale) || scale <= 0.0)
    {
        throw std::runtime_error("Direct mixed-2D Gamma quadrature produced an invalid scale.");
    }
    for (InPlaneQuadraturePoint& point : result)
    {
        point.q_parallel_cart = point.q_parallel_cart * scale;
        point.q_bohr *= scale;
    }
    return result;
}

std::vector<MixedFourierPoint> expand_gamma_zero_line(
    const std::vector<InPlaneQuadraturePoint>& plane_points,
    const double tpiba,
    const double ecut_ry,
    const int kz_order)
{
    if (plane_points.empty() || !std::isfinite(tpiba) || tpiba <= 0.0
        || !std::isfinite(ecut_ry) || ecut_ry <= 0.0 || kz_order <= 0)
    {
        throw std::invalid_argument("Direct mixed-2D Gamma expansion received invalid settings.");
    }
    std::vector<MixedFourierPoint> result;
    result.reserve(plane_points.size() * static_cast<std::size_t>(kz_order));
    for (const InPlaneQuadraturePoint& plane : plane_points)
    {
        if (!std::isfinite(plane.q_bohr) || plane.q_bohr <= 1.0e-14
            || !std::isfinite(plane.weight) || plane.weight <= 0.0
            || plane.q_bohr * plane.q_bohr >= ecut_ry)
        {
            throw std::invalid_argument(
                "Direct mixed-2D Gamma plane point is invalid or outside the reciprocal cutoff.");
        }
        const double kz_max_bohr = std::sqrt(ecut_ry - plane.q_bohr * plane.q_bohr);
        const double theta_max = std::atan(kz_max_bohr / plane.q_bohr);
        const std::vector<QuadratureNode> quadrature = gauss_legendre_interval(kz_order, -theta_max, theta_max);
        for (const QuadratureNode& node : quadrature)
        {
            const double tangent = std::tan(node.coordinate_bohr);
            const double kz_bohr = plane.q_bohr * tangent;
            const double jacobian = plane.q_bohr * (1.0 + tangent * tangent);
            ModuleBase::Vector3<double> k_cart = plane.q_parallel_cart;
            k_cart.z = kz_bohr / tpiba;
            const double k_bohr = plane.q_bohr * std::sqrt(1.0 + tangent * tangent);
            // The off-center in-plane samples only represent the Gamma head of
            // the kernel. They are not reciprocal lattice vectors, so the
            // atomic phase must stay at the Gamma in-plane phase and keep kz.
            const ModuleBase::Vector3<double> bloch_cart(0.0, 0.0, k_cart.z);
            ReciprocalPoint point;
            point.g_direct = {0, 0, 0};
            point.q_plus_g_cart = k_cart;
            point.k_bohr = k_bohr;
            point.bloch_cart = bloch_cart;
            result.push_back({point, plane.weight * node.weight_bohr * jacobian});
        }
    }
    return result;
}

} // namespace Direct2dCoulomb
