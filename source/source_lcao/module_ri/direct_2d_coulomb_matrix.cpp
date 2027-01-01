#include "direct_2d_coulomb_detail.h"

#include "source_base/constants.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace Direct2dCoulomb
{
std::vector<std::complex<double>> fourier_coefficients(
    const std::vector<BasisFunction>& basis,
    const ReciprocalPoint& point,
    const double omega)
{
    if (!std::isfinite(omega) || omega <= 0.0)
    {
        throw std::invalid_argument("Direct G-sum Coulomb requires a positive cell volume.");
    }
    int lmax = 0;
    for (const BasisFunction& function: basis)
    {
        if (function.radial.l < 0 || function.m < 0 || function.m > 2 * function.radial.l)
        {
            throw std::invalid_argument("Direct G-sum Coulomb received an invalid auxiliary angular index.");
        }
        lmax = std::max(lmax, function.radial.l);
    }

    std::vector<double> harmonics(static_cast<std::size_t>((lmax + 1) * (lmax + 1)), 0.0);
    const bool zero_momentum = point.k_bohr <= 1.0e-14;
    if (zero_momentum)
    {
        harmonics[0] = ModuleBase::SQRT_INVERSE_FOUR_PI;
    }
    else
    {
        harmonics = real_spherical_harmonics(lmax, point.q_plus_g_cart);
    }

    const double normalization = std::sqrt(std::pow(ModuleBase::TWO_PI, 3) / omega);
    std::vector<std::complex<double>> coefficients(basis.size(), {0.0, 0.0});
    for (std::size_t i = 0; i < basis.size(); ++i)
    {
        const BasisFunction& function = basis[i];
        if (zero_momentum && function.radial.l != 0)
        {
            continue;
        }
        const double radial_value = interpolate_radial(function.radial, point.k_bohr);
        const std::size_t lm = static_cast<std::size_t>(function.radial.l * function.radial.l + function.m);
        const double phase_arg = -ModuleBase::TWO_PI * (point.q_plus_g_cart * function.tau);
        const std::complex<double> center_phase(std::cos(phase_arg), std::sin(phase_arg));
        coefficients[i] = normalization * minus_i_to_power(function.radial.l) * harmonics[lm]
                          * radial_value * center_phase;
    }
    return coefficients;
}
Result build_gram_matrix(const std::vector<BasisFunction>& basis,
                               const std::vector<MixedFourierPoint>& points,
                               const double omega,
                               const double lz_bohr,
                               const double alpha)
{
    const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
    if (basis.empty() || points.empty())
    {
        throw std::invalid_argument("Direct mixed-2D Coulomb requires basis functions and quadrature points.");
    }
    if (!std::isfinite(omega) || omega <= 0.0 || !std::isfinite(lz_bohr) || lz_bohr <= 0.0
        || !std::isfinite(alpha) || alpha <= 0.0)
    {
        throw std::invalid_argument("Direct mixed-2D Coulomb received invalid normalization parameters.");
    }

    const std::size_t dimension = basis.size();
    std::vector<bool> index_seen(dimension, false);
    for (const BasisFunction& function: basis)
    {
        if (function.global_index >= dimension || index_seen[function.global_index])
        {
            throw std::invalid_argument("Direct mixed-2D auxiliary indices must be a contiguous permutation.");
        }
        index_seen[function.global_index] = true;
    }
    if (dimension > static_cast<std::size_t>(std::numeric_limits<int>::max())
        || points.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
    {
        throw std::overflow_error("Direct mixed-2D matrix dimensions exceed the BLAS integer range.");
    }

    Result result;
    result.matrix.dimension = dimension;
    result.matrix.values.assign(dimension * dimension, {0.0, 0.0});
    result.regular_g_count = points.size();
    const std::size_t npoints = points.size();
    std::vector<std::complex<double>> gram_rows(dimension * npoints, {0.0, 0.0});
    for (std::size_t ipoint = 0; ipoint < npoints; ++ipoint)
    {
        const MixedFourierPoint& mixed_point = points[ipoint];
        if (mixed_point.point.k_bohr <= 1.0e-14 || mixed_point.kz_weight_bohr <= 0.0)
        {
            throw std::invalid_argument(
                "Direct mixed-2D regular quadrature cannot contain the Gamma singular point.");
        }
        const std::vector<std::complex<double>> rho = fourier_coefficients(basis, mixed_point.point, omega);
        const double continuum_weight = mixed_point.kz_weight_bohr * lz_bohr / ModuleBase::TWO_PI;
        const double scale = std::sqrt(alpha * ModuleBase::FOUR_PI * continuum_weight
                                       / (mixed_point.point.k_bohr * mixed_point.point.k_bohr));
        for (std::size_t ib = 0; ib < basis.size(); ++ib)
        {
            gram_rows[basis[ib].global_index * npoints + ipoint] = scale * std::conj(rho[ib]);
        }
    }
    LapackConnector::herk('U',
                          'N',
                          static_cast<int>(dimension),
                          static_cast<int>(npoints),
                          1.0,
                          gram_rows.data(),
                          static_cast<int>(npoints),
                          0.0,
                          result.matrix.values.data(),
                          static_cast<int>(dimension));
    for (std::size_t row = 0; row < dimension; ++row)
    {
        result.matrix(row, row) = {result.matrix(row, row).real(), 0.0};
        for (std::size_t column = row + 1; column < dimension; ++column)
        {
            result.matrix(column, row) = std::conj(result.matrix(row, column));
        }
    }
    for (std::size_t row = 0; row < dimension; ++row)
    {
        for (std::size_t column = 0; column < dimension; ++column)
        {
            result.hermitian_residual
                = std::max(result.hermitian_residual,
                           std::abs(result.matrix(row, column) - std::conj(result.matrix(column, row))));
        }
    }
    result.elapsed_seconds
        = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return result;
}
std::vector<std::size_t> atom_global_indices(
    const std::vector<int>& atom_types,
    const std::vector<std::vector<std::size_t>>& type_traversal_to_local)
{
    std::vector<std::size_t> result;
    std::size_t offset = 0;
    for (const int type: atom_types)
    {
        if (type < 0 || static_cast<std::size_t>(type) >= type_traversal_to_local.size())
        {
            throw std::invalid_argument("Direct G-sum Coulomb received an invalid atom type.");
        }
        const std::vector<std::size_t>& permutation = type_traversal_to_local[static_cast<std::size_t>(type)];
        std::vector<bool> seen(permutation.size(), false);
        for (const std::size_t local: permutation)
        {
            if (local >= permutation.size() || seen[local])
            {
                throw std::invalid_argument(
                    "Direct G-sum Coulomb type-local auxiliary ordering is not bijective.");
            }
            seen[local] = true;
            result.push_back(offset + local);
        }
        offset += permutation.size();
    }
    return result;
}
void write_metadata(const Result& result, const Metadata& metadata, const std::string& path)
{
    std::ofstream stream(path, std::ios::out | std::ios::trunc);
    if (!stream.good())
    {
        throw std::runtime_error("Failed to open direct G-sum metadata output: " + path);
    }
    stream << std::scientific << std::setprecision(17);
    stream << "{\n"
           << "  \"iq\": " << metadata.iq << ",\n"
           << "  \"q_direct\": [" << metadata.q_direct.x << ", " << metadata.q_direct.y << ", "
           << metadata.q_direct.z << "],\n"
           << "  \"q_cart\": [" << metadata.q_cart.x << ", " << metadata.q_cart.y << ", "
           << metadata.q_cart.z << "],\n"
           << "  \"ecut_ry\": " << metadata.ecut_ry << ",\n"
           << "  \"alpha\": " << metadata.alpha << ",\n"
           << "  \"chi\": " << metadata.chi << ",\n"
           << "  \"dimension\": " << result.matrix.dimension << ",\n"
           << "  \"regular_g_count\": " << result.regular_g_count << ",\n"
           << "  \"hermitian_residual\": " << result.hermitian_residual << ",\n"
           << "  \"elapsed_seconds\": " << result.elapsed_seconds << ",\n"
           << "  \"mpi_owner\": " << metadata.mpi_owner << ",\n"
           << "  \"mpi_size\": " << metadata.mpi_size << ",\n"
           << "  \"build_version\": \"" << json_escape(metadata.build_version) << "\"\n"
           << "}\n";
    if (!stream.good())
    {
        throw std::runtime_error("Failed while writing direct G-sum metadata output: " + path);
    }
}
std::string format_method_metadata(const MethodMetadata& metadata)
{
    if (metadata.method.empty() || !std::isfinite(metadata.ecut_ry)
        || metadata.ecut_ry <= 0.0 || metadata.kz_order <= 0
        || metadata.gamma_order <= 0 || metadata.gamma_order % 2 != 0
        || metadata.nq <= 0 || metadata.naux == 0 || metadata.source_revision.empty())
    {
        throw std::invalid_argument("invalid direct strict-2D Coulomb method metadata");
    }
    std::ostringstream output;
    output << "# ABACUS reader-v1 strict 2D Coulomb method\n"
           << "version = 1\n"
           << "method = " << metadata.method << '\n'
           << std::setprecision(17)
           << "ecut_ry = " << metadata.ecut_ry << '\n'
           << "kz_order = " << metadata.kz_order << '\n'
           << "gamma_order = " << metadata.gamma_order << '\n'
           << "nq = " << metadata.nq << '\n'
           << "naux = " << metadata.naux << '\n'
           << "source_revision = " << metadata.source_revision << '\n';

} // namespace Direct2dCoulomb
