#include "orbital_projection.h"

#include "source_base/module_container/base/third_party/lapack.h"
#include "source_base/module_external/blas_connector.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace ModuleBase
{
std::vector<std::complex<double>> overlap_power(
    const std::vector<std::complex<double>>& overlap, int size, double power)
{
    if (size <= 0 || overlap.size() != static_cast<size_t>(size) * size || !std::isfinite(power))
    {
        throw std::invalid_argument("Invalid orbital overlap matrix dimensions or power.");
    }
    double scale = 0.0;
    for (const std::complex<double>& value : overlap)
    {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
        {
            throw std::invalid_argument("Nonfinite orbital overlap matrix.");
        }
        scale = std::max(scale, std::abs(value));
    }
    for (int j = 0; j < size; ++j)
    {
        for (int i = 0; i <= j; ++i)
        {
            if (std::abs(overlap[i + size * j] - std::conj(overlap[j + size * i])) > 1.0e-10 * scale)
            {
                throw std::invalid_argument("Orbital overlap matrix is not Hermitian.");
            }
        }
    }
    std::vector<std::complex<double>> eigenvectors = overlap;
    std::vector<double> eigenvalues(size);
    std::vector<double> real_work(std::max(1, 3 * size - 2));
    const int work_size = std::max(1, 2 * size - 1);
    std::vector<std::complex<double>> work(work_size);
    int info = 0;
    container::lapackConnector::heev('V', 'U', size, eigenvectors.data(), size,
        eigenvalues.data(), work.data(), work_size, real_work.data(), info);
    if (info != 0)
    {
        throw std::runtime_error("Orbital overlap diagonalization failed.");
    }
    const double threshold = 64.0 * std::numeric_limits<double>::epsilon() * size * eigenvalues.back();
    if (!(eigenvalues.front() > threshold))
    {
        throw std::runtime_error("Linearly dependent or ill-conditioned projection orbitals; reduce the orbital basis or increase ecutwfc.");
    }
    std::vector<std::complex<double>> scaled = eigenvectors;
    for (int j = 0; j < size; ++j)
    {
        const double factor = std::pow(eigenvalues[j], power);
        for (int i = 0; i < size; ++i) { scaled[i + size * j] *= factor; }
    }
    std::vector<std::complex<double>> result(overlap.size());
    const std::complex<double> one(1.0, 0.0);
    const std::complex<double> zero(0.0, 0.0);
    BlasConnector::gemm_cm('N', 'C', size, size, size, one, scaled.data(), size,
                           eigenvectors.data(), size, zero, result.data(), size);
    return result;
}

double orbital_projection_weight(std::complex<double> overlap,
                                 std::complex<double> coefficient,
                                 double norm, PdosMethod method)
{
    double weight = 0.0;
    if (method == PdosMethod::Direct)
    {
        if (!(norm > 0.0) || !std::isfinite(norm))
        {
            throw std::invalid_argument("An atomic orbital has zero or invalid norm.");
        }
        weight = std::norm(overlap) / norm;
    }
    else if (method == PdosMethod::Mulliken) { weight = (std::conj(coefficient) * overlap).real(); }
    else if (method == PdosMethod::Lowdin) { weight = std::norm(overlap); }
    else { throw std::invalid_argument("Invalid orbital projection method."); }
    if (!std::isfinite(weight)) { throw std::runtime_error("Nonfinite orbital projection weight."); }
    return weight;
}
}
