#include "project_pdos.h"

#include "source_base/module_external/blas_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"

#include <cmath>
#include <limits>
#include <exception>
#include <stdexcept>

std::vector<double> projectors::project_pdos(
    const std::vector<std::complex<double>>& phi,
    const std::complex<double>* wavefunctions,
    int npw, int norbitals, int nbands, int stride, ModuleBase::PdosMethod method)
{
    const size_t count = static_cast<size_t>(norbitals) * nbands;
    if (npw < 0 || norbitals <= 0 || nbands <= 0 || stride < npw
        || phi.size() != static_cast<size_t>(npw) * norbitals
        || (npw > 0 && wavefunctions == nullptr)
        || count > static_cast<size_t>(std::numeric_limits<int>::max()))
    {
        ModuleBase::WARNING_QUIT("project_pdos", "Invalid PW projection dimensions.");
    }
    std::vector<double> norms;
    if (method == ModuleBase::PdosMethod::Direct)
    {
        norms.assign(norbitals, 0.0);
        for (int io = 0; io < norbitals; ++io)
        {
            for (int ig = 0; ig < npw; ++ig)
            {
                norms[io] += std::norm(phi[static_cast<size_t>(io) * npw + ig]);
            }
        }
        Parallel_Reduce::reduce_pool(norms.data(), norbitals);
    }
    const std::complex<double> one(1.0, 0.0);
    const std::complex<double> zero(0.0, 0.0);
    std::vector<std::complex<double>> projections(count, zero);
    if (npw > 0)
    {
        BlasConnector::gemm_cm('C', 'N', norbitals, nbands, npw, one, phi.data(), npw,
                               wavefunctions, stride, zero, projections.data(), norbitals);
    }
    const int projection_count = count;
    Parallel_Reduce::reduce_pool(projections.data(), projection_count);

    std::vector<std::complex<double>> amplitudes;
    try
    {
        if (method != ModuleBase::PdosMethod::Direct)
        {
            amplitudes.resize(count);
            const size_t matrix_size = static_cast<size_t>(norbitals) * norbitals;
            if (matrix_size > static_cast<size_t>(std::numeric_limits<int>::max()))
            {
                throw std::runtime_error("Orbital overlap matrix is too large.");
            }
            std::vector<std::complex<double>> overlap(matrix_size, zero);
            if (npw > 0)
            {
                BlasConnector::gemm_cm('C', 'N', norbitals, norbitals, npw, one,
                    phi.data(), npw, phi.data(), npw, zero, overlap.data(), norbitals);
            }
            const int overlap_count = matrix_size;
            Parallel_Reduce::reduce_pool(overlap.data(), overlap_count);
            const double power = method == ModuleBase::PdosMethod::Mulliken ? -1.0 : -0.5;
            const std::vector<std::complex<double>> transform = ModuleBase::overlap_power(overlap, norbitals, power);
            BlasConnector::gemm_cm('N', 'N', norbitals, nbands, norbitals, one,
                transform.data(), norbitals, projections.data(), norbitals,
                zero, amplitudes.data(), norbitals);
        }
        std::vector<double> weights(count);
        for (int ib = 0; ib < nbands; ++ib)
        {
            for (int io = 0; io < norbitals; ++io)
            {
                const size_t index = static_cast<size_t>(ib) * norbitals + io;
                const std::complex<double> projection = method == ModuleBase::PdosMethod::Lowdin
                    ? amplitudes[index] : projections[index];
                const std::complex<double> coefficient = method == ModuleBase::PdosMethod::Mulliken
                    ? amplitudes[index] : zero;
                const double norm = method == ModuleBase::PdosMethod::Direct ? norms[io] : 1.0;
                weights[index] = ModuleBase::orbital_projection_weight(projection, coefficient, norm, method);
                if (method == ModuleBase::PdosMethod::Direct && weights[index] > 1.0 + 1.0e-5)
                {
                    throw std::runtime_error("Invalid single-orbital weight; check PW normalization.");
                }
            }
        }
        return weights;
    }
    catch (const std::exception& e) { ModuleBase::WARNING_QUIT("project_pdos", e.what()); }
    return {};
}
