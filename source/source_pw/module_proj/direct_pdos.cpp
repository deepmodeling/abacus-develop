#include "direct_pdos.h"

#include "source_base/module_external/blas_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"

#include <cmath>
#include <limits>

std::vector<double> projectors::direct_pdos(
    const std::vector<std::complex<double>>& phi,
    const std::complex<double>* wavefunctions,
    int npw, int norbitals, int nbands, int stride)
{
    const size_t count = static_cast<size_t>(norbitals) * nbands;
    if (npw < 0 || norbitals <= 0 || nbands <= 0 || stride < npw
        || phi.size() != static_cast<size_t>(npw) * norbitals
        || (npw > 0 && wavefunctions == nullptr)
        || count > static_cast<size_t>(std::numeric_limits<int>::max()))
    {
        ModuleBase::WARNING_QUIT("direct_pdos", "Invalid PW projection dimensions.");
    }
    std::vector<double> norms(norbitals, 0.0);
    for (int io = 0; io < norbitals; ++io)
    {
        for (int ig = 0; ig < npw; ++ig)
        {
            norms[io] += std::norm(phi[static_cast<size_t>(io) * npw + ig]);
        }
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
    Parallel_Reduce::reduce_pool(norms.data(), norbitals);
    Parallel_Reduce::reduce_pool(projections.data(), projection_count);

    std::vector<double> weights(count);
    for (int io = 0; io < norbitals; ++io)
    {
        if (!std::isfinite(norms[io]) || norms[io] <= 0.0)
        {
            ModuleBase::WARNING_QUIT("direct_pdos", "An atomic orbital has zero or invalid norm in the PW basis.");
        }
        for (int ib = 0; ib < nbands; ++ib)
        {
            const size_t index = static_cast<size_t>(ib) * norbitals + io;
            weights[index] = std::norm(projections[index]) / norms[io];
            if (!std::isfinite(weights[index]) || weights[index] > 1.0 + 1.0e-5)
            {
                ModuleBase::WARNING_QUIT("direct_pdos", "Invalid single-orbital weight; check PW normalization.");
            }
        }
    }
    return weights;
}
