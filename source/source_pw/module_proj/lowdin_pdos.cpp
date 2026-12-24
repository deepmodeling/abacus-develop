#include "lowdin_pdos.h"

#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <cmath>

projectors::LowdinPdos projectors::lowdin_pdos(
    std::vector<std::complex<double>> overlap,
    std::vector<std::complex<double>> projections,
    int norbitals,
    int nbands,
    double rtol)
{
    const size_t square = static_cast<size_t>(norbitals) * norbitals;
    const size_t count = static_cast<size_t>(norbitals) * nbands;
    if (norbitals <= 0 || nbands <= 0 || overlap.size() != square
        || projections.size() != count || !(rtol > 0.0 && rtol < 1.0))
    {
        ModuleBase::WARNING_QUIT("lowdin_pdos", "Invalid overlap/projection dimensions or threshold.");
    }
    std::vector<double> normalization(norbitals);
    for (int i = 0; i < norbitals; ++i)
    {
        const double norm = overlap[i + i * norbitals].real();
        if (!std::isfinite(norm) || norm <= 1.0e-20)
        {
            ModuleBase::WARNING_QUIT("lowdin_pdos", "An atomic orbital has zero norm in the PW basis.");
        }
        normalization[i] = 1.0 / std::sqrt(norm);
    }
    for (int j = 0; j < norbitals; ++j)
    {
        for (int i = 0; i < norbitals; ++i)
        {
            overlap[i + j * norbitals] *= normalization[i] * normalization[j];
        }
    }
    for (int ib = 0; ib < nbands; ++ib)
    {
        for (int i = 0; i < norbitals; ++i)
        {
            projections[i + ib * norbitals] *= normalization[i];
        }
    }

    // zheev overwrites S with column-major eigenvectors U.
    std::vector<double> eigenvalues(norbitals);
    const int lwork = std::max(1, 2 * norbitals - 1);
    std::vector<std::complex<double>> work(lwork);
    const int nrwork = std::max(1, 3 * norbitals - 2);
    std::vector<double> rwork(nrwork);
    const char vectors = 'V';
    const char upper = 'U';
    int info = 0;
    zheev_(&vectors, &upper, &norbitals, overlap.data(), &norbitals, eigenvalues.data(),
           work.data(), &lwork, rwork.data(), &info);
    if (info != 0 || !std::isfinite(eigenvalues.back()) || eigenvalues.back() <= 0.0
        || eigenvalues.front() < -1.0e-10 * eigenvalues.back())
    {
        ModuleBase::WARNING_QUIT("lowdin_pdos", "Atomic overlap diagonalization failed or S is not positive semidefinite.");
    }

    LowdinPdos pdos;
    pdos.smallest_eigenvalue = eigenvalues.front();
    pdos.largest_eigenvalue = eigenvalues.back();
    const double cutoff = rtol * pdos.largest_eigenvalue;
    const std::complex<double> one(1.0, 0.0);
    const std::complex<double> zero(0.0, 0.0);
    std::vector<std::complex<double>> eigen_projections(count);
    BlasConnector::gemm_cm('C', 'N', norbitals, nbands, norbitals, one, overlap.data(), norbitals,
                        projections.data(), norbitals, zero, eigen_projections.data(), norbitals);
    for (int i = 0; i < norbitals; ++i)
    {
        double scale = 0.0;
        if (eigenvalues[i] > cutoff)
        {
            scale = 1.0 / std::sqrt(eigenvalues[i]);
            ++pdos.rank;
        }
        for (int ib = 0; ib < nbands; ++ib)
        {
            eigen_projections[i + ib * norbitals] *= scale;
        }
    }
    // q = U lambda^{-1/2} U^dagger B. Keeping the final U is essential
    // to retain the original atom/l/zeta/m labels after orthogonalization.
    BlasConnector::gemm_cm('N', 'N', norbitals, nbands, norbitals, one, overlap.data(), norbitals,
                        eigen_projections.data(), norbitals, zero, projections.data(), norbitals);
    pdos.weights.resize(count);
    for (size_t i = 0; i < count; ++i)
    {
        pdos.weights[i] = std::norm(projections[i]);
    }
    return pdos;
}
