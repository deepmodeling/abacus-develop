#include "solve_propagation.h"

#include "source_base/constants.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/tool_quit.h"

#include <string>
#include <vector>

namespace module_rt
{
#ifdef __MPI
void solve_propagation(const Parallel_Blkcyclic& matrix_layout,
                       const Parallel_Blkcyclic& wfc_layout,
                       const int nband,
                       const int nlocal,
                       const double dt,
                       const std::complex<double>* Stmp,
                       const std::complex<double>* Htmp,
                       const std::complex<double>* P_k,
                       const std::complex<double>* psi_k_laststep,
                       std::complex<double>* psi_k)
{
    using Complex = std::complex<double>;
    const int* desc = matrix_layout.desc();
    const int* wfc_desc = wfc_layout.desc();

    // Both sides use the same effective Hamiltonian. Keep the input matrices intact.
    std::vector<Complex> lhs(matrix_layout.size());
    if (P_k != nullptr)
    {
        for (std::size_t i = 0; i < lhs.size(); ++i)
        {
            lhs[i] = Htmp[i] + P_k[i];
        }
    }
    else
    {
        BlasConnector::copy(matrix_layout.size(), Htmp, 1, lhs.data(), 1);
    }
    std::vector<Complex> rhs(lhs);

    // A = S + i dt H_eff / 4 and B = S - i dt H_eff / 4 for energies in Ry.
    const double dt_au = dt / ModuleBase::AU_to_FS;
    const Complex factor(0.0, 0.25 * dt_au);
    ScalapackConnector::geadd('N', nlocal, nlocal, 1.0, Stmp, 1, 1, desc, factor, lhs.data(), 1, 1, desc);
    ScalapackConnector::geadd('N', nlocal, nlocal, 1.0, Stmp, 1, 1, desc, -factor, rhs.data(), 1, 1, desc);

    // Solve A psi(t+dt) = B psi(t).
    std::vector<Complex> work(wfc_layout.size());
    ScalapackConnector::gemm('N', 'N', nlocal, nband, nlocal, 1.0, rhs.data(), 1, 1, desc,
                             psi_k_laststep, 1, 1, wfc_desc, 0.0, work.data(), 1, 1, wfc_desc);
    std::vector<int> ipiv(matrix_layout.nrloc() + matrix_layout.nb());
    int info = 0;
    ScalapackConnector::gesv(nlocal, nband, lhs.data(), 1, 1, desc,
                             ipiv.data(), work.data(), 1, 1, wfc_desc, &info);
    if (info != 0)
    {
        const std::string message = "Crank-Nicolson propagation failed, PZGESV info=" + std::to_string(info);
        ModuleBase::WARNING_QUIT("solve_propagation", message);
    }
    BlasConnector::copy(wfc_layout.size(), work.data(), 1, psi_k, 1);
}
#endif // __MPI
} // namespace module_rt
