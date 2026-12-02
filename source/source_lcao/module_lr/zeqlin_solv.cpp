#include "zeqlin_solv.h"

#ifdef __MPI
#include <cassert>
#include <complex>
#include <stdexcept>
#include <string>
#include <vector>

#include "source_base/module_external/ddla_linalg.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"

namespace LR
{
    /// A <- (A + A^H) / 2 on the 2D layout `pA`. The Cholesky solvers read only the upper
    /// triangle, so any numerical asymmetry of A would otherwise be dropped silently instead of
    /// averaged. Native ScaLAPACK only; with a LibDDLA handle the solver averages in
    /// the handle's memory instead.
    template <typename T>
    void hermitize_2d(T* A, const Parallel_Blkcyclic& pA)
    {
        const int n = pA.nrglb();
        const T one(1.0);
        const T zero(0.0);
        std::vector<T> AH(pA.size(), T(0));
        ModuleBase::ddla_linalg::tran<T>(nullptr, 'C', n, n, one, A, pA.desc(), zero, AH.data(), pA.desc());
        for (std::size_t i = 0; i < AH.size(); ++i)
        {
            A[i] = 0.5 * (A[i] + AH[i]);
        }
    }

    template <typename T>
    void scalapack_linear_solver(const ModuleBase::DdlaContext* ddla, T* A, T* B, const Parallel_Blkcyclic& pA, const Parallel_Blkcyclic& pB)
    {
        ModuleBase::TITLE("LR", "scalapack_linear_solver");
        ModuleBase::timer::start("LR", "scalapack_linear_solver");
        const int n = pA.nrglb();
        const int nrhs = pB.ncglb();
        assert(pA.ncglb() == n);
        assert(pB.nrglb() == n);
        assert(pA.ictxt() == pB.ictxt());
        assert(pA.nb() == pB.nb());
        const int info = ModuleBase::ddla_linalg::gesv(ddla, n, nrhs, A, pA.desc(), B, pB.desc());
        if (info != 0)
        {
            ModuleBase::timer::end("LR", "scalapack_linear_solver");
            throw std::runtime_error("scalapack_linear_solver: p?gesv failed, info=" + std::to_string(info));
        }
        ModuleBase::timer::end("LR", "scalapack_linear_solver");
    }

    template <typename T>
    void scalapack_cholesky_linear_solver(const ModuleBase::DdlaContext* ddla, T* A, T* B, const Parallel_Blkcyclic& pA, const Parallel_Blkcyclic& pB)
    {
        ModuleBase::TITLE("LR", "scalapack_cholesky_linear_solver");
        ModuleBase::timer::start("LR", "scalapack_cholesky_linear_solver");
        const int n = pA.nrglb();
        const int nrhs = pB.ncglb();
        assert(pA.ncglb() == n);
        assert(pB.nrglb() == n);
        assert(pA.ictxt() == pB.ictxt());
        assert(pA.nb() == pB.nb());

        // A = U^H U, U in the upper triangle. The factorization's INFO is global output, so a
        // non-positive-definite A is reported identically on every rank.
        int info = 0;
        if (ddla != nullptr)
        {
            // A is uploaded once, averaged with its adjoint and factored in the
            // handle's memory; only X comes back. A is destroyed.
            const T one(1.0);
            const T zero(0.0);
            const T half(0.5);
            ModuleBase::ddla_linalg::ResidentMatrix<T> a(ddla, A, pA.desc(), true);
            ModuleBase::ddla_linalg::ResidentMatrix<T> ah(ddla, pA.desc());
            ModuleBase::ddla_linalg::geadd('C', n, n, one, a, zero, ah);
            ModuleBase::ddla_linalg::geadd('N', n, n, half, ah, half, a);
            ModuleBase::ddla_linalg::ResidentMatrix<T> b(ddla, B, pB.desc(), true);
            info = ModuleBase::ddla_linalg::posv('U', n, nrhs, a, b);
            if (info == 0)
            {
                b.copy_to_host(B);
            }
        }
        else
        {
            hermitize_2d(A, pA);
            info = ModuleBase::ddla_linalg::posv(ddla, 'U', n, nrhs, A, pA.desc(), B, pB.desc());
        }
        if (info != 0)
        {
            std::string message = "scalapack_cholesky_linear_solver: p?potrf/p?potrs failed, info="
                + std::to_string(info);
            if (info > 0)
            {
                message += " -- the matrix is not positive definite; "
                    "use lr_grad_solver=scalapack (LU) instead";
            }
            ModuleBase::timer::end("LR", "scalapack_cholesky_linear_solver");
            throw std::runtime_error(message);
        }
        ModuleBase::timer::end("LR", "scalapack_cholesky_linear_solver");
    }

    template void scalapack_linear_solver<double>(const ModuleBase::DdlaContext*, double*, double*, const Parallel_Blkcyclic&, const Parallel_Blkcyclic&);
    template void scalapack_linear_solver<std::complex<double>>(const ModuleBase::DdlaContext*, std::complex<double>*, std::complex<double>*,
        const Parallel_Blkcyclic&, const Parallel_Blkcyclic&);
    template void scalapack_cholesky_linear_solver<double>(const ModuleBase::DdlaContext*, double*, double*, const Parallel_Blkcyclic&,
        const Parallel_Blkcyclic&);
    template void scalapack_cholesky_linear_solver<std::complex<double>>(const ModuleBase::DdlaContext*, std::complex<double>*,
        std::complex<double>*, const Parallel_Blkcyclic&, const Parallel_Blkcyclic&);

}
#endif
