#ifdef __MPI
// #include <ATen/core/tensor_types.h>
#include "source_base/module_container/ATen/core/tensor_types.h"
#include "source_base/module_external/ddla_linalg.h"
#include "source_base/tool_title.h"
#include "source_lcao/module_lr/utils/lr_util.h"
#include "dm_diff.h"
#include <type_traits>
namespace LR
{
    void CvX(
        const ModuleBase::DdlaContext* ddla,
        const double* C,
        const Parallel_Blkcyclic& pc,
        const double* X,
        const Parallel_Blkcyclic& px,
        const int& naos,
        const int& nocc,
        const int& nvirt,
        double* CvX,
        const Parallel_Blkcyclic& pcx)
    {
        const int i1 = 1;
        const int ivirt = nocc + 1;
        char transa = 'N';
        char transb = 'N';
        const double alpha = 1.0;
        const double beta = 0;
        ModuleBase::ddla_linalg::gemm(ddla, transa,
            transb,
            naos,
            nocc,
            nvirt,
            alpha,
            C,
            i1,
            ivirt,
            pc.desc(),
            X,
            i1,
            i1,
            px.desc(),
            beta,
            CvX,
            i1,
            i1,
            pcx.desc());
    }
    void CvX(
        const ModuleBase::DdlaContext* ddla,
        const std::complex<double>* C,
        const Parallel_Blkcyclic& pc,
        const std::complex<double>* X,
        const Parallel_Blkcyclic& px,
        const int& naos,
        const int& nocc,
        const int& nvirt,
        std::complex<double>* CvX,
        const Parallel_Blkcyclic& pcx)
    {
        const int i1 = 1;
        const int ivirt = nocc + 1;
        char transa = 'N';
        char transb = 'N';
        const std::complex<double> alpha(1.0, 0.0);
        const std::complex<double> beta(0.0, 0.0);
        ModuleBase::ddla_linalg::gemm(ddla, transa,
            transb,
            naos,
            nocc,
            nvirt,
            alpha,
            C,
            i1,
            ivirt,
            pc.desc(),
            X,
            i1,
            i1,
            px.desc(),
            beta,
            CvX,
            i1,
            i1,
            pcx.desc());
    }

    void CoXT(
        const ModuleBase::DdlaContext* ddla,
        const double* C,
        const Parallel_Blkcyclic& pc,
        const double* X,
        const Parallel_Blkcyclic& px,
        const int& naos,
        const int& nocc,
        const int& nvirt,
        double* CoXT,
        const Parallel_Blkcyclic& pcxt)
    {
        const int i1 = 1;
        char transa = 'N';
        char transb = 'T';
        const double alpha = 1.0;
        const double beta = 0;
        ModuleBase::ddla_linalg::gemm(ddla, transa,
            transb,
            naos,
            nvirt,
            nocc,
            alpha,
            C,
            i1,
            i1,
            pc.desc(),
            X,
            i1,
            i1,
            px.desc(),
            beta,
            CoXT,
            i1,
            i1,
            pcxt.desc());
    }
    void CoXT(
        const ModuleBase::DdlaContext* ddla,
        const std::complex<double>* C,
        const Parallel_Blkcyclic& pc,
        const std::complex<double>* X,
        const Parallel_Blkcyclic& px,
        const int& naos,
        const int& nocc,
        const int& nvirt,
        std::complex<double>* CoXT,
        const Parallel_Blkcyclic& pcxt)
    {
        const int i1 = 1;
        char transa = 'N';
        char transb = 'T';
        const std::complex<double> alpha(1.0, 0.0);
        const std::complex<double> beta(0.0, 0.0);
        ModuleBase::ddla_linalg::gemm(ddla, transa,
            transb,
            naos,
            nvirt,
            nocc,
            alpha,
            C,
            i1,
            i1,
            pc.desc(),
            X,
            i1,
            i1,
            px.desc(),
            beta,
            CoXT,
            i1,
            i1,
            pcxt.desc());
    }

    void AAT(
        const ModuleBase::DdlaContext* ddla,
        const double* A,
        const Parallel_Blkcyclic& pa,
        const int& nrow,
        const int& ncol,
        double* C,
        const Parallel_Blkcyclic& pc,
        const bool add = false,
        const double& alpha = 1.0)
    {
        const int i1 = 1;
        char transa = 'N';
        char transb = 'T';
        const double beta = add ? 1.0 : 0.0;
        ModuleBase::ddla_linalg::gemm(ddla, transa,
            transb,
            nrow,
            nrow,
            ncol,
            alpha,
            A,
            i1,
            i1,
            pa.desc(),
            A,
            i1,
            i1,
            pa.desc(),
            beta,
            C,
            i1,
            i1,
            pc.desc());
    }
    void AAT(
        const ModuleBase::DdlaContext* ddla,
        const std::complex<double>* A,
        const Parallel_Blkcyclic& pa,
        const int& nrow,
        const int& ncol,
        std::complex<double>* C,
        const Parallel_Blkcyclic& pc,
        const bool add = false,
        const std::complex<double>& alpha = std::complex<double>(1.0, 0.0))
    {
        const int i1 = 1;
        char transa = 'N';
        char transb = 'T';
        const std::complex<double> beta(add ? 1.0 : 0.0, 0.0);
        // take conjugate of A
        std::vector<std::complex<double>> A_conj(pa.size());
        for (int i = 0; i < pa.size(); ++i)
            A_conj[i] = std::conj(A[i]);
        ModuleBase::ddla_linalg::gemm(ddla, transa,
            transb,
            nrow,
            nrow,
            ncol,
            alpha,
            A_conj.data(),
            i1,
            i1,
            pa.desc(),
            A,
            i1,
            i1,
            pa.desc(),
            beta,
            C,
            i1,
            i1,
            pc.desc());
    }

    //output: col first, consistent with blas
    // c: nao*nbands in para2d, nbands*nao in psi  (row-para and constructed: nao)
    // X: nvirt*nocc in para2d, nocc*nvirt in psi (row-para and constructed: nvirt)
    template<typename T>
    std::vector<ct::Tensor> cal_dm_diff_pblas(
        const ModuleBase::DdlaContext* ddla,
        const T* const X_istate,
        const Parallel_Blkcyclic& px,
        const psi::Psi<T, base_device::DEVICE_CPU>& c,
        const Parallel_Blkcyclic& pc,
        const int& naos,
        const int& nocc,
        const int& nvirt,
        const Parallel_Blkcyclic& pmat,
        const bool renorm_k,
        const int nspin)
    {
        ModuleBase::TITLE("hamilt_lrtd", "cal_dm_diff_pblas");
        assert(px.comm() == pc.comm() && px.comm() == pmat.comm());
        assert(px.ictxt() == pc.ictxt() && px.ictxt() == pmat.ictxt());
        T empty_block(0);
        const T* const x_data = X_istate == nullptr ? &empty_block : X_istate;
        const int nks = c.get_nk();
        const int nk = nks / nspin;

        Parallel_Blkcyclic pcx;
        LR_Util::setup_2d_division(pcx, px.nb(), naos, nocc, px.ictxt());
        ct::Tensor cvx(ct::DataTypeToEnum<T>::value, DEV::CpuDevice, { pcx.ncloc(), pcx.nrloc() });
        Parallel_Blkcyclic pcxt;
        LR_Util::setup_2d_division(pcxt, px.nb(), naos, nvirt, px.ictxt());
        ct::Tensor coxt(ct::DataTypeToEnum<T>::value, DEV::CpuDevice, { pcxt.ncloc(), pcxt.nrloc() });
        std::vector<ct::Tensor> dm_diff(nks, ct::Tensor(ct::DataTypeToEnum<T>::value, DEV::CpuDevice, { pmat.ncloc(), pmat.nrloc() }));
        for (int iks = 0;iks < nks;++iks)
        {
            c.fix_k(iks);
            const int start = iks * px.size();
            if (ddla != nullptr)
            {
                using ModuleBase::ddla_linalg::ResidentMatrix;
                BlockCyclicDistribution cvx_transposed;
                BlockCyclicDistribution coxt_transposed;
                LR_Util::setup_2d_division(cvx_transposed, px.nb(), nocc, naos, px.ictxt());
                LR_Util::setup_2d_division(coxt_transposed, px.nb(), nvirt, naos, px.ictxt());
                const int virtual_start = nocc + 1;
                const T one(1.0);
                const T zero(0.0);
                const double weight = renorm_k ? 1.0 / static_cast<double>(nk) : 1.0;
                const T positive(weight);
                const T negative(-weight);
                const char adjoint = std::is_same<T, std::complex<double>>::value ? 'C' : 'T';
                const T* const input = x_data + start;
                T* const output = dm_diff[iks].data<T>();
                const ResidentMatrix<T> coefficients(ddla, c.get_pointer(), pc.desc());
                const ResidentMatrix<T> x(ddla, input, px.desc());
                ResidentMatrix<T> cvx_t(ddla, cvx_transposed.desc());
                ResidentMatrix<T> coxt_t(ddla, coxt_transposed.desc());
                ResidentMatrix<T> result(ddla, output, pmat.desc(), false);
                // Store transposed intermediates directly. For complex A,
                // conj(A) * A^T = (A^T)^H * A^T, preserving AAT's convention
                // without a host conjugation or an intermediate readback.
                ModuleBase::ddla_linalg::gemm('T', 'T', nocc, naos, nvirt, one,
                    x, 1, 1, coefficients, 1, virtual_start, zero, cvx_t, 1, 1);
                ModuleBase::ddla_linalg::gemm('N', 'T', nvirt, naos, nocc, one,
                    x, 1, 1, coefficients, 1, 1, zero, coxt_t, 1, 1);
                ModuleBase::ddla_linalg::gemm(adjoint, 'N', naos, naos, nocc, positive, cvx_t, cvx_t, zero, result);
                ModuleBase::ddla_linalg::gemm(adjoint, 'N', naos, naos, nvirt, negative, coxt_t, coxt_t, one, result);
                result.copy_to_host(output);
                continue;
            }
            // 1. C_virt * X
            CvX(ddla, c.get_pointer(), pc, x_data + start, px, naos, nocc, nvirt, cvx.data<T>(), pcx);
            // 2. C_occ * X^T
            CoXT(ddla, c.get_pointer(), pc, x_data + start, px, naos, nocc, nvirt, coxt.data<T>(), pcxt);
            // print_colfirst(c.get_pointer(), "c_pblas", naos, nocc + nvirt);
            // print_colfirst(X_istate.get_pointer(), "X_pblas", nvirt, nocc);
            // print_colfirst(cvx.data<T>(), "cvx_pblas", naos, nocc);
            // print_colfirst(coxt.data<T>(), "coxt_pblas", naos, nvirt);
            // 3. cvx*cvx^T - coxt*coxt^T
            AAT(ddla, cvx.data<T>(), pcx, naos, nocc, dm_diff[iks].data<T>(), pmat, false, renorm_k ? (T)(1.0 / (double)nk) : (T)1.0);
            // print_colfirst(dm_diff[iks].data<T>(), "dm_diff_1_pblas", naos, naos);
            AAT(ddla, coxt.data<T>(), pcxt, naos, nvirt, dm_diff[iks].data<T>(), pmat, true, renorm_k ? (T)(-1.0 / (double)nk) : (T)(-1.0));
            // print_colfirst(dm_diff[iks].data<T>(), "dm_diff_2_pblas", naos, naos);
        }
        return dm_diff;
    }
template std::vector<container::Tensor> cal_dm_diff_pblas<double>(const ModuleBase::DdlaContext*, const double* const, const Parallel_Blkcyclic&, const psi::Psi<double, base_device::DEVICE_CPU>&, const Parallel_Blkcyclic&, const int&, const int&, const int&, const Parallel_Blkcyclic&, const bool, const int);
template std::vector<container::Tensor> cal_dm_diff_pblas<std::complex<double>>(const ModuleBase::DdlaContext*, const std::complex<double>* const, const Parallel_Blkcyclic&, const psi::Psi<std::complex<double>, base_device::DEVICE_CPU>&, const Parallel_Blkcyclic&, const int&, const int&, const int&, const Parallel_Blkcyclic&, const bool, const int);

}
#endif
