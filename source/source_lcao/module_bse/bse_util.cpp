#include "bse_util.h"
#include "source_base/module_external/ddla_linalg.h"
#include "source_lcao/module_lr/utils/lr_util.hpp"

namespace BSE_Util
{
#ifdef __MPI
template <>
container::Tensor cal_dm_trans_onebase_pblas(
    const ModuleBase::ddla_linalg::ResidentMatrix<double>& c_k,
    const int& naos,
    const int& imo1, // imo1 → imo2, for excitation imo1[0,nocc), imo2[nocc,nocc+nvirt)
    const int& imo2,
    const Parallel_Orbitals& pmat,
    const double& factor)
{
    ModuleBase::TITLE("BSE_Util", "cal_dm_trans_onebase_pblas(double)");
    const Parallel_Blkcyclic& matrix_dist = pmat.para_2d();
    assert(c_k.desc()[1] == matrix_dist.ictxt());
    assert(matrix_dist.size() > 0);
    assert(matrix_dist.nrglb() == naos);
    assert(matrix_dist.ncglb() == naos);
    const int one = 1;

    container::Tensor dm_trans(DAT::DT_DOUBLE, DEV::CpuDevice,
        { pmat.para_2d().ncloc(), pmat.para_2d().nrloc() }); // row is "inside"(memory contiguity) for pblas

    char transa = 'N', transb = 'T';
    const double beta = 0;
    int imo1_ = imo1 + 1; // fortran index
    int imo2_ = imo2 + 1;
    // for excitation => [C_virt * C_occ^T]^T = C_occ * C_virt^T  
    // (lhs for row-major Tensor, rhs for column-major pblas, occ_aos is contiguous)

    ModuleBase::ddla_linalg::ResidentMatrix<double> dm_backend(c_k.context(), dm_trans.data<double>(),
        matrix_dist.desc(), false);
    ModuleBase::ddla_linalg::gemm(transa, transb, naos, naos, one,
        factor, c_k, one, imo1_,
        c_k, one, imo2_,
        beta, dm_backend, one, one);
    dm_backend.copy_to_host(dm_trans.data<double>());

    return dm_trans;
}

template <>
container::Tensor cal_dm_trans_onebase_pblas(
    const ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>>& c_k,
    const int& naos,
    const int& imo1, // imo1 → imo2, for excitation imo1[0,nocc), imo2[nocc,nocc+nvirt)
    const int& imo2,
    const Parallel_Orbitals& pmat,
    const std::complex<double>& factor)
{
    ModuleBase::TITLE("BSE_Util", "cal_dm_trans_onebase_pblas(complex)");
    const Parallel_Blkcyclic& matrix_dist = pmat.para_2d();
    assert(c_k.desc()[1] == matrix_dist.ictxt());
    assert(matrix_dist.size() > 0);
    assert(matrix_dist.nrglb() == naos);
    assert(matrix_dist.ncglb() == naos);
    const int one = 1;
    const int ncol = matrix_dist.ncloc();
    const int nrow = matrix_dist.nrloc();

    container::Tensor dm_trans(DAT::DT_COMPLEX_DOUBLE, DEV::CpuDevice,
        { ncol, nrow }); // row is "inside"(memory contiguity) for pblas
    char transa = 'N', transb = 'C';
    const std::complex<double> alpha(1.0, 0.0);
    const std::complex<double> beta(0.0, 0.0);
    int imo1_ = imo1 + 1; // fortran index
    int imo2_ = imo2 + 1;
    // for excitation => [C_virt * C_occ^\dagger]^T = C_occ^* * C_virt^T
    // (lhs for row-major Tensor, rhs for column-major pblas, occ_aos is contiguous)
    
    // Since psi::get_pointer(ib) is only for global wfc, we implement the conj through pzgemm 
    // As a comparasion, see cal_dm_trans_onebase_blas(complex)
    // The product and its transpose stay in the handle's memory; only the result comes back.
    ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>> dm_trans_tmp(c_k.context(), matrix_dist.desc());
    ModuleBase::ddla_linalg::gemm(transa, transb, naos, naos, one,
            factor, c_k, one, imo2_,
            c_k, one, imo1_,
            beta, dm_trans_tmp, one, one);

    ModuleBase::ddla_linalg::ResidentMatrix<std::complex<double>> dm_backend(c_k.context(), matrix_dist.desc());
    ModuleBase::ddla_linalg::geadd('T', naos, naos, alpha, dm_trans_tmp, beta, dm_backend);
    dm_backend.copy_to_host(dm_trans.data<std::complex<double>>());

    return dm_trans;
}

template <typename T>
container::Tensor cal_dm_trans_onebase_pblas(
    const ModuleBase::DdlaContext* ddla,
    const psi::Psi<T>& c,
    const BlockCyclicDistribution& pc,
    const int& ik,
    const int& naos,
    const int& imo1,
    const int& imo2,
    const Parallel_Orbitals& pmat,
    const T& factor)
{
    assert(pc.comm() == pmat.para_2d().comm());
    assert(pc.ictxt() == pmat.para_2d().ictxt());
    c.fix_k(ik);
    // One upload of the coefficients serves both columns of the product.
    const ModuleBase::ddla_linalg::ResidentMatrix<T> c_k(ddla, c.get_pointer(), pc.desc());
    return cal_dm_trans_onebase_pblas(c_k, naos, imo1, imo2, pmat, factor);
}

template container::Tensor cal_dm_trans_onebase_pblas(const ModuleBase::DdlaContext*, const psi::Psi<double>&,
    const BlockCyclicDistribution&, const int&, const int&, const int&, const int&, const Parallel_Orbitals&,
    const double&);
template container::Tensor cal_dm_trans_onebase_pblas(const ModuleBase::DdlaContext*,
    const psi::Psi<std::complex<double>>&, const BlockCyclicDistribution&, const int&, const int&, const int&,
    const int&, const Parallel_Orbitals&, const std::complex<double>&);
#endif

template <>
container::Tensor cal_dm_trans_onebase_blas(
    const psi::Psi<double>& c,
    const int& ik,
    const int& naos,
    const int& imo1, // imo1 → imo2, for excitation imo1[0,nocc), imo2[nocc,nocc+nvirt)
    const int& imo2,
    const double& factor)
{
    ModuleBase::TITLE("BSE_Util", "cal_dm_trans_onebase_blas(double)");
    c.fix_k(ik);
    const int one = 1;

    container::Tensor dm_trans(DAT::DT_DOUBLE, DEV::CpuDevice, { naos, naos });    

    char transa = 'N', transb = 'T';
    const double beta = 0;
    // for excitation => [C_virt * C_occ^T]^T = C_occ * C_virt^T  
    // (lhs for row-major Tensor, rhs for column-major pblas, occ_aos is contiguous)

    BlasConnector::gemm_cm(transa, transb, naos, naos, one,
        factor, c.get_pointer(imo1), naos,
        c.get_pointer(imo2), naos,
        beta, dm_trans.data<double>(), naos);

    return dm_trans;
}

template <>
container::Tensor cal_dm_trans_onebase_blas(
    const psi::Psi<std::complex<double>>& c,
    const int& ik,
    const int& naos,
    const int& imo1, // imo1 → imo2, for excitation imo1[0,nocc), imo2[nocc,nocc+nvirt)
    const int& imo2,
    const std::complex<double>& factor)
{
    ModuleBase::TITLE("BSE_Util", "cal_dm_trans_onebase_blas(complex)");
    c.fix_k(ik);
    const int one = 1;

    container::Tensor dm_trans(DAT::DT_COMPLEX_DOUBLE, DEV::CpuDevice, { naos, naos });    

    char transa = 'N', transb = 'T';
    const std::complex<double> beta = 0;
    // for excitation => [C_virt * C_occ^\dagger]^T = C_occ^* * C_virt^T  
    // (lhs for row-major Tensor, rhs for column-major pblas, occ_aos is contiguous)

    std::vector<std::complex<double>> c_imo1_conj(naos);
    for (int ibasis = 0; ibasis < naos; ++ibasis) {
        c_imo1_conj[ibasis] = LR_Util::get_conj(c(imo1, ibasis));
    }
    BlasConnector::gemm_cm(transa, transb, naos, naos, one,
        factor, c_imo1_conj.data(), naos,
        c.get_pointer(imo2), naos,
        beta, dm_trans.data<std::complex<double>>(), naos);

    return dm_trans;
}
}
