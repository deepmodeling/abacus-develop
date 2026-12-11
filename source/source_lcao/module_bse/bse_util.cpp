#include "bse_util.h"
#include "source_lcao/module_lr/utils/lr_util.hpp"

namespace BSE_Util
{
#ifdef __MPI
template <>
container::Tensor cal_dm_trans_onebase_pblas(
    const psi::Psi<double>& c,
    const Parallel_Blkcyclic& pc,
    const int& ik,
    const int& naos,
    const int& imo1, // imo1 → imo2, for excitation imo1[0,nocc), imo2[nocc,nocc+nvirt)
    const int& imo2,
    const Parallel_Orbitals& pmat,
    const double& factor)
{
    ModuleBase::TITLE("BSE_Util", "cal_dm_trans_onebase_pblas(double)");
    assert(pc.comm() == pmat.para_2d().comm());
    assert(pc.ictxt() == pmat.para_2d().ictxt());
    assert(pmat.para_2d().size() > 0);
    assert(pmat.para_2d().nrglb() == naos);
    assert(pmat.para_2d().ncglb() == naos);
    c.fix_k(ik);
    const int one = 1;

    container::Tensor dm_trans(DAT::DT_DOUBLE, DEV::CpuDevice,
        { pmat.para_2d().ncloc(), pmat.para_2d().nrloc() }); // row is "inside"(memory contiguity) for pblas

    char transa = 'N', transb = 'T';
    const double beta = 0;
    int imo1_ = imo1 + 1; // fortran index
    int imo2_ = imo2 + 1;
    // P = |imo2><imo1| in the AO basis.

    ScalapackConnector::gemm(transa, transb, naos, naos, one,
        factor, c.get_pointer(), one, imo2_, pc.desc(),
        c.get_pointer(), one, imo1_, pc.desc(),
        beta, dm_trans.data<double>(), one, one, pmat.para_2d().desc());

    return dm_trans;
}

template <>
container::Tensor cal_dm_trans_onebase_pblas(
    const psi::Psi<std::complex<double>>& c,
    const Parallel_Blkcyclic& pc,
    const int& ik,
    const int& naos,
    const int& imo1, // imo1 → imo2, for excitation imo1[0,nocc), imo2[nocc,nocc+nvirt)
    const int& imo2,
    const Parallel_Orbitals& pmat,
    const std::complex<double>& factor)
{
    ModuleBase::TITLE("BSE_Util", "cal_dm_trans_onebase_pblas(complex)");
    assert(pc.comm() == pmat.para_2d().comm());
    assert(pc.ictxt() == pmat.para_2d().ictxt());
    assert(pmat.para_2d().size() > 0);
    assert(pmat.para_2d().nrglb() == naos);
    assert(pmat.para_2d().ncglb() == naos);
    c.fix_k(ik);
    const int one = 1;

    container::Tensor dm_trans(DAT::DT_COMPLEX_DOUBLE, DEV::CpuDevice,
        { pmat.para_2d().ncloc(), pmat.para_2d().nrloc() }); // row is "inside"(memory contiguity) for pblas
    char transa = 'N', transb = 'C';
    const std::complex<double> beta(0.0, 0.0);
    int imo1_ = imo1 + 1; // fortran index
    int imo2_ = imo2 + 1;
    ScalapackConnector::gemm(transa, transb, naos, naos, one,
        factor, c.get_pointer(), one, imo2_, pc.desc(),
        c.get_pointer(), one, imo1_, pc.desc(),
        beta, dm_trans.data<std::complex<double>>(), one, one, pmat.para_2d().desc());

    return dm_trans;
}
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
    // P = |imo2><imo1| in the AO basis.

    BlasConnector::gemm_cm(transa, transb, naos, naos, one,
        factor, c.get_pointer(imo2), naos,
        c.get_pointer(imo1), naos,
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

    const std::complex<double> beta(0.0, 0.0);
    BlasConnector::gemm_cm('N', 'C', naos, naos, one,
        factor, c.get_pointer(imo2), naos,
        c.get_pointer(imo1), naos,
        beta, dm_trans.data<std::complex<double>>(), naos);

    return dm_trans;
}
}
