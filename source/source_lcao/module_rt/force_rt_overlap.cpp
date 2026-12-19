#include "force_rt_overlap.h"

#include "source_base/basis_flattened_indexing.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/parallel_reduce.h"
#include "td_folding.h"
#include "td_info.h"
template <>
void cal_foverlap_rt(ModuleBase::matrix& foverlap,
                     const module_dm::Setup_DM<std::complex<double>>& dmat,
                     hamilt::Hamilt<std::complex<double>>* p_hamilt,
                     const K_Vectors& kv,
                     const BasisFlattenedIndexing& basis,
                     const Parallel_Blkcyclic& layout,
                     UnitCell& ucell,
                     TD_info& td_state)
{
#ifdef __MPI
    const int nlocal = layout.nrglb();
    assert(nlocal >= 0);

    TD_info* td_info = &td_state;
    // get dS/dR_{x,y,z}
    std::vector<hamilt::HContainer<double>*> dsxr = td_info->get_grad_overlap();
    // allocate matrix
    const std::size_t nloc = layout.size();
    const int nrow = layout.nrloc();
    const int ncol = layout.ncloc();
    std::vector<std::complex<double>> Htmp(nloc);
    std::vector<std::complex<double>> Sinv(nloc);
    std::vector<std::complex<double>> dsxk(nloc);
    std::vector<std::complex<double>> pdsxk(nloc);
    std::vector<std::complex<double>> tmp1(nloc);
    std::vector<std::complex<double>> tmp2(nloc);
    std::vector<std::vector<double>> diagonal(3, std::vector<double>(ncol, 0.0));
    for (int ik = 0; ik < kv.get_nks(); ++ik)
    {
        p_hamilt->updateHk(ik);
        // get dmk
        std::complex<double>* tmp_dmk = dmat.dm->get_dmk_ptr(ik);

        ModuleBase::GlobalFunc::ZEROS(Htmp.data(), nloc);
        ModuleBase::GlobalFunc::ZEROS(Sinv.data(), nloc);
        ModuleBase::GlobalFunc::ZEROS(tmp1.data(), nloc);
        ModuleBase::GlobalFunc::ZEROS(tmp2.data(), nloc);

        const int inc = 1;

        hamilt::MatrixBlock<std::complex<double>> h_mat;
        hamilt::MatrixBlock<std::complex<double>> s_mat;
        // get Hk Sk
        p_hamilt->matrix(h_mat, s_mat);
        BlasConnector::copy(nloc, h_mat.p, inc, Htmp.data(), inc);
        BlasConnector::copy(nloc, s_mat.p, inc, Sinv.data(), inc);

        std::vector<int> ipiv(nloc, 0);
        int info = 0;
        const int one_int = 1;
        const std::complex<double> one_complex = {1.0, 0.0};
        const std::complex<double> zero_complex = {0.0, 0.0};

        ScalapackConnector::getrf(nlocal, nlocal, Sinv.data(), one_int, one_int, layout.desc(), ipiv.data(), &info);

        int lwork = -1;
        int liwork = -1;

        // if lwork == -1, then the size of work is (at least) of length 1.
        std::vector<std::complex<double>> work(1, 0);

        // if liwork = -1, then the size of iwork is (at least) of length 1.
        std::vector<int> iwork(1, 0);

        ScalapackConnector::getri(nlocal,
                                  Sinv.data(),
                                  one_int,
                                  one_int,
                                  layout.desc(),
                                  ipiv.data(),
                                  work.data(),
                                  &lwork,
                                  iwork.data(),
                                  &liwork,
                                  &info);

        lwork = work[0].real();
        work.resize(lwork, 0);
        liwork = iwork[0];
        iwork.resize(liwork, 0);

        ScalapackConnector::getri(nlocal,
                                  Sinv.data(),
                                  one_int,
                                  one_int,
                                  layout.desc(),
                                  ipiv.data(),
                                  work.data(),
                                  &lwork,
                                  iwork.data(),
                                  &liwork,
                                  &info);

        const char N_char = 'N';
        const char C_char = 'C';

        // The slow-ion hybrid-gauge overlap force contains
        // 2 Re Tr[P H_HG^H S^-1 D_I]. P = C W C^H is already in AO
        // order. H_HG generally is not Hermitian in an electric field.
        ScalapackConnector::gemm(N_char,
                                 C_char,
                                 nlocal,
                                 nlocal,
                                 nlocal,
                                 one_complex,
                                 tmp_dmk,
                                 one_int,
                                 one_int,
                                 layout.desc(),
                                 Htmp.data(),
                                 one_int,
                                 one_int,
                                 layout.desc(),
                                 zero_complex,
                                 tmp1.data(),
                                 one_int,
                                 one_int,
                                 layout.desc());

        ScalapackConnector::gemm(N_char,
                                 N_char,
                                 nlocal,
                                 nlocal,
                                 nlocal,
                                 one_complex,
                                 tmp1.data(),
                                 one_int,
                                 one_int,
                                 layout.desc(),
                                 Sinv.data(),
                                 one_int,
                                 one_int,
                                 layout.desc(),
                                 zero_complex,
                                 tmp2.data(),
                                 one_int,
                                 one_int,
                                 layout.desc());

        // M = P H_HG^H Sinv. Reuse tmp1 for M^H so its columns align with the folded derivatives.
        ScalapackConnector::tranc(nlocal,
                                  nlocal,
                                  one_complex,
                                  tmp2.data(),
                                  one_int,
                                  one_int,
                                  layout.desc(),
                                  zero_complex,
                                  tmp1.data(),
                                  one_int,
                                  one_int,
                                  layout.desc());

        for (int dir = 0; dir < 3; ++dir)
        {
            ModuleBase::GlobalFunc::ZEROS(dsxk.data(), nloc);
            ModuleBase::GlobalFunc::ZEROS(pdsxk.data(), nloc);
            module_rt::folding_HR_td(*dsxr[dir], dsxk.data(), kv.kvec_d[ik], td_info->endpoint_A(), td_info->get_phase_hybrid(), nrow, 1);
            const ModuleBase::Vector3<double> electric_field_ry = td_info->field().efield_ha() * 2.0;
            module_rt::folding_partial_dot(*dsxr[dir],
                                           pdsxk.data(),
                                           kv.kvec_d[ik],
                                           nrow,
                                           1,
                                           &ucell,
                                           td_info->get_phase_hybrid(),
                                           td_info->endpoint_A(),
                                           electric_field_ry);

            // Only Re diag(2 M D - P B) enters the force. P is Hermitian.
            // Each process row contributes part of the inner product for column i.
#pragma omp parallel for
            for (int col = 0; col < ncol; ++col)
            {
                const std::size_t offset = static_cast<std::size_t>(col) * nrow;
                double main_term = 0.0;
                double field_term = 0.0;
                for (int row = 0; row < nrow; ++row)
                {
                    const std::size_t index = offset + row;
                    const std::complex<double>& mh = tmp1[index];
                    const std::complex<double>& d = dsxk[index];
                    const std::complex<double>& p = tmp_dmk[index];
                    const std::complex<double>& b = pdsxk[index];
                    main_term += mh.real() * d.real() + mh.imag() * d.imag();
                    field_term += p.real() * b.real() + p.imag() * b.imag();
                }
                diagonal[dir][col] += 2.0 * main_term - field_term;
            }
        }
    }
#pragma omp parallel for
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        const BasisRange range = basis.range(iat);
        for (int iglb = static_cast<int>(range.ibas0); iglb < static_cast<int>(range.ibas1); ++iglb)
        {
            const int col = layout.icloc(iglb);
            if (col >= 0)
            {
                for (int dir = 0; dir < 3; ++dir)
                {
                    foverlap(iat, dir) += diagonal[dir][col];
                }
            }
        }
    }
    const int force_size = foverlap.nr * foverlap.nc;
    Parallel_Reduce::reduce_all(foverlap.c, force_size);
    return;
#endif
}
template <>
void cal_foverlap_rt(ModuleBase::matrix& foverlap,
                     const module_dm::Setup_DM<double>& dmat,
                     hamilt::Hamilt<double>* p_hamilt,
                     const K_Vectors& kv,
                     const BasisFlattenedIndexing& basis,
                     const Parallel_Blkcyclic& layout,
                     UnitCell& ucell,
                     TD_info& td_state)
{
    return;
}
