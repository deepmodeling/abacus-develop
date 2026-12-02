#include "force_rt_overlap.h"

#include "source_base/basis_flattened_indexing.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/module_external/ddla_linalg.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "source_io/module_parameter/parameter.h"
#include "td_folding.h"
#include "td_info.h"

#include <memory>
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
    // LibDDLA context for the matrix algebra, or nullptr for ScaLAPACK.
    const ModuleBase::DdlaContext* ddla = td_state.ddla();
    // get dS/dR_{x,y,z}
    std::vector<hamilt::HContainer<double>*> dsxr = td_info->get_grad_overlap();
    // allocate matrix
    const std::size_t nloc = layout.size();
    const int nrow = layout.nrloc();
    std::vector<std::complex<double>> Htmp(nloc);
    std::vector<std::complex<double>> Sinv(nloc);
    std::vector<std::complex<double>> dsxk(nloc);
    std::vector<std::complex<double>> pdsxk(nloc);
    std::vector<std::complex<double>> tmp1(nloc);
    std::vector<std::complex<double>> tmp2(nloc);
    std::vector<std::complex<double>> tmp3(nloc);
    std::vector<std::vector<std::complex<double>>> tmp_out(3, std::vector<std::complex<double>>(nloc, 0.0));
    // LibDDLA: the three accumulated force matrices stay in the handle's memory
    // over all k-points and are copied back once after the loop; per k-point,
    // DM(k), H(k) and S(k) are uploaded once, S(k) is factored once and
    // DM^T H^H S^{-1} stays resident for the three directions.
    using ModuleBase::ddla_linalg::ResidentLU;
    using ModuleBase::ddla_linalg::ResidentMatrix;
    using Complex = std::complex<double>;
    const int* desc = layout.desc();
    std::vector<std::unique_ptr<ResidentMatrix<Complex>>> out_dev;
    if (ddla != nullptr)
    {
        for (int dir = 0; dir < 3; dir++)
        {
            out_dev.emplace_back(new ResidentMatrix<Complex>(ddla, tmp_out[dir].data(), desc, true));
        }
    }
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
        const std::complex<double> two_complex = {2.0, 0.0};
        const std::complex<double> mone_complex = {-1.0, 0.0};
        const std::complex<double> zero_complex = {0.0, 0.0};

        const char N_char = 'N';
        const char T_char = 'T';
        const char C_char = 'C';

        // tmp2 = tmp1 * S^{-1}, tmp1 = DM(k)^T * H(k)^H
        std::unique_ptr<const ResidentMatrix<Complex>> dmk_dev;
        std::unique_ptr<ResidentMatrix<Complex>> tmp2_dev;
        if (ddla != nullptr)
        {
            const Complex* dmk_ptr = tmp_dmk;
            const Complex* h_ptr = Htmp.data();
            dmk_dev.reset(new ResidentMatrix<Complex>(ddla, dmk_ptr, desc));
            tmp2_dev.reset(new ResidentMatrix<Complex>(ddla, tmp2.data(), desc, false));
            {
                const ResidentMatrix<Complex> h_dev(ddla, h_ptr, desc);
                ModuleBase::ddla_linalg::gemm(T_char, C_char, nlocal, nlocal, nlocal, one_complex, *dmk_dev, h_dev,
                                              zero_complex, *tmp2_dev);
            }
            ResidentMatrix<Complex> s_dev(ddla, Sinv.data(), desc, true);
            const ResidentLU<Complex> s_lu(s_dev);
            if (s_lu.info() != 0)
            {
                ModuleBase::WARNING_QUIT("cal_foverlap_rt", "LibDDLA pgetrf found a singular S(k)");
            }
            s_lu.solve('R', nlocal, *tmp2_dev);
        }
        else
        {
        ModuleBase::ddla_linalg::gemm(ddla,
                           T_char,
                           C_char,
                           nlocal,
                           nlocal,
                           nlocal,
                           one_complex,
                           tmp_dmk,
                           layout.desc(),
                           Htmp.data(),
                           layout.desc(),
                           zero_complex,
                           tmp1.data(),
                           layout.desc());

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

            ModuleBase::ddla_linalg::gemm(ddla,
                               N_char,
                                 N_char,
                                 nlocal,
                                 nlocal,
                                 nlocal,
                                 one_complex,
                                 tmp1.data(),
                               layout.desc(),
                               Sinv.data(),
                               layout.desc(),
                               zero_complex,
                               tmp2.data(),
                               layout.desc());
        }

        for (int dir = 0; dir < 3; dir++)
        {
            ModuleBase::GlobalFunc::ZEROS(dsxk.data(), nloc);
            ModuleBase::GlobalFunc::ZEROS(pdsxk.data(), nloc);
            ModuleBase::GlobalFunc::ZEROS(tmp3.data(), nloc);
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
            if (ddla != nullptr)
            {
                // tmp_out[dir] += 2 * tmp2 * dS_k - DM^T * partial dS_k
                const Complex* dsxk_ptr = dsxk.data();
                const Complex* pdsxk_ptr = pdsxk.data();
                {
                    const ResidentMatrix<Complex> dsxk_dev(ddla, dsxk_ptr, desc);
                    ModuleBase::ddla_linalg::gemm(N_char, N_char, nlocal, nlocal, nlocal, two_complex, *tmp2_dev,
                                                  dsxk_dev, one_complex, *out_dev[dir]);
                }
                const ResidentMatrix<Complex> pdsxk_dev(ddla, pdsxk_ptr, desc);
                ModuleBase::ddla_linalg::gemm(T_char, N_char, nlocal, nlocal, nlocal, mone_complex, *dmk_dev, pdsxk_dev,
                                              one_complex, *out_dev[dir]);
                continue;
            }
            ModuleBase::ddla_linalg::gemm(ddla,
                               N_char,
                                     N_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     two_complex,
                                     tmp2.data(),
                               layout.desc(),
                               dsxk.data(),
                               layout.desc(),
                               one_complex,
                               tmp_out[dir].data(),
                               layout.desc());

            ModuleBase::ddla_linalg::gemm(ddla,
                               T_char,
                                     N_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     mone_complex,
                                     tmp_dmk,
                               layout.desc(),
                               pdsxk.data(),
                               layout.desc(),
                               one_complex,
                               tmp3.data(),
                               layout.desc());

            ModuleBase::ddla_linalg::geadd(ddla,
                                N_char,
                                      nlocal,
                                      nlocal,
                                      one_complex,
                                      tmp3.data(),
                                layout.desc(),
                                one_complex,
                                tmp_out[dir].data(),
                                layout.desc());
        }
    }
    for (std::size_t dir = 0; dir < out_dev.size(); dir++)
    {
        out_dev[dir]->copy_to_host(tmp_out[dir].data());
    }
    out_dev.clear();
#pragma omp parallel for
    for (int iat = 0; iat < ucell.nat; iat++)
    {
        double* force_tmp1 = &foverlap(iat, 0);
        const BasisRange range = basis.range(iat);
        std::vector<int> row_positions;
        std::vector<int> col_positions;
        for (int iglb = static_cast<int>(range.ibas0); iglb < static_cast<int>(range.ibas1); ++iglb)
        {
            const int irloc = layout.irloc(iglb);
            if (irloc >= 0)
            {
                row_positions.push_back(irloc);
            }
            const int icloc = layout.icloc(iglb);
            if (icloc >= 0)
            {
                col_positions.push_back(icloc);
            }
        }
        for (const int irloc : row_positions)
        {
            for (const int icloc : col_positions)
            {
                if (layout.irglb(irloc) == layout.icglb(icloc))
                {
                    const std::size_t index = static_cast<std::size_t>(irloc)
                                              + static_cast<std::size_t>(icloc) * static_cast<std::size_t>(nrow);
                    for (int dir = 0; dir < 3; dir++)
                    {
                        force_tmp1[dir] += (tmp_out[dir][index]).real();
                    }
                }
            }
        }
    }
    Parallel_Reduce::reduce_all(foverlap.c, foverlap.nr * foverlap.nc);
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
