#include "force_rt_overlap.h"

#include "source_base/basis_flattened_indexing.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/parallel_reduce.h"
#include "source_estate/module_dm/edm_tddft.h"
#include "td_folding.h"
#include "td_info.h"

#include <algorithm>
#include <complex>
#include <vector>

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
    using Complex = std::complex<double>;
    const module_rt::HybridPhaseMap* hybrid = td_state.hybrid_phase_ptr();
    const std::size_t nloc = layout.size();
    const int nrow = layout.nrloc();
    const int ncol = layout.ncloc();
    ModuleBase::ComplexMatrix x;
    std::vector<Complex> dsxk(nloc);
    std::vector<Complex> pdsxk(hybrid ? nloc : 0);
    std::vector<std::vector<double>> diagonal(3, std::vector<double>(ncol, 0.0));
    for (int ik = 0; ik < kv.get_nks(); ++ik)
    {
        p_hamilt->updateHk(ik);
        hamilt::MatrixBlock<Complex> h_mat;
        hamilt::MatrixBlock<Complex> s_mat;
        p_hamilt->matrix(h_mat, s_mat);
        Complex* dmk = dmat.dm->get_dmk_ptr(ik);
        module_dm::edm_tddft(layout, h_mat, s_mat, dmk, x, module_dm::EdmForm::Full);

        for (int dir = 0; dir < 3; ++dir)
        {
            std::fill(dsxk.begin(), dsxk.end(), Complex{});
            const hamilt::HContainer<double>& dsxr = td_state.get_grad_overlap(dir);
            module_rt::fold_derivative(dsxr, dsxk.data(), kv.kvec_d[ik], nrow, hybrid);
            if (hybrid)
            {
                std::fill(pdsxk.begin(), pdsxk.end(), Complex{});
                const ModuleBase::Vector3<double> electric_field_ry = td_state.field().efield_ha() * 2.0;
                module_rt::folding_partial_dot(dsxr, pdsxk.data(), kv.kvec_d[ik], nrow, 1, &ucell,
                                               *hybrid, td_state.endpoint_A(), electric_field_ry);
            }

            // 2 Re Tr[X^H B_I] uses only ket columns on I. X = S^-1 H P need not be Hermitian.
            // Only hybrid gauge has the extra phase derivative -Re Tr[P D_I].
#pragma omp parallel for
            for (int col = 0; col < ncol; ++col)
            {
                const std::size_t offset = static_cast<std::size_t>(col) * nrow;
                double main_term = 0.0;
                double field_term = 0.0;
                for (int row = 0; row < nrow; ++row)
                {
                    const std::size_t index = offset + row;
                    main_term += (std::conj(x.c[index]) * dsxk[index]).real();
                    if (hybrid)
                    {
                        field_term += (std::conj(dmk[index]) * pdsxk[index]).real();
                    }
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
