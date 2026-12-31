#include "force_rt_overlap.h"

#include "source_base/basis_flattened_indexing.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "td_edm.h"
#include "td_folding.h"
#include "td_info.h"

#include <algorithm>
#include <complex>
#include <utility>
#include <vector>

namespace module_rt
{
using Complex = std::complex<double>;

template <>
void cal_foverlap_rt(ModuleBase::matrix* force,
                     std::vector<ModuleBase::ComplexMatrix>* edm,
                     const module_dm::DensityMatrix<Complex, double>& dm,
                     hamilt::Hamilt<Complex>& hamiltonian,
                     const K_Vectors& kv,
                     const UnitCell& ucell,
                     const TD_info& td_state)
{
    const Parallel_Blkcyclic& layout = td_state.layout();
    const BasisFlattenedIndexing& basis = td_state.basis();
#ifdef __MPI
    const EdmBackend backend = td_state.use_gpu_edm() ? EdmBackend::TensorGPU : EdmBackend::Distributed;
#else
    const EdmBackend backend = EdmBackend::TensorCPU;
#endif
    const HybridPhaseMap* hybrid = td_state.hybrid_phase_ptr();
    const std::size_t nloc = force ? layout.size() : 0;
    const int nrow = layout.nrloc();
    const int ncol = layout.ncloc();
    ModuleBase::ComplexMatrix x;
    if (edm)
    {
        edm->resize(kv.get_nks());
    }
    std::vector<Complex> dsxk(nloc);
    std::vector<Complex> pdsxk(hybrid ? nloc : 0);
    std::vector<std::vector<double>> diagonal(3, std::vector<double>(ncol, 0.0));
    for (int ik = 0; ik < kv.get_nks(); ++ik)
    {
        hamiltonian.updateHk(ik);
        hamilt::MatrixBlock<Complex> h_mat;
        hamilt::MatrixBlock<Complex> s_mat;
        hamiltonian.matrix(h_mat, s_mat);
        Complex* dmk = dm.get_dmk_ptr(ik);
        cal_edm_k(layout, h_mat, s_mat, dmk, x, backend);

        for (int dir = 0; force && dir < 3; ++dir)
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
        if (edm)
        {
            hermitian_edm(layout, x);
            (*edm)[ik] = std::move(x);
        }
    }
    if (!force)
    {
        return;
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
                    (*force)(iat, dir) += diagonal[dir][col];
                }
            }
        }
    }
    const int force_size = force->nr * force->nc;
    Parallel_Reduce::reduce_all(force->c, force_size);
}

template <>
void cal_foverlap_rt(ModuleBase::matrix* force,
                     std::vector<ModuleBase::ComplexMatrix>* edm,
                     const module_dm::DensityMatrix<double, double>& dm,
                     hamilt::Hamilt<double>& hamiltonian,
                     const K_Vectors& kv,
                     const UnitCell& ucell,
                     const TD_info& td_state)
{
    ModuleBase::WARNING_QUIT("cal_foverlap_rt", "RT overlap requires a complex density matrix.");
}
} // namespace module_rt
