//  prepare_phialpha_iRmat : prepare phialpha_r and iR_mat for outputting npy file

#ifdef __MLALGO

#include "deepks_vdrpre.h"

#include "deepks_iterate.h"
#include "lcao_deepks_io.h" // mohan add 2024-07-22
#include "source_base/constants.h"
#include "source_base/libm/libm.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/omp_thread_guard.h"
#include "source_base/parallel_reduce.h"
#include "source_hamilt/module_hcontainer/atom_pair.h"
#include "source_io/module_parameter/parameter.h"

#include <algorithm>
#include <cstdint>
#include <type_traits>
#include <unordered_map>
#include <utility>

void DeePKS_domain::prepare_phialpha_iRmat(
    const int nlocal,
    const int R_size,
    const DeePKS_Param &deepks_param,
    const std::vector<hamilt::HContainer<double> *> phialpha,
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &GridD,
    torch::Tensor &overlap,
    torch::Tensor &iRmat)
{
    ModuleBase::TITLE("DeePKS_domain", "prepare_phialpha_iRmat");
    ModuleBase::timer::start("DeePKS_domain", "prepare_phialpha_iRmat");
    constexpr torch::Dtype dtype = torch::kFloat64;

    // get the maximum nnmax
    std::vector<int> nnmax_vec(ucell.nat, 0);
    DeePKS_domain::iterate_ad1(
        ucell,
        GridD,
        orb,
        false, // no trace_alpha
        [&](const int iat,
            const ModuleBase::Vector3<double>& tau0,
            const int ibt,
            const ModuleBase::Vector3<double>& tau1,
            const int start,
            const int nw_tot,
            ModuleBase::Vector3<int> dR)
        {
            if (phialpha[0]->find_matrix(iat, ibt, dR.x, dR.y, dR.z) == nullptr)
            {
                return; // to next loop
            }
            nnmax_vec[iat]++;
        }
    );
    
    int nnmax = *std::max_element(nnmax_vec.begin(), nnmax_vec.end());
    overlap = torch::zeros({ucell.nat, nnmax, nlocal, deepks_param.des_per_atom}, dtype);
    torch::Tensor dRmat_tmp = torch::zeros({ucell.nat, nnmax, 3}, torch::kInt32);
    at::TensorAccessor<double, 4> overlap_accessor = overlap.accessor<double, 4>();
    at::TensorAccessor<int, 3> dRmat_accessor = dRmat_tmp.accessor<int, 3>();

    std::fill(nnmax_vec.begin(), nnmax_vec.end(), 0);
    DeePKS_domain::iterate_ad1(
        ucell,
        GridD,
        orb,
        false, // no trace_alpha
        [&](const int iat,
            const ModuleBase::Vector3<double>& tau0,
            const int ibt,
            const ModuleBase::Vector3<double>& tau1,
            const int start,
            const int nw_tot,
            ModuleBase::Vector3<int> dR)
        {
            hamilt::BaseMatrix<double>* overlap_mat = phialpha[0]->find_matrix(iat, ibt, dR);
            if (overlap_mat == nullptr)
            {
                return; // to next loop
            }
            dRmat_accessor[iat][nnmax_vec[iat]][0] = dR.x;
            dRmat_accessor[iat][nnmax_vec[iat]][1] = dR.y;
            dRmat_accessor[iat][nnmax_vec[iat]][2] = dR.z;

            for (int ix = 0; ix < nw_tot; ix++)
            {
                if (pv.para_2d().irloc(start + ix) < 0 || pv.para_2d().icloc(start + ix) < 0)
                {
                    continue;
                }
                for (int iy = 0; iy < deepks_param.des_per_atom; iy++)
                {
                    overlap_accessor[iat][nnmax_vec[iat]][start + ix][iy] = overlap_mat->get_value(ix, iy);
                }
            }
            nnmax_vec[iat]++;
        }
    );
#ifdef __MPI
    Parallel_Reduce::reduce_all(overlap.data_ptr<double>(), overlap.numel());
#endif
    iRmat = mapping_R(dRmat_tmp.unsqueeze(1) - dRmat_tmp.unsqueeze(2));
    ModuleBase::timer::end("DeePKS_domain", "prepare_phialpha_iRmat");
    return;
}

void DeePKS_domain::cal_vdr_precalc(const int nlocal,
                                    const int nat,
                                    const int nks,
                                    const int R_size,
                                    const DeePKS_Param& deepks_param,
                                    const std::vector<ModuleBase::Vector3<double>>& kvec_d,
                                    const std::vector<hamilt::HContainer<double>*> phialpha,
                                    const std::vector<torch::Tensor> gevdm,
                                    const UnitCell& ucell,
                                    const LCAO_Orbitals& orb,
                                    const Parallel_Orbitals& pv,
                                    const Grid_Driver& GridD,
                                    torch::Tensor& vdr_precalc)
{
    ModuleBase::TITLE("DeePKS_domain", "calc_vdr_precalc");
    ModuleBase::timer::start("DeePKS_domain", "calc_vdr_precalc");

    // Shape: (R_size, R_size, R_size, nlocal, nlocal, nat, des_per_atom)
    torch::Tensor vdr_prec = torch::zeros(
        {R_size, R_size, R_size, nlocal, nlocal, nat, deepks_param.des_per_atom},
        torch::TensorOptions().dtype(torch::kFloat64));
    at::TensorAccessor<double, 7> accessor = vdr_prec.accessor<double, 7>();

    DeePKS_domain::iterate_ad2(
        ucell, GridD, orb, false,
        [&](const int iat, const ModuleBase::Vector3<double> &tau0, const int ibt1,
            const ModuleBase::Vector3<double> &tau1, const int start1, const int nw1_tot, ModuleBase::Vector3<int> dR1,
            const int ibt2, const ModuleBase::Vector3<double> &tau2, const int start2, const int nw2_tot,
            ModuleBase::Vector3<int> dR2)
        {
            if (phialpha[0]->find_matrix(iat, ibt1, dR1.x, dR1.y, dR1.z) == nullptr ||
                phialpha[0]->find_matrix(iat, ibt2, dR2.x, dR2.y, dR2.z) == nullptr)
            {
                return;
            }

            hamilt::BaseMatrix<double> *overlap_1 = phialpha[0]->find_matrix(iat, ibt1, dR1);
            hamilt::BaseMatrix<double> *overlap_2 = phialpha[0]->find_matrix(iat, ibt2, dR2);
            assert(overlap_1->get_col_size() == overlap_2->get_col_size());

            const ModuleBase::Vector3<int> dR = dR2 - dR1;
            const int iRx = DeePKS_domain::mapping_R(dR.x);
            const int iRy = DeePKS_domain::mapping_R(dR.y);
            const int iRz = DeePKS_domain::mapping_R(dR.z);
            if (iRx >= R_size || iRy >= R_size || iRz >= R_size)
            {
                return;
            }

            // Collect MPI-local orbital indices for row (ibt1) and col (ibt2).
            std::vector<int> row_iw, row_iw_all, col_iw, col_iw_all;
            row_iw.reserve(nw1_tot);
            row_iw_all.reserve(nw1_tot);
            col_iw.reserve(nw2_tot);
            col_iw_all.reserve(nw2_tot);
            for (int iw1 = 0; iw1 < nw1_tot; ++iw1)
            {
                if (pv.para_2d().irloc(start1 + iw1) >= 0)
                {
                    row_iw.push_back(iw1);
                    row_iw_all.push_back(start1 + iw1);
                }
            }
            for (int iw2 = 0; iw2 < nw2_tot; ++iw2)
            {
                if (pv.para_2d().icloc(start2 + iw2) >= 0)
                {
                    col_iw.push_back(iw2);
                    col_iw_all.push_back(start2 + iw2);
                }
            }
            const int nrow = static_cast<int>(row_iw.size());
            const int ncol = static_cast<int>(col_iw.size());
            if (nrow == 0 || ncol == 0)
            {
                return;
            }
            const int npairs = nrow * ncol;

            int ib = 0;
            int nl = 0;
            for (int L0 = 0; L0 <= orb.Alpha[0].getLmax(); ++L0)
            {
                for (int N0 = 0; N0 < orb.Alpha[0].getNchi(L0); ++N0, ++nl)
                {
                    const int nm = 2 * L0 + 1;
                    const int nm2 = nm * nm;

                    // T_flat[k1*ncol+k2, m1*nm+m2] = pa1[iw1,ib+m1] * pa2[iw2,ib+m2]
                    std::vector<double> T_flat(npairs * nm2);
                    for (int k1 = 0; k1 < nrow; ++k1)
                    {
                        const int iw1 = row_iw[k1];
                        for (int k2 = 0; k2 < ncol; ++k2)
                        {
                            const int iw2 = col_iw[k2];
                            const int k = k1 * ncol + k2;
                            for (int m1 = 0; m1 < nm; ++m1)
                            {
                                const double a = overlap_1->get_value(iw1, ib + m1);
                                for (int m2 = 0; m2 < nm; ++m2)
                                {
                                    T_flat[k * nm2 + m1 * nm + m2] = a * overlap_2->get_value(iw2, ib + m2);
                                }
                            }
                        }
                    }

                    // gdata[v, m1*nm+m2] = gevdm[nl][iat, v, m1, m2]
                    // gevdm[nl] shape: (nat, nm, nm, nm), contiguous.
                    const double *gdata = gevdm[nl].data_ptr<double>() + iat * nm * nm2;

                    // result[k, v] = sum_m T_flat[k, m] * gdata[v, m]
                    std::vector<double> result(npairs * nm, 0.0);
                    for (int k = 0; k < npairs; ++k)
                    {
                        const double *T_row = T_flat.data() + k * nm2;
                        for (int v = 0; v < nm; ++v)
                        {
                            const double *g_row = gdata + v * nm2;
                            double sum = 0.0;
                            for (int m = 0; m < nm2; ++m)
                            {
                                sum += T_row[m] * g_row[m];
                            }
                            result[k * nm + v] = sum;
                        }
                    }

                    for (int k1 = 0; k1 < nrow; ++k1)
                    {
                        const int iw1_all = row_iw_all[k1];
                        for (int k2 = 0; k2 < ncol; ++k2)
                        {
                            const int iw2_all = col_iw_all[k2];
                            const double *res_row = result.data() + (k1 * ncol + k2) * nm;
                            for (int v = 0; v < nm; ++v)
                            {
                                accessor[iRx][iRy][iRz][iw1_all][iw2_all][iat][ib + v] += res_row[v];
                            }
                        }
                    }

                    ib += nm;
                }
            }
        });

#ifdef __MPI
    Parallel_Reduce::reduce_all(vdr_prec.data_ptr<double>(), vdr_prec.numel());
#endif

    vdr_precalc = vdr_prec;

    ModuleBase::timer::end("DeePKS_domain", "calc_vdr_precalc");
    return;
}

int DeePKS_domain::mapping_R(int R)
{
    // R_index mapping: index(R) = 2R-1 if R > 0, index(R) = -2R if R <= 0
    // after mapping, the new index [0,1,2,3,4,...] -> old index [0,1,-1,2,-2,...]
    // This manipulation makes sure that the new index is natural number
    // which makes it available to be used as index in torch::Tensor
    int R_index = 0;
    if (R > 0)
    {
        R_index = 2 * R - 1;
    }
    else
    {
        R_index = -2 * R;
    }
    return R_index;
}

torch::Tensor DeePKS_domain::mapping_R(const torch::Tensor& R_tensor)
{
    at::Tensor R = R_tensor.to(torch::kInt32);
    at::Tensor pos = R > 0;
    at::Tensor twoR_minus1 = R * 2 - 1;
    at::Tensor neg_minus2R = -2 * R;
    return at::where(pos, twoR_minus1, neg_minus2R);
}

template <typename T>
int DeePKS_domain::get_R_size(const hamilt::HContainer<T>& hcontainer)
{
    // get R_size from hcontainer
    int R_size = 0;
    if (hcontainer.size_R_loop() > 0)
    {
        for (int iR = 0; iR < hcontainer.size_R_loop(); ++iR)
        {
            ModuleBase::Vector3<int> R_vec;
            hcontainer.loop_R(iR, R_vec.x, R_vec.y, R_vec.z);
            int R_min = std::min({R_vec.x, R_vec.y, R_vec.z});
            int R_max = std::max({R_vec.x, R_vec.y, R_vec.z});
            int tmp_R_size = std::max(DeePKS_domain::mapping_R(R_min), DeePKS_domain::mapping_R(R_max)) + 1;
            if (tmp_R_size > R_size)
            {
                R_size = tmp_R_size;
            }
        }
    }
    assert(R_size > 0);
    return R_size;
}

template int DeePKS_domain::get_R_size<double>(const hamilt::HContainer<double>& hcontainer);
template int DeePKS_domain::get_R_size<std::complex<double>>(
    const hamilt::HContainer<std::complex<double>>& hcontainer);

// For deepks_grad: generate <phialpha | H_R | phialpha> in Hartree.
// Shape: (inlmax, nm_max, nm_max).
template <typename TR>
void DeePKS_domain::cal_phialpha_hamilt_proj(
    const int nlocal,
    const int nat,
    const DeePKS_Param &deepks_param,
    const std::vector<hamilt::HContainer<double> *> &phialpha,
    const hamilt::HContainer<TR> &hR,
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &GridD,
    torch::Tensor &dot_phialpha_hamilt)
{
    ModuleBase::TITLE("DeePKS_domain", "cal_phialpha_hamilt_proj");
    ModuleBase::timer::start("DeePKS_domain", "cal_phialpha_hamilt_proj");

    using TorchScalar = typename std::conditional<std::is_same<TR, double>::value, double, c10::complex<double>>::type;

    const int inlmax = deepks_param.inlmax;
    const int lmaxd = deepks_param.lmaxd;
    const int nm_max = 2 * lmaxd + 1;

    const torch::Dtype dtype = std::is_same<TR, double>::value ? torch::kFloat64 : torch::kComplexDouble;
    torch::Tensor dot_ph = torch::zeros({inlmax, nm_max, nm_max}, torch::TensorOptions().dtype(dtype));
    torch::TensorAccessor<TorchScalar, 3> dot_ph_acc = dot_ph.accessor<TorchScalar, 3>();

    DeePKS_domain::iterate_ad2(
        ucell, GridD, orb, false,
        [&](const int iat, const ModuleBase::Vector3<double> &tau0, const int ibt1,
            const ModuleBase::Vector3<double> &tau1, const int start1, const int nw1_tot, ModuleBase::Vector3<int> dR1,
            const int ibt2, const ModuleBase::Vector3<double> &tau2, const int start2, const int nw2_tot,
            ModuleBase::Vector3<int> dR2)
        {
            if (phialpha[0]->find_matrix(iat, ibt1, dR1.x, dR1.y, dR1.z) == nullptr ||
                phialpha[0]->find_matrix(iat, ibt2, dR2.x, dR2.y, dR2.z) == nullptr)
            {
                return;
            }

            const ModuleBase::Vector3<int> R_H = dR2 - dR1;

            const std::vector<int> row_indexes = pv.get_indexes_row(ibt1);
            const std::vector<int> col_indexes = pv.get_indexes_col(ibt2);
            const int row_size = static_cast<int>(row_indexes.size());
            const int col_size = static_cast<int>(col_indexes.size());
            if (row_size == 0 || col_size == 0)
            {
                return;
            }

            const hamilt::BaseMatrix<TR> *h_mat = hR.find_matrix(ibt1, ibt2, R_H.x, R_H.y, R_H.z);
            if (h_mat == nullptr)
            {
                return;
            }
            const TR *h_data = h_mat->get_pointer();

            hamilt::BaseMatrix<double> *pa1 = phialpha[0]->find_matrix(iat, ibt1, dR1);
            hamilt::BaseMatrix<double> *pa2 = phialpha[0]->find_matrix(iat, ibt2, dR2);

            const int T0 = ucell.iat2it[iat];
            const int I0 = ucell.iat2ia[iat];

            int ib = 0;
            for (int L0 = 0; L0 <= orb.Alpha[0].getLmax(); ++L0)
            {
                for (int N0 = 0; N0 < orb.Alpha[0].getNchi(L0); ++N0)
                {
                    const int inl = deepks_param.inl_index[T0](I0, L0, N0);
                    const int nm = 2 * L0 + 1;

                    for (int irow = 0; irow < row_size; ++irow)
                    {
                        for (int icol = 0; icol < col_size; ++icol)
                        {
                            const TR h_val = h_data[irow * col_size + icol];
                            if (h_val == TR{})
                            {
                                continue;
                            }
                            for (int m1 = 0; m1 < nm; ++m1)
                            {
                                const double pa1_val = pa1->get_value(row_indexes[irow], ib + m1);
                                for (int m2 = 0; m2 < nm; ++m2)
                                {
                                    dot_ph_acc[inl][m1][m2] += static_cast<TorchScalar>(
                                        pa1_val * h_val * pa2->get_value(col_indexes[icol], ib + m2));
                                }
                            }
                        }
                    }
                    ib += nm;
                }
            }
        });

#ifdef __MPI
    if (std::is_same<TR, double>::value)
    {
        Parallel_Reduce::reduce_all(dot_ph.data_ptr<double>(), dot_ph.numel());
    }
    else
    {
        Parallel_Reduce::reduce_all(
            reinterpret_cast<double *>(dot_ph.data_ptr<c10::complex<double>>()), 2 * dot_ph.numel());
    }
#endif

    // H(R) is stored internally in Ry, while all DeePKS labels and model
    // energies use Hartree. Keep this projected Hamiltonian in Hartree so
    // B^T H and B^T B are directly compatible. The direct H(R) writer applies
    // the same conversion at its output boundary.
    dot_phialpha_hamilt = 0.5 * dot_ph;

    ModuleBase::timer::end("DeePKS_domain", "cal_phialpha_hamilt_proj");
}

// For deepks_grad: generate B^T B with B = flat(vdr_precalc).
// Shape: (nat * des_per_atom, nat * des_per_atom).
void DeePKS_domain::cal_vdrpre_square(
    const int nlocal,
    const int nat,
    const int R_size,
    const DeePKS_Param &deepks_param,
    const std::vector<hamilt::HContainer<double> *> &phialpha,
    const std::vector<torch::Tensor> &gevdm,
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &GridD,
    torch::Tensor &vdrpre_square)
{
    ModuleBase::TITLE("DeePKS_domain", "cal_vdrpre_square");
    ModuleBase::timer::start("DeePKS_domain", "cal_vdrpre_square");

    const int N_alpha = nat * deepks_param.des_per_atom;
    struct Contribution
    {
        int iat;
        const hamilt::BaseMatrix<double> *left;
        const hamilt::BaseMatrix<double> *right;
    };
    struct RowBlock
    {
        std::vector<int> row_iw;
        std::vector<int> col_iw;
        std::vector<Contribution> contributions;
    };
    std::vector<RowBlock> blocks;
    std::unordered_map<std::int64_t, std::size_t> block_index;

    // Neighbor traversal uses a shared grid. Collect immutable contributions
    // here, then parallelize independent (R,mu,nu) rows below. All projector
    // centers for a row must be combined before forming its outer product.
    DeePKS_domain::iterate_ad2(
        ucell, GridD, orb, false,
        [&](const int iat, const ModuleBase::Vector3<double> &, const int ibt1, const ModuleBase::Vector3<double> &,
            const int start1, const int nw1_tot, ModuleBase::Vector3<int> dR1, const int ibt2,
            const ModuleBase::Vector3<double> &, const int start2, const int nw2_tot, ModuleBase::Vector3<int> dR2)
        {
            hamilt::BaseMatrix<double> *overlap_1 = phialpha[0]->find_matrix(iat, ibt1, dR1);
            hamilt::BaseMatrix<double> *overlap_2 = phialpha[0]->find_matrix(iat, ibt2, dR2);
            if (overlap_1 == nullptr || overlap_2 == nullptr)
            {
                return;
            }

            const ModuleBase::Vector3<int> dR = dR2 - dR1;
            const int iRx = DeePKS_domain::mapping_R(dR.x);
            const int iRy = DeePKS_domain::mapping_R(dR.y);
            const int iRz = DeePKS_domain::mapping_R(dR.z);
            if (iRx >= R_size || iRy >= R_size || iRz >= R_size)
            {
                return;
            }

            const std::int64_t key =
                (((static_cast<std::int64_t>(iRx) * R_size + iRy) * R_size + iRz) * nlocal + start1) * nlocal + start2;
            const std::pair<std::unordered_map<std::int64_t, std::size_t>::iterator, bool> inserted =
                block_index.emplace(key, blocks.size());
            if (inserted.second)
            {
                blocks.emplace_back();
                RowBlock &block = blocks.back();
                for (int iw1 = 0; iw1 < nw1_tot; ++iw1)
                {
                    if (pv.para_2d().irloc(start1 + iw1) >= 0)
                    {
                        block.row_iw.push_back(iw1);
                    }
                }
                for (int iw2 = 0; iw2 < nw2_tot; ++iw2)
                {
                    if (pv.para_2d().icloc(start2 + iw2) >= 0)
                    {
                        block.col_iw.push_back(iw2);
                    }
                }
            }
            blocks[inserted.first->second].contributions.push_back({iat, overlap_1, overlap_2});
        });

    struct Row
    {
        std::size_t block;
        int mu;
        int nu;
    };
    std::vector<Row> rows;
    for (std::size_t b = 0; b < blocks.size(); ++b)
    {
        for (const int mu : blocks[b].row_iw)
        {
            for (const int nu : blocks[b].col_iw)
            {
                rows.push_back({b, mu, nu});
            }
        }
    }
    struct Shell
    {
        int nm;
        const double *eigen_derivatives;
    };
    std::vector<Shell> shells;
    int nl = 0;
    for (int L0 = 0; L0 <= orb.Alpha[0].getLmax(); ++L0)
    {
        for (int N0 = 0; N0 < orb.Alpha[0].getNchi(L0); ++N0, ++nl)
        {
            shells.push_back({2 * L0 + 1, gevdm[nl].data_ptr<double>()});
        }
    }

    // Bound the dense B workspace per MPI rank, instead of storing B twice.
    // M = sum_batch B_batch^T B_batch; no cross-row terms are omitted.
    const torch::TensorOptions options = torch::TensorOptions().dtype(torch::kFloat64);
    const std::size_t batch_rows = std::max<std::size_t>(1, (64ULL << 20) / (sizeof(double) * N_alpha));
    {
        ModuleBase::OmpThreadGuard thread_guard;
        vdrpre_square = torch::zeros({N_alpha, N_alpha}, options);
    }
    for (std::size_t begin = 0; begin < rows.size(); begin += batch_rows)
    {
        const std::int64_t count = static_cast<std::int64_t>(std::min(batch_rows, rows.size() - begin));
        torch::Tensor B = torch::empty({count, N_alpha}, options);
        double *data = B.data_ptr<double>();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 16)
#endif
        for (std::int64_t r = 0; r < count; ++r)
        {
            double *brow = data + r * N_alpha;
            std::fill(brow, brow + N_alpha, 0.0);
            const Row &row = rows[begin + r];
            const RowBlock &block = blocks[row.block];
            for (const Contribution &contribution : block.contributions)
            {
                int ib = 0;
                for (const Shell &shell : shells)
                {
                    const int nm = shell.nm;
                    const int nm2 = nm * nm;
                    const double *gdata = shell.eigen_derivatives + contribution.iat * nm * nm2;

                    for (int v = 0; v < nm; ++v)
                    {
                        double value = 0.0;
                        const double *g_row = gdata + v * nm2;
                        for (int m1 = 0; m1 < nm; ++m1)
                        {
                            const double left = contribution.left->get_value(row.mu, ib + m1);
                            for (int m2 = 0; m2 < nm; ++m2)
                            {
                                value += left * contribution.right->get_value(row.nu, ib + m2) * g_row[m1 * nm + m2];
                            }
                        }
                        brow[contribution.iat * deepks_param.des_per_atom + ib + v] += value;
                    }
                    ib += nm;
                }
            }
        }
        ModuleBase::OmpThreadGuard thread_guard;
        vdrpre_square.addmm_(B.t(), B);
    }
#ifdef __MPI
    Parallel_Reduce::reduce_all(vdrpre_square.data_ptr<double>(), vdrpre_square.numel());
#endif

    ModuleBase::timer::end("DeePKS_domain", "cal_vdrpre_square");
}

template void DeePKS_domain::cal_phialpha_hamilt_proj<double>(
    const int,
    const int,
    const DeePKS_Param &,
    const std::vector<hamilt::HContainer<double> *> &,
    const hamilt::HContainer<double> &,
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    torch::Tensor &);

template void DeePKS_domain::cal_phialpha_hamilt_proj<std::complex<double>>(
    const int,
    const int,
    const DeePKS_Param &,
    const std::vector<hamilt::HContainer<double> *> &,
    const hamilt::HContainer<std::complex<double>> &,
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    torch::Tensor &);

void DeePKS_domain::cal_hr_label_precalc(
    const int nlocal,
    const int nat,
    const DeePKS_Param &deepks_param,
    const std::vector<hamilt::HContainer<double> *> &phialpha,
    const std::vector<torch::Tensor> &gevdm,
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &GridD,
    const torch::Tensor &dot_phialpha_hamilt_target,
    const torch::Tensor &dot_phialpha_hamilt_base,
    torch::Tensor &metric,
    torch::Tensor &projection)
{
    const int btb_R_size = 2 * DeePKS_domain::get_R_size(*phialpha[0]);
    torch::Tensor vdrpre_square;
    DeePKS_domain::cal_vdrpre_square(
        nlocal, nat, btb_R_size, deepks_param, phialpha, gevdm, ucell, orb, pv, GridD, vdrpre_square);
    torch::Tensor dot_delta = dot_phialpha_hamilt_target - dot_phialpha_hamilt_base;
    if (dot_delta.is_complex())
    {
        dot_delta = torch::real(dot_delta);
    }
    dot_delta = dot_delta.to(torch::kFloat64);

    const int nlmax = deepks_param.inlmax / nat;
    const int mmax = 2 * deepks_param.lmaxd + 1;
    dot_delta = dot_delta.reshape({nat, nlmax, mmax, mmax});
    std::vector<torch::Tensor> projection_parts;
    projection_parts.reserve(nlmax);
    for (int nl = 0; nl < nlmax; ++nl)
    {
        const int nm = gevdm[nl].size(-1);
        const torch::Tensor dot_nl = dot_delta.select(1, nl).slice(1, 0, nm).slice(2, 0, nm);
        projection_parts.push_back(torch::einsum("akmn,amn->ak", {gevdm[nl], dot_nl}));
    }

    metric = vdrpre_square.detach().contiguous();
    projection = torch::cat(projection_parts, 1).detach().contiguous();
}

#endif
