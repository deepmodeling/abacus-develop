#ifdef __MLALGO

#include "deepks_fpre.h"

#include "deepks_iterate.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/omp_thread_guard.h"
#include "source_base/parallel_device.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_base/vector3.h"

#include <algorithm>
#include <cassert>
#include <complex>
#include <cstdint>
#include <limits>
#include <type_traits>

/// D_{m1,m2} = sum_{mu,nu} rho_{mu,nu} <chi_mu|alpha_m1><alpha_m2|chi_nu>
template <typename TK>
void DeePKS_domain::cal_pdm_gradients(
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &GridD,
    const DeePKS_Param &deepks_param,
    const std::vector<hamilt::HContainer<double> *> &phialpha,
    const hamilt::HContainer<double> &dmr,
    const bool force,
    const bool stress,
    torch::Tensor &gdmx,
    torch::Tensor &gdmepsl)
{
    ModuleBase::TITLE("DeePKS_domain", "cal_pdm_gradients");
    ModuleBase::timer::start("DeePKS_domain", "cal_pdm_gradients");
    const int nproj = deepks_param.des_per_atom;
    const int nlmax = deepks_param.inlmax / ucell.nat;
    const int mmax = 2 * deepks_param.lmaxd + 1;
    const int nat_force = force ? ucell.nat : 0;
    const int nstrain = stress ? 6 : 0;
    // Limit the OpenMP thread guard to tensor initialization.
    {
        const ModuleBase::OmpThreadGuard thread_guard;
        // gdmx = dD/dX, [3][nat_force][inlmax][mmax][mmax]
        gdmx = torch::zeros({3, nat_force, deepks_param.inlmax, mmax, mmax}, torch::kFloat64);
        // gdmepsl = dD/d\epsilon_{ij}, [nstrain][inlmax][mmax][mmax]
        gdmepsl = torch::zeros({nstrain, deepks_param.inlmax, mmax, mmax}, torch::kFloat64);
    }
    at::TensorAccessor<double, 5> dx = gdmx.accessor<double, 5>();
    at::TensorAccessor<double, 4> deps = gdmepsl.accessor<double, 4>();

    std::vector<std::vector<int>> row_indexes(ucell.nat);
    std::vector<std::vector<int>> col_indexes(ucell.nat);
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        row_indexes[iat] = pv.get_indexes_row(iat);
        col_indexes[iat] = pv.get_indexes_col(iat);
    }

#pragma omp parallel for schedule(dynamic)
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        const ModuleBase::Vector3<double> &tau0 = ucell.get_tau(iat);
        AdjacentAtomInfo adjs;
        std::vector<int> atoms;
        const std::vector<int> adjacent = get_adjacent_atoms(ucell, GridD, orb, iat, adjs, atoms);
        const int nadj = adjs.adj_num + 1;
        std::vector<int> left;
        std::vector<int> right;
        std::vector<std::size_t> row_offset(nadj);
        std::vector<std::size_t> col_offset(nadj);
        std::vector<double> row_overlap;
        std::vector<double> col_overlap;
        std::size_t col_size = 0;
        for (const int ad : adjacent)
        {
            const int ibt = atoms[ad];
            const hamilt::BaseMatrix<double> *overlap = phialpha[0]->find_matrix(iat, ibt, adjs.box[ad]);
            if (overlap == nullptr)
            {
                continue;
            }
            const double *data = overlap->get_pointer();
            if (!row_indexes[ibt].empty())
            {
                left.push_back(ad);
                row_offset[ad] = row_overlap.size();
                for (const int iw : row_indexes[ibt])
                {
                    const double *src = data + iw * nproj;
                    const double *end = src + nproj;
                    row_overlap.insert(row_overlap.end(), src, end);
                }
            }
            // Self-image position derivatives cancel.
            if (!col_indexes[ibt].empty() && (stress || ibt != iat))
            {
                right.push_back(ad);
                col_offset[ad] = col_size;
                col_size += col_indexes[ibt].size() * nproj;
                if (stress)
                {
                    for (const int iw : col_indexes[ibt])
                    {
                        const double *src = data + iw * nproj;
                        const double *end = src + nproj;
                        col_overlap.insert(col_overlap.end(), src, end);
                    }
                }
            }
        }

        if (left.empty() || right.empty())
        {
            continue;
        }

        // col_projected = rho^T S_left, row_projected = rho S_right
        const std::size_t row_size = stress ? row_overlap.size() : 0;
        std::vector<double> row_projected(row_size, 0.0);
        std::vector<double> col_projected(col_size, 0.0);
        for (const int ad1 : left)
        {
            const int ibt1 = atoms[ad1];
            const int nr = static_cast<int>(row_indexes[ibt1].size());
            const double *s1 = row_overlap.data() + row_offset[ad1];
            for (const int ad2 : right)
            {
                const int ibt2 = atoms[ad2];
                const int nc = static_cast<int>(col_indexes[ibt2].size());
                ModuleBase::Vector3<int> dR;
                if (std::is_same<TK, std::complex<double>>::value)
                {
                    dR = adjs.box[ad2] - adjs.box[ad1];
                }
                const double *dm_current = dmr.find_matrix(ibt1, ibt2, dR)->get_pointer();
                double *dt_s1 = col_projected.data() + col_offset[ad2];
                BlasConnector::gemm('T', 'N', nc, nproj, nr, 1.0, dm_current, nc, s1, nproj, 1.0, dt_s1, nproj);
                if (stress)
                {
                    const double *s2 = col_overlap.data() + col_offset[ad2];
                    double *d_s2 = row_projected.data() + row_offset[ad1];
                    BlasConnector::gemm('N', 'N', nr, nproj, nc, 1.0, dm_current, nc, s2, nproj, 1.0, d_s2, nproj);
                }
            }
        }

        for (const bool row_side : {true, false})
        {
            if (row_side && !stress)
            {
                continue;
            }
            const std::vector<int> &images = row_side ? left : right;
            const std::vector<double> &projected = row_side ? row_projected : col_projected;
            const std::vector<std::size_t> &offsets = row_side ? row_offset : col_offset;
            for (const int ad : images)
            {
                const int ibt = atoms[ad];
                const double *weights = projected.data() + offsets[ad];
                const std::vector<int> &indices = row_side ? row_indexes[ibt] : col_indexes[ibt];
                const ModuleBase::Vector3<double> r = (adjs.adjacent_tau[ad] - tau0) * ucell.lat0;
                const double *grad_overlap[3];
                for (int i = 0; i < 3; ++i)
                {
                    grad_overlap[i] = phialpha[i + 1]->find_matrix(iat, ibt, adjs.box[ad])->get_pointer();
                }
                int offset = 0;
                for (int nl = 0; nl < nlmax; ++nl)
                {
                    const int inl = iat * nlmax + nl;
                    const int nm = 2 * deepks_param.inl2l[inl] + 1;
                    for (int m2 = 0; m2 < nm; ++m2)
                    {
                        for (int m1 = 0; m1 < nm; ++m1)
                        {
                            double value[3] = {};
                            for (std::size_t iw = 0; iw < indices.size(); ++iw)
                            {
                                const int index = indices[iw] * nproj + offset + m2;
                                const double weight = weights[iw * nproj + offset + m1];
                                for (int i = 0; i < 3; ++i)
                                {
                                    value[i] += grad_overlap[i][index] * weight;
                                }
                            }
                            if (force && !row_side && ibt != iat)
                            {
                                // <alpha_m2|d chi_nu/dX_ibt> = -<d alpha_m2/dX_iat|chi_nu>
                                for (int i = 0; i < 3; ++i)
                                {
                                    // <chi_mu|alpha_m1><d alpha_m2/dX_iat|chi_nu>
                                    dx[i][iat][inl][m1][m2] += value[i];
                                    // <chi_nu|d alpha_m2/dX_iat><alpha_m1|chi_mu>
                                    dx[i][iat][inl][m2][m1] += value[i];

                                    // <chi_mu|alpha_m1><alpha_m2|d chi_nu/dX_ibt>
                                    dx[i][ibt][inl][m1][m2] -= value[i];
                                    // <d chi_nu/dX_ibt|alpha_m2><alpha_m1|chi_mu>
                                    dx[i][ibt][inl][m2][m1] -= value[i];
                                }
                            }
                            if (stress)
                            {
                                int component = 0;
                                for (int i = 0; i < 3; ++i)
                                {
                                    for (int j = i; j < 3; ++j)
                                    {
                                        deps[component++][inl][m2][m1] += value[i] * r[j];
                                    }
                                }
                            }
                        }
                    }
                    offset += nm;
                }
            }
        }
    }

#ifdef __MPI
    for (torch::Tensor *gradient : {&gdmx, &gdmepsl})
    {
        const int64_t max_count = std::numeric_limits<int>::max();
        for (int64_t offset = 0; offset < gradient->numel(); offset += max_count)
        {
            const int64_t remaining = gradient->numel() - offset;
            const int count = static_cast<int>(std::min(max_count, remaining));
            double *data = gradient->data_ptr<double>() + offset;
            Parallel_Common::reduce_data_to_root(data, count, MPI_COMM_WORLD, 0);
        }
    }
#endif
    ModuleBase::timer::end("DeePKS_domain", "cal_pdm_gradients");
}

template void DeePKS_domain::cal_pdm_gradients<double>(
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    const DeePKS_Param &,
    const std::vector<hamilt::HContainer<double> *> &,
    const hamilt::HContainer<double> &,
    const bool,
    const bool,
    torch::Tensor &,
    torch::Tensor &);

template void DeePKS_domain::cal_pdm_gradients<std::complex<double>>(
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    const DeePKS_Param &,
    const std::vector<hamilt::HContainer<double> *> &,
    const hamilt::HContainer<double> &,
    const bool,
    const bool,
    torch::Tensor &,
    torch::Tensor &);

// calculates gradient of descriptors from gradient of projected density matrices
void DeePKS_domain::cal_gvx(const int nat,
                            const DeePKS_Param& deepks_param,
                            const std::vector<torch::Tensor>& gevdm,
                            const torch::Tensor& gdmx,
                            torch::Tensor& gvx,
                            const int rank)
{
    ModuleBase::TITLE("DeePKS_domain", "cal_gvx");
    ModuleBase::timer::start("DeePKS_domain", "cal_gvx");
    // gdmr : nat(derivative) * 3 * inl(projector) * nm * nm
    std::vector<torch::Tensor> gdmr;

    if (rank == 0)
    {
        // make gdmx as tensor
        int nlmax = deepks_param.inlmax / nat;
        for (int nl = 0; nl < nlmax; ++nl)
        {
            int nm = 2 * deepks_param.inl2l[nl] + 1;
            torch::Tensor gdmx_sliced = gdmx.slice(2, nl, deepks_param.inlmax, nlmax)
                                            .slice(3, 0, nm, 1)
                                            .slice(4, 0, nm, 1)
                                            .permute({1, 0, 2, 3, 4});
            gdmr.push_back(gdmx_sliced);
        }

        assert(gdmr.size() == nlmax);

        // einsum for each inl:
        // gdmr : b:nat(derivative) * x:3 * a:inl(projector) * m:nm * n:nm
        // gevdm : a:inl * v:nm (descriptor) * m:nm (pdm, dim1) * n:nm (pdm, dim2)
        // gvx_vector : b:nat(derivative) * x:3 * a:inl(projector) * m:nm(descriptor)
        std::vector<torch::Tensor> gvx_vector;
        for (int nl = 0; nl < nlmax; ++nl)
        {
            gvx_vector.push_back(at::einsum("bxamn, avmn->bxav", {gdmr[nl], gevdm[nl]}));
        }

        // cat nv-> \sum_nl(nv) = \sum_nl(nm_nl)=des_per_atom
        // concatenate index a(inl) and m(nm)
        // gvx:d(d)/dX, size: [natom][3][natom][des_per_atom]
        gvx = torch::cat(gvx_vector, -1);

        assert(gvx.size(0) == nat);
        assert(gvx.size(1) == 3);
        assert(gvx.size(2) == nat);
        assert(gvx.size(3) == deepks_param.des_per_atom);
    }
    ModuleBase::timer::end("DeePKS_domain", "cal_gvx");
    return;
}

// For deepks_grad: generate the force metric A^T A with A = -flat(gvx).
void DeePKS_domain::cal_gvx_square(const torch::Tensor &gvx, torch::Tensor &gvx_square)
{
    ModuleBase::TITLE("DeePKS_domain", "cal_gvx_square");
    ModuleBase::timer::start("DeePKS_domain", "cal_gvx_square");

    if (gvx.defined())
    {
        const int64_t nrows = gvx.size(0) * gvx.size(1);
        const torch::Tensor values = gvx.to(torch::kFloat64);
        const torch::Tensor flat = values.reshape({nrows, values.numel() / nrows});
        gvx_square = flat.t().mm(flat);
    }

    ModuleBase::timer::end("DeePKS_domain", "cal_gvx_square");
}

#endif
