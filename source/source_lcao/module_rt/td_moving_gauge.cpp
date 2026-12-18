#include "source_lcao/module_rt/td_moving_gauge.h"

#include "source_base/module_external/scalapack_connector.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "td_folding.h"

#include <algorithm>
#include <complex>
#include <cstddef>
#include <string>

namespace module_rt
{

namespace
{

struct LocalBasis
{
    const BasisLabel *label;
    int offset;
};

struct LocalBasisBlock
{
    std::vector<LocalBasis> spatial;
    int size = 0;
};

enum class BasisAxis
{
    Row,
    Column
};

LocalBasisBlock local_basis_block(
    const BasisFlattenedIndexing &basis,
    const Parallel_Blkcyclic &layout,
    const int iat,
    const BasisAxis axis)
{
    LocalBasisBlock block;
    const BasisRange basis_range = basis.range(iat);
    for (std::size_t ibas = basis_range.ibas0; ibas < basis_range.ibas1; ++ibas)
    {
        const int iloc =
            axis == BasisAxis::Row ? layout.irloc(static_cast<int>(ibas)) : layout.icloc(static_cast<int>(ibas));
        if (iloc < 0)
        {
            continue;
        }
        const BasisLabel &label = basis.label(ibas);
        if (label.spin == 0)
        {
            const LocalBasis local_basis = {&label, block.size};
            block.spatial.push_back(local_basis);
        }
        ++block.size;
    }
    return block;
}

// The propagation and force derivatives use the same translation phase as S(k).
void fold_derivative(const hamilt::HContainer<double> &derivative,
                     std::complex<double> *output,
                     const ModuleBase::Vector3<double> &kvec_d,
                     const int ld,
                     const TD_MovingGauge::HybridPhase *hybrid)
{
    if (hybrid != nullptr)
    {
        folding_HR_td(derivative, output, kvec_d, hybrid->a, hybrid->values, ld, 1);
    }
    else
    {
        hamilt::folding_HR(derivative, output, kvec_d, ld, 1);
    }
}

} // namespace

template <typename T_sR>
void TD_MovingGauge::init_DR(
    const hamilt::HContainer<T_sR> *sR_template,
    const UnitCell *ucell,
    const BasisFlattenedIndexing &basis,
    const Parallel_Blkcyclic &layout,
    TwoCenterIntegrator *intor,
    const bool need_force)
{
    const int npol = basis.npol();
    column_atom_.resize(layout.ncloc());
    for (int col = 0; col < layout.ncloc(); ++col)
    {
        const int global_col = layout.icglb(col);
        column_atom_[col] = basis.atom_of(global_col);
    }
    std::vector<LocalBasisBlock> rows(ucell->nat);
    std::vector<LocalBasisBlock> columns(ucell->nat);
    for (int iat = 0; iat < ucell->nat; ++iat)
    {
        rows[iat] = local_basis_block(basis, layout, iat, BasisAxis::Row);
        columns[iat] = local_basis_block(basis, layout, iat, BasisAxis::Column);
    }

    // Build the local overlap topology once. Copies preserve pair/image order
    // and allocate independent zeroed values, including off-diagonal spin blocks.
    dr_[0].reset(new hamilt::HContainer<double>(basis, layout, nullptr));
    for (int iap = 0; iap < sR_template->size_atom_pairs(); ++iap)
    {
        const hamilt::AtomPair<T_sR> &ap = sR_template->get_atom_pair(iap);
        for (int ir = 0; ir < ap.get_R_size(); ++ir)
        {
            dr_[0]->insert_pair(ap.get_atom_i(), ap.get_atom_j(), ap.get_R_index(ir));
        }
    }
    dr_[0]->allocate(nullptr, true);
    for (int dir = 0; dir < 3; ++dir)
    {
        if (dir != 0)
        {
            dr_[dir].reset(new hamilt::HContainer<double>(*dr_[0]));
        }
        cr_[dir].reset();
        if (need_force)
        {
            cr_[dir].reset(new hamilt::HContainer<double>(*dr_[0]));
        }
    }

    for (int iap = 0; iap < dr_[0]->size_atom_pairs(); ++iap)
    {
        const hamilt::AtomPair<double> &ap = dr_[0]->get_atom_pair(iap);
        const int iat1 = ap.get_atom_i();
        const int iat2 = ap.get_atom_j();
        const LocalBasisBlock &atom_rows = rows[iat1];
        const LocalBasisBlock &atom_columns = columns[iat2];
        const ModuleBase::Vector3<double> &v = ucell->atoms[ucell->iat2it[iat1]].vel[ucell->iat2ia[iat1]];

        for (int ir = 0; ir < ap.get_R_size(); ++ir)
        {
            const ModuleBase::Vector3<int> R_index = ap.get_R_index(ir);
            const ModuleBase::Vector3<double> dtau = ucell->cal_dtau(iat1, iat2, R_index) * ucell->lat0;
            double *d[3] = {};
            double *c[3] = {};
            for (int dir = 0; dir < 3; ++dir)
            {
                d[dir] = dr_[dir]->get_atom_pair(iap).get_pointer(ir);
                if (need_force)
                {
                    c[dir] = cr_[dir]->get_atom_pair(iap).get_pointer(ir);
                }
            }

            for (const LocalBasis &row : atom_rows.spatial)
            {
                for (const LocalBasis &column : atom_columns.spatial)
                {
                    double olm[4] = {0.0, 0.0, 0.0, 0.0};
                    double hess[9];
                    double *hessian = need_force ? hess : nullptr;
                    intor->calculate(
                        row.label->itype, row.label->l, row.label->izeta, row.label->m, column.label->itype,
                        column.label->l, column.label->izeta, column.label->m, dtau, &olm[0], &olm[1], hessian);

                    for (int spin = 0; spin < npol; ++spin)
                    {
                        const int local_row = row.offset + spin;
                        const int local_column = column.offset + spin;
                        const int linear_index = local_row * atom_columns.size + local_column;
                        for (int dir = 0; dir < 3; ++dir)
                        {
                            d[dir][linear_index] = olm[dir + 1];
                            if (need_force)
                            {
                                // The integral displacement is R_ket - R_bra.
                                c[dir][linear_index] = -(v.x * hess[dir] + v.y * hess[3 + dir] + v.z * hess[6 + dir]);
                            }
                        }
                    }
                }
            }
        }
    }
}

void TD_MovingGauge::fold_connection(const UnitCell &ucell,
                                     const ModuleBase::Vector3<double> &kvec_d,
                                     const HybridPhase *hybrid,
                                     const std::size_t size,
                                     const int ld,
                                     FoldedGradients &gradients,
                                     std::complex<double> *P_k) const
{
    for (int dir = 0; dir < 3; ++dir)
    {
        gradients[dir].assign(size, std::complex<double>{});
        fold_derivative(*dr_[dir], gradients[dir].data(), kvec_d, ld, hybrid);
    }
    // P_Ry = -2i B. The ket velocity weights all rows of its column.
    for (std::size_t col = 0; col < column_atom_.size(); ++col)
    {
        const int iat = column_atom_[col];
        const ModuleBase::Vector3<double> &v = ucell.atoms[ucell.iat2it[iat]].vel[ucell.iat2ia[iat]];
        const std::complex<double> vx(0.0, -2.0 * v.x);
        const std::complex<double> vy(0.0, -2.0 * v.y);
        const std::complex<double> vz(0.0, -2.0 * v.z);
        for (int row = 0; row < ld; ++row)
        {
            const std::size_t i = col * ld + row;
            P_k[i] += vx * gradients[0][i] + vy * gradients[1][i] + vz * gradients[2][i];
        }
    }
}

void TD_MovingGauge::get_P_k(
    const UnitCell *ucell,
    const ModuleBase::Vector3<double> &kvec_d,
    std::complex<double> *P_k,
    std::size_t matrix_size,
    int hk_ld,
    const HybridPhase *hybrid) const
{
    FoldedGradients gradients;
    fold_connection(*ucell, kvec_d, hybrid, matrix_size, hk_ld, gradients, P_k);
}

void TD_MovingGauge::add_force_k(
    const UnitCell &ucell,
    const ModuleBase::Vector3<double> &kvec_d,
    const Parallel_Blkcyclic &layout,
    const std::complex<double> *overlap,
    const std::complex<double> *dmk,
    const HybridPhase *hybrid,
    ModuleBase::matrix &force) const
{
#ifdef __MPI
    using Complex = std::complex<double>;
    if (!cr_[0])
    {
        ModuleBase::WARNING_QUIT("TD_MovingGauge::add_force_k", "Missing moving-basis force derivatives.");
    }
    const int n = layout.nrglb();
    const int ld = layout.nrloc();
    const int *desc = layout.desc();
    const std::size_t size = layout.size();
    std::vector<Complex> s(overlap, overlap + size);
    std::vector<Complex> q(size);
    FoldedGradients gradients;
    fold_connection(ucell, kvec_d, hybrid, size, ld, gradients, q.data());
    // P_Ry = -2i B. Solve S Q = B once for all force components.
    for (Complex &value : q)
    {
        value *= Complex(0.0, 0.5);
    }
    std::vector<int> ipiv(ld + layout.nb());
    int info = 0;
    ScalapackConnector::gesv(n, n, s.data(), 1, 1, desc, ipiv.data(), q.data(), 1, 1, desc, &info);
    if (info != 0)
    {
        const std::string message = "Moving-basis overlap solve failed, PZGESV info=" + std::to_string(info);
        ModuleBase::WARNING_QUIT("TD_MovingGauge::add_force_k", message);
    }

    // DMK stores rho^T. For Hermitian rho and S the two BB traces are
    // conjugates. Contract D_j^dagger with Q rho locally, without a GEMM per atom.
    std::vector<Complex> q_rho(size);
    ScalapackConnector::gemm('N', 'T', n, n, n, 1.0, q.data(), 1, 1, desc, dmk, 1, 1, desc,
                             0.0, q_rho.data(), 1, 1, desc);
    // Reuse the solve workspace for C. The BB trace needs the same folded
    // gradient as propagation. Only columns belonging to atom I enter F_I.
    std::vector<Complex> &c = s;
    for (int dir = 0; dir < 3; ++dir)
    {
        std::fill(c.begin(), c.end(), Complex{});
        fold_derivative(*cr_[dir], c.data(), kvec_d, ld, hybrid);
        for (std::size_t col = 0; col < column_atom_.size(); ++col)
        {
            const int iat = column_atom_[col];
            Complex bb{};
            Complex cc{};
            for (int row = 0; row < ld; ++row)
            {
                const std::size_t i = col * ld + row;
                bb += std::conj(gradients[dir][i]) * q_rho[i];
                cc += dmk[i] * c[i];
            }
            // Twice the imaginary part for each antisymmetric pair, then Ha -> Ry.
            force(iat, dir) += 4.0 * (bb.imag() + cc.imag());
        }
    }
#endif
}

template void TD_MovingGauge::init_DR<double>(
    const hamilt::HContainer<double> *sR_template,
    const UnitCell *ucell,
    const BasisFlattenedIndexing &basis,
    const Parallel_Blkcyclic &layout,
    TwoCenterIntegrator *intor,
    bool need_force);

template void TD_MovingGauge::init_DR<std::complex<double>>(
    const hamilt::HContainer<std::complex<double>> *sR_template,
    const UnitCell *ucell,
    const BasisFlattenedIndexing &basis,
    const Parallel_Blkcyclic &layout,
    TwoCenterIntegrator *intor,
    bool need_force);

} // namespace module_rt
