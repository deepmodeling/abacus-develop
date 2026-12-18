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
    nat_ = ucell->nat;
    dr_x_.resize(nat_);
    dr_y_.resize(nat_);
    dr_z_.resize(nat_);
    const int force_atoms = need_force ? nat_ : 0;
    for (int dir = 0; dir < 3; ++dir)
    {
        cr_[dir].resize(force_atoms);
    }
    const int npol = basis.npol();
    std::vector<LocalBasisBlock> rows(nat_);
    std::vector<LocalBasisBlock> columns(nat_);

    // Prepare the derivative containers and local basis blocks for each atom.
    for (int iat = 0; iat < nat_; ++iat)
    {
        dr_x_[iat].reset(new hamilt::HContainer<double>(basis, layout, nullptr));
        dr_y_[iat].reset(new hamilt::HContainer<double>(basis, layout, nullptr));
        dr_z_[iat].reset(new hamilt::HContainer<double>(basis, layout, nullptr));
        rows[iat] = local_basis_block(basis, layout, iat, BasisAxis::Row);
        columns[iat] = local_basis_block(basis, layout, iat, BasisAxis::Column);
    }

    // Each derivative belongs to the atom carrying the ket orbital.
    for (int iap = 0; iap < sR_template->size_atom_pairs(); ++iap)
    {
        const hamilt::AtomPair<T_sR> &ap = sR_template->get_atom_pair(iap);
        const int iat1 = ap.get_atom_i();
        const int iat2 = ap.get_atom_j();

        for (int ir = 0; ir < ap.get_R_size(); ++ir)
        {
            const ModuleBase::Vector3<int> R_index = ap.get_R_index(ir);
            dr_x_[iat2]->insert_pair(iat1, iat2, R_index);
            dr_y_[iat2]->insert_pair(iat1, iat2, R_index);
            dr_z_[iat2]->insert_pair(iat1, iat2, R_index);
        }
    }

    // Allocate zeroed storage, including the off-diagonal spin blocks.
    for (int iat = 0; iat < nat_; ++iat)
    {
        dr_x_[iat]->allocate(nullptr, true);
        dr_y_[iat]->allocate(nullptr, true);
        dr_z_[iat]->allocate(nullptr, true);
        if (need_force)
        {
            // HContainer's copy constructor reproduces the sparsity with fresh storage.
            for (int dir = 0; dir < 3; ++dir)
            {
                cr_[dir][iat].reset(new hamilt::HContainer<double>(*dr_x_[iat]));
            }
        }
    }

    // Evaluate the overlap derivatives in the rebuilt sparsity pattern.
    for (int iap = 0; iap < sR_template->size_atom_pairs(); ++iap)
    {
        const hamilt::AtomPair<T_sR> &ap = sR_template->get_atom_pair(iap);
        const int iat1 = ap.get_atom_i();
        const int iat2 = ap.get_atom_j();
        const LocalBasisBlock &atom_rows = rows[iat1];
        const LocalBasisBlock &atom_columns = columns[iat2];
        const ModuleBase::Vector3<double> &v = ucell->atoms[ucell->iat2it[iat1]].vel[ucell->iat2ia[iat1]];

        for (int ir = 0; ir < ap.get_R_size(); ++ir)
        {
            const ModuleBase::Vector3<int> R_index = ap.get_R_index(ir);
            const ModuleBase::Vector3<double> dtau = ucell->cal_dtau(iat1, iat2, R_index) * ucell->lat0;
            int R_arr[3] = {R_index.x, R_index.y, R_index.z};
            double *dx = dr_x_[iat2]->data(iat1, iat2, R_arr);
            double *dy = dr_y_[iat2]->data(iat1, iat2, R_arr);
            double *dz = dr_z_[iat2]->data(iat1, iat2, R_arr);
            double *c[3] = {};
            if (need_force)
            {
                for (int dir = 0; dir < 3; ++dir)
                {
                    c[dir] = cr_[dir][iat2]->data(iat1, iat2, R_arr);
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
                        dx[linear_index] = olm[1];
                        dy[linear_index] = olm[2];
                        dz[linear_index] = olm[3];
                        if (need_force)
                        {
                            // The integral displacement is R_ket - R_bra.
                            for (int dir = 0; dir < 3; ++dir)
                            {
                                c[dir][linear_index] = -(v.x * hess[dir] + v.y * hess[3 + dir] + v.z * hess[6 + dir]);
                            }
                        }
                    }
                }
            }
        }
    }
}

template <typename TK>
void TD_MovingGauge::get_D_k(
    const int iat,
    const ModuleBase::Vector3<double> &kvec_d,
    TK *Dk_x,
    TK *Dk_y,
    TK *Dk_z,
    const int hk_ld,
    const HybridPhase *hybrid) const
{
    fold_derivative(*dr_x_[iat], Dk_x, kvec_d, hk_ld, hybrid);
    fold_derivative(*dr_y_[iat], Dk_y, kvec_d, hk_ld, hybrid);
    fold_derivative(*dr_z_[iat], Dk_z, kvec_d, hk_ld, hybrid);
}

template <typename TK>
void TD_MovingGauge::get_P_k(
    const UnitCell *ucell,
    const ModuleBase::Vector3<double> &kvec_d,
    TK *P_k,
    std::size_t matrix_size,
    int hk_ld,
    const HybridPhase *hybrid) const
{
    std::vector<TK> Dk_x(matrix_size, TK(0.0, 0.0));
    std::vector<TK> Dk_y(matrix_size, TK(0.0, 0.0));
    std::vector<TK> Dk_z(matrix_size, TK(0.0, 0.0));

    for (int iat = 0; iat < nat_; ++iat)
    {
        std::fill(Dk_x.begin(), Dk_x.end(), TK(0.0, 0.0));
        std::fill(Dk_y.begin(), Dk_y.end(), TK(0.0, 0.0));
        std::fill(Dk_z.begin(), Dk_z.end(), TK(0.0, 0.0));

        this->get_D_k(iat, kvec_d, Dk_x.data(), Dk_y.data(), Dk_z.data(), hk_ld, hybrid);

        // Obtain the real-time velocity of atom iat from the UnitCell (in Hartree atomic units).
        const int it = ucell->iat2it[iat];
        const int ia = ucell->iat2ia[iat];
        const double vx = ucell->atoms[it].vel[ia].x;
        const double vy = ucell->atoms[it].vel[ia].y;
        const double vz = ucell->atoms[it].vel[ia].z;

        // Convert Hartree atomic velocities to the Rydberg convention used by P_k.
        const TK coef_x(0.0, -2.0 * vx);
        const TK coef_y(0.0, -2.0 * vy);
        const TK coef_z(0.0, -2.0 * vz);

        // Accumulate the contribution from atom iat to the P_k matrix.
        for (std::size_t i = 0; i < matrix_size; ++i)
        {
            P_k[i] += coef_x * Dk_x[i] + coef_y * Dk_y[i] + coef_z * Dk_z[i];
        }
    }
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
    if (cr_[0].empty())
    {
        ModuleBase::WARNING_QUIT("TD_MovingGauge::add_force_k", "Missing moving-basis force derivatives.");
    }
    const int n = layout.nrglb();
    const int ld = layout.nrloc();
    const int *desc = layout.desc();
    const std::size_t size = layout.size();
    std::vector<Complex> s(overlap, overlap + size);
    std::vector<Complex> q(size);
    get_P_k(&ucell, kvec_d, q.data(), size, ld, hybrid);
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
    std::vector<Complex> d(size);
    std::vector<Complex> c(size);
    for (int iat = 0; iat < nat_; ++iat)
    {
        const hamilt::HContainer<double> *dr[] = {dr_x_[iat].get(), dr_y_[iat].get(), dr_z_[iat].get()};
        for (int dir = 0; dir < 3; ++dir)
        {
            std::fill(d.begin(), d.end(), Complex{});
            std::fill(c.begin(), c.end(), Complex{});
            fold_derivative(*dr[dir], d.data(), kvec_d, ld, hybrid);
            fold_derivative(*cr_[dir][iat], c.data(), kvec_d, ld, hybrid);
            Complex bb{};
            Complex cc{};
            for (std::size_t i = 0; i < size; ++i)
            {
                bb += std::conj(d[i]) * q_rho[i];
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

template void TD_MovingGauge::get_D_k<std::complex<double>>(
    int iat,
    const ModuleBase::Vector3<double> &kvec_d,
    std::complex<double> *Dk_x,
    std::complex<double> *Dk_y,
    std::complex<double> *Dk_z,
    int hk_ld,
    const TD_MovingGauge::HybridPhase *hybrid) const;

template void TD_MovingGauge::get_P_k<std::complex<double>>(
    const UnitCell *ucell,
    const ModuleBase::Vector3<double> &kvec_d,
    std::complex<double> *P_k,
    std::size_t matrix_size,
    int hk_ld,
    const TD_MovingGauge::HybridPhase *hybrid) const;

} // namespace module_rt
