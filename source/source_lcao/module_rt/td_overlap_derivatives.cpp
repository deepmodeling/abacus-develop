#include "td_overlap_derivatives.h"

#include <complex>
#include <cstddef>
#include <vector>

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

} // namespace

template <typename TR>
void TD_OverlapDerivatives::build(const hamilt::HContainer<TR> &sr,
                                  const UnitCell &ucell,
                                  const BasisFlattenedIndexing &basis,
                                  const Parallel_Blkcyclic &layout,
                                  const TwoCenterIntegrator &intor,
                                  Components *contracted_hessian)
{
    const int npol = basis.npol();
    std::vector<LocalBasisBlock> rows(ucell.nat);
    std::vector<LocalBasisBlock> columns(ucell.nat);
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        rows[iat] = local_basis_block(basis, layout, iat, BasisAxis::Row);
        columns[iat] = local_basis_block(basis, layout, iat, BasisAxis::Column);
    }

    // Build the local overlap topology once. Copies preserve pair/image order
    // and allocate independent zeroed values, including off-diagonal spin blocks.
    dr_[0].reset(new hamilt::HContainer<double>(basis, layout, nullptr));
    for (int iap = 0; iap < sr.size_atom_pairs(); ++iap)
    {
        const hamilt::AtomPair<TR> &ap = sr.get_atom_pair(iap);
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
        if (contracted_hessian)
        {
            (*contracted_hessian)[dir].reset(new hamilt::HContainer<double>(*dr_[0]));
        }
    }

    // Local blocks for different atom pairs have disjoint output matrices.
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (int iap = 0; iap < dr_[0]->size_atom_pairs(); ++iap)
    {
        const hamilt::AtomPair<double> &ap = dr_[0]->get_atom_pair(iap);
        const int iat1 = ap.get_atom_i();
        const int iat2 = ap.get_atom_j();
        const LocalBasisBlock &atom_rows = rows[iat1];
        const LocalBasisBlock &atom_columns = columns[iat2];
        ModuleBase::Vector3<double> v;
        if (contracted_hessian)
        {
            v = ucell.atoms[ucell.iat2it[iat1]].vel[ucell.iat2ia[iat1]];
        }

        for (int ir = 0; ir < ap.get_R_size(); ++ir)
        {
            const ModuleBase::Vector3<int> R_index = ap.get_R_index(ir);
            const ModuleBase::Vector3<double> dtau = ucell.cal_dtau(iat1, iat2, R_index) * ucell.lat0;
            double *d[3] = {};
            double *c[3] = {};
            for (int dir = 0; dir < 3; ++dir)
            {
                d[dir] = dr_[dir]->get_atom_pair(iap).get_pointer(ir);
                if (contracted_hessian)
                {
                    c[dir] = (*contracted_hessian)[dir]->get_atom_pair(iap).get_pointer(ir);
                }
            }

            for (const LocalBasis &row : atom_rows.spatial)
            {
                for (const LocalBasis &column : atom_columns.spatial)
                {
                    double gradient[3] = {};
                    double hess[9];
                    double *hessian = contracted_hessian ? hess : nullptr;
                    intor.calculate(
                        row.label->itype, row.label->l, row.label->izeta, row.label->m, column.label->itype,
                        column.label->l, column.label->izeta, column.label->m, dtau, nullptr, gradient, hessian);

                    for (int spin = 0; spin < npol; ++spin)
                    {
                        const int local_row = row.offset + spin;
                        const int local_column = column.offset + spin;
                        const int linear_index = local_row * atom_columns.size + local_column;
                        for (int dir = 0; dir < 3; ++dir)
                        {
                            d[dir][linear_index] = gradient[dir];
                            if (contracted_hessian)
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

template void TD_OverlapDerivatives::build<double>(
    const hamilt::HContainer<double> &,
    const UnitCell &,
    const BasisFlattenedIndexing &,
    const Parallel_Blkcyclic &,
    const TwoCenterIntegrator &,
    TD_OverlapDerivatives::Components *);

template void TD_OverlapDerivatives::build<std::complex<double>>(
    const hamilt::HContainer<std::complex<double>> &,
    const UnitCell &,
    const BasisFlattenedIndexing &,
    const Parallel_Blkcyclic &,
    const TwoCenterIntegrator &,
    TD_OverlapDerivatives::Components *);

} // namespace module_rt
