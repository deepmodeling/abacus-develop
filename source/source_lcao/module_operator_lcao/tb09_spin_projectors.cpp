#include "tb09_spin_projectors.h"

#include "source_base/module_external/blas_connector.h"

namespace hamilt
{
namespace tb09
{
// DMR spinor blocks already contain the real Pauli densities (0,x;y,z).
// Independent spin and orbital masks are needed for a distributed AO layout.
void project_pauli(const HContainer<double>& density,
                   const std::vector<Neighbor>& neighbors,
                   int np,
                   const std::vector<std::vector<PairEntry>>& plan,
                   double* result,
                   std::vector<double>& work)
{
    const double* wrapper = density.get_wrapper();
    std::vector<double> component;
    for (std::size_t i = 0; i < plan.size(); ++i)
    {
        if (plan[i].empty())
        {
            continue;
        }
        const Neighbor& row = neighbors[i];
        const int nr = row.row_spin.size();
        for (int a = 0; a < 4; ++a)
        {
            work.assign(nr * np, 0.0);
            for (const PairEntry& entry : plan[i])
            {
                const Neighbor& col = neighbors[entry.col];
                const int nc = col.col_spin.size();
                const ModuleBase::Vector3<int> translation = col.cell - row.cell;
                const double* data = wrapper ? wrapper + entry.offset
                                             : density.find_matrix(row.atom, col.atom, translation)->get_pointer();
                component.assign(nr * nc, 0.0);
                for (int r = 0; r < nr; ++r)
                {
                    if (row.row_spin[r] != a / 2)
                    {
                        continue;
                    }
                    for (int c = 0; c < nc; ++c)
                    {
                        if (col.col_spin[c] == a % 2)
                        {
                            component[r * nc + c] = data[r * nc + c];
                        }
                    }
                }
                BlasConnector::gemm('N', 'N', nr, np, nc, 1.0, component.data(), nc, col.col.data(), np,
                                    1.0, work.data(), np);
            }
            double* projected = result + a * np * np;
            BlasConnector::gemm('T', 'N', np, np, nr, 1.0, row.row.data(), np, work.data(), np, 1.0, projected, np);
        }
    }
}

// H = v0*I + vx*sigma_x + vy*sigma_y + vz*sigma_z, in the grid operator's convention.
void add_spinor_matrix(const std::vector<Neighbor>& neighbors,
                       const double* hcenter,
                       int np,
                       HContainer<std::complex<double>>& hamiltonian)
{
    std::vector<double> left;
    std::vector<double> block;
    const std::complex<double> coefficients[4][4] = {
        {{1, 0}, {0, 0}, {0, 0}, {1, 0}},
        {{0, 0}, {1, 0}, {1, 0}, {0, 0}},
        {{0, 0}, {0, -1}, {0, 1}, {0, 0}},
        {{1, 0}, {0, 0}, {0, 0}, {-1, 0}}
    };
    for (const Neighbor& row : neighbors)
    {
        const int nr = row.row_spin.size();
        if (!nr)
        {
            continue;
        }
        left.resize(nr * np);
        for (int a = 0; a < 4; ++a)
        {
            const double* correction = hcenter + a * np * np;
            BlasConnector::gemm('N', 'N', nr, np, np, 1.0, row.row.data(), np, correction, np, 0.0, left.data(), np);
            for (const Neighbor& col : neighbors)
            {
                const int nc = col.col_spin.size();
                if (!nc)
                {
                    continue;
                }
                const ModuleBase::Vector3<int> translation = col.cell - row.cell;
                BaseMatrix<std::complex<double>>* target = hamiltonian.find_matrix(row.atom, col.atom, translation);
                if (!target)
                {
                    continue;
                }
                block.resize(nr * nc);
                BlasConnector::gemm('N', 'T', nr, nc, np, 1.0, left.data(), np, col.col.data(), np,
                                    0.0, block.data(), nc);
                std::complex<double>* data = target->get_pointer();
                for (int r = 0; r < nr; ++r)
                {
                    for (int c = 0; c < nc; ++c)
                    {
                        data[r * nc + c] += coefficients[a][2 * row.row_spin[r] + col.col_spin[c]] * block[r * nc + c];
                    }
                }
            }
        }
    }
}
} // namespace tb09
} // namespace hamilt
