#include "tb09_spin_projectors.h"

#include "source_base/module_external/blas_connector.h"

namespace hamilt
{
namespace tb09
{
// DMR spinor blocks already contain the real Pauli densities (0,x;y,z).
// Independent spin and orbital masks are needed for a distributed AO layout.
void project_pauli(
    const HContainer<double> &density,
    const std::vector<Neighbor> &neighbors,
    int projector_count,
    const std::vector<std::vector<PairEntry>> &pairs_by_row_neighbor,
    double *projected_pauli_density,
    std::vector<double> &row_projection_workspace)
{
    const double *density_storage = density.get_wrapper();
    std::vector<double> masked_density_block;
    for (std::size_t row_neighbor_index = 0; row_neighbor_index < pairs_by_row_neighbor.size(); ++row_neighbor_index)
    {
        if (pairs_by_row_neighbor[row_neighbor_index].empty())
        {
            continue;
        }
        const Neighbor &row_neighbor = neighbors[row_neighbor_index];
        const int row_count = row_neighbor.row_spin.size();
        for (int pauli_index = 0; pauli_index < 4; ++pauli_index)
        {
            row_projection_workspace.assign(row_count * projector_count, 0.0);
            for (const PairEntry &pair : pairs_by_row_neighbor[row_neighbor_index])
            {
                const Neighbor &column_neighbor = neighbors[pair.col];
                const int column_count = column_neighbor.col_spin.size();
                const ModuleBase::Vector3<int> translation = column_neighbor.cell - row_neighbor.cell;
                const double *density_block =
                    density_storage
                        ? density_storage + pair.offset
                        : density.find_matrix(row_neighbor.atom, column_neighbor.atom, translation)->get_pointer();
                masked_density_block.assign(row_count * column_count, 0.0);
                for (int row_index = 0; row_index < row_count; ++row_index)
                {
                    if (row_neighbor.row_spin[row_index] != pauli_index / 2)
                    {
                        continue;
                    }
                    for (int column_index = 0; column_index < column_count; ++column_index)
                    {
                        if (column_neighbor.col_spin[column_index] == pauli_index % 2)
                        {
                            masked_density_block[row_index * column_count + column_index] =
                                density_block[row_index * column_count + column_index];
                        }
                    }
                }
                BlasConnector::gemm(
                    'N', 'N', row_count, projector_count, column_count, 1.0, masked_density_block.data(), column_count,
                    column_neighbor.col.data(), projector_count, 1.0, row_projection_workspace.data(), projector_count);
            }
            double *projected_component = projected_pauli_density + pauli_index * projector_count * projector_count;
            BlasConnector::gemm(
                'T', 'N', projector_count, projector_count, row_count, 1.0, row_neighbor.row.data(), projector_count,
                row_projection_workspace.data(), projector_count, 1.0, projected_component, projector_count);
        }
    }
}

// H = v0*I + vx*sigma_x + vy*sigma_y + vz*sigma_z, in the grid operator's convention.
void add_spinor_matrix(
    const std::vector<Neighbor> &neighbors,
    const double *projector_pauli_potential,
    int projector_count,
    HContainer<std::complex<double>> &hamiltonian)
{
    std::vector<double> row_projected_potential;
    std::vector<double> orbital_potential_block;
    const std::complex<double> pauli_coefficients[4][4] = {{{1, 0}, {0, 0}, {0, 0}, {1, 0}},
        {{0, 0}, {1, 0}, {1, 0}, {0, 0}}, {{0, 0}, {0, -1}, {0, 1}, {0, 0}}, {{1, 0}, {0, 0}, {0, 0}, {-1, 0}}};
    for (const Neighbor &row_neighbor : neighbors)
    {
        const int row_count = row_neighbor.row_spin.size();
        if (!row_count)
        {
            continue;
        }
        row_projected_potential.resize(row_count * projector_count);
        for (int pauli_index = 0; pauli_index < 4; ++pauli_index)
        {
            const double *projector_potential_component =
                projector_pauli_potential + pauli_index * projector_count * projector_count;
            BlasConnector::gemm(
                'N', 'N', row_count, projector_count, projector_count, 1.0, row_neighbor.row.data(), projector_count,
                projector_potential_component, projector_count, 0.0, row_projected_potential.data(), projector_count);
            for (const Neighbor &column_neighbor : neighbors)
            {
                const int column_count = column_neighbor.col_spin.size();
                if (!column_count)
                {
                    continue;
                }
                const ModuleBase::Vector3<int> translation = column_neighbor.cell - row_neighbor.cell;
                BaseMatrix<std::complex<double>> *hamiltonian_block =
                    hamiltonian.find_matrix(row_neighbor.atom, column_neighbor.atom, translation);
                if (!hamiltonian_block)
                {
                    continue;
                }
                orbital_potential_block.resize(row_count * column_count);
                BlasConnector::gemm(
                    'N', 'T', row_count, column_count, projector_count, 1.0, row_projected_potential.data(),
                    projector_count, column_neighbor.col.data(), projector_count, 0.0, orbital_potential_block.data(),
                    column_count);
                std::complex<double> *hamiltonian_values = hamiltonian_block->get_pointer();
                for (int row_index = 0; row_index < row_count; ++row_index)
                {
                    for (int column_index = 0; column_index < column_count; ++column_index)
                    {
                        hamiltonian_values[row_index * column_count + column_index] +=
                            pauli_coefficients[pauli_index]
                                              [2 * row_neighbor.row_spin[row_index] +
                                                  column_neighbor.col_spin[column_index]] *
                            orbital_potential_block[row_index * column_count + column_index];
                    }
                }
            }
        }
    }
}
} // namespace tb09
} // namespace hamilt
