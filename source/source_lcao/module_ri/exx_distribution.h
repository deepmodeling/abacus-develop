#ifndef EXX_DISTRIBUTION_H
#define EXX_DISTRIBUTION_H

#include <RI/physics/Exx.h>
#include <algorithm>
#include <numeric>

class ExxDistribution
{
  public:
    template <class Cell, class Basis, class T>
    ExxDistribution(const Cell& cell, const Basis& abfs, RI::Exx<int, int, 3, T>& exx)
        : atoms(cell.nat)
    {
        std::iota(atoms.begin(), atoms.end(), 0);
#if __has_include(<RI/parallel/Parallel_LRI_Equally_Weighted.h>)
        std::vector<std::size_t> sizes(cell.ntype);
        for (int t = 0; t < cell.ntype; ++t)
        {
            for (std::size_t l = 0; l < abfs.at(t).size(); ++l)
            {
                sizes[t] += (2 * l + 1) * abfs[t][l].size();
            }
            sizes[t] *= cell.atoms[t].nw;
        }
        // Preserve contiguous ownership when all local tensor dimensions match.
        if (std::adjacent_find(sizes.begin(), sizes.end(), std::not_equal_to<std::size_t>()) != sizes.end())
        {
            for (int i : atoms)
            {
                weights.emplace(i, sizes[cell.iat2it[i]]);
            }
        }
        configure(exx);
#endif
    }

    using Lists = std::pair<std::vector<int>, std::vector<std::vector<std::pair<int, std::array<int, 3>>>>>;

    Lists split(const MPI_Comm& comm, const std::array<int, 3>& period) const;

    // Ewald subtracts the Gaussian contribution locally, before pair redistribution.
    static void assign_ewald(const Lists& partition,
                             std::vector<int>& local_atoms,
                             std::vector<std::pair<int, std::array<int, 3>>>& images)
    {
        local_atoms = partition.first;
        images = partition.second.at(0);
    }

  private:
    template <class T>
    void configure(RI::Exx<int, int, 3, T>& exx) const;

    std::vector<int> atoms;
    std::map<int, std::size_t> weights;
};

#endif
