#include "dftu_nao_linear_mixer.h"

#include "source_cell/unitcell.h"
#include "source_estate/occ_matrix.h"

#include <stdexcept>

namespace DFTU_LCAO {

OnsiteOccupationLinearMixer::OnsiteOccupationLinearMixer(const double beta) : beta_(beta) {}

void OnsiteOccupationLinearMixer::seed_save(const UnitCell& cell, const std::vector<int>& channels,
                                            const OccupationMatrix& occupation)
{
    const int spins = occupation.nspin() == 2 ? 2 : 1;
    for (int atom = 0; atom < cell.nat; ++atom)
    {
        const int l = channels.at(cell.iat2it[atom]);
        if (l < 0) { continue; }
        for (int spin = 0; spin < spins; ++spin)
        {
            const ModuleBase::matrix& matrix = occupation.mat(atom, l, spin);
            previous_[std::make_pair(atom, spin)].assign(matrix.c, matrix.c + matrix.nr * matrix.nc);
        }
    }
}

void OnsiteOccupationLinearMixer::update_occupation(OccupationMatrix& occupation, const int atom, const int l,
                                                    const int spin, std::vector<double>& output)
{
    const std::pair<int, int> key = std::make_pair(atom, spin);
    std::map<std::pair<int, int>, std::vector<double>>::iterator previous = previous_.find(key);
    if (previous != previous_.end())
    {
        if (previous->second.size() != output.size())
        {
            throw std::invalid_argument("LCAO occupation mixing block size changed");
        }
        for (std::size_t i = 0; i < output.size(); ++i)
        {
            output[i] = beta_ * output[i] + (1.0 - beta_) * previous->second[i];
        }
    }
    // No previous block: the first unseeded projection passes through.
    previous_[key] = output;
    occupation.set_flat(atom, l, spin, output);
}

} // namespace DFTU_LCAO
