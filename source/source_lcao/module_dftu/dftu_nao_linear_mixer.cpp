#include "dftu_nao_linear_mixer.h"

#include "source_estate/occ_matrix.h"

#include <stdexcept>

namespace DFTU_LCAO {

void mix_onsite_occ_linear(const OccupationMatrix& occupation,
                           const int atom,
                           const int l,
                           const int spin,
                           const double beta,
                           const bool initialized,
                           std::vector<double>& output)
{
    const ModuleBase::matrix& previous = occupation.mat(atom, l, spin);
    const std::size_t size = previous.nr * previous.nc;
    if (output.size() != size)
    {
        throw std::invalid_argument("LCAO occupation mixing block size changed");
    }
    if (!initialized)
    {
        return;
    }
    for (std::size_t i = 0; i < output.size(); ++i)
    {
        output[i] = beta * output[i] + (1.0 - beta) * previous.c[i];
    }
}

} // namespace DFTU_LCAO
