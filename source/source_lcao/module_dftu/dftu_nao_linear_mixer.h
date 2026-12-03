#ifndef DFTU_NAO_LINEAR_MIXER_H
#define DFTU_NAO_LINEAR_MIXER_H

#include <map>
#include <utility>
#include <vector>

class UnitCell;
class OccupationMatrix;

namespace DFTU_LCAO {

/// Temporary linear occupation mixing for LCAO onsite DFT+U (dft_plus_u=1).
/// TODO: Remove this implementation once LCAO and PW
/// occupation mixing are unified using the charge mixing framework.
/// Owned by the LCAO solver; history survives Hamiltonian and ionic rebuilds.
class OnsiteOccupationLinearMixer
{
  public:
    explicit OnsiteOccupationLinearMixer(double beta);

    void seed_save(const UnitCell& cell, const std::vector<int>& channels,
                   const OccupationMatrix& occupation);

    void update_occupation(OccupationMatrix& occupation, int atom, int l,
                           int spin, std::vector<double>& output);

  private:
    const double beta_;
    std::map<std::pair<int, int>, std::vector<double>> previous_;
};

} // namespace DFTU_LCAO

#endif
