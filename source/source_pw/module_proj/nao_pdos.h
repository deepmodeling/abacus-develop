#ifndef NAO_PDOS_H
#define NAO_PDOS_H

#include "radial_proj.h"
#include "source_cell/unitcell.h"

#include <fstream>
#include <memory>
#include <string>

namespace projectors
{
struct PdosOrbital
{
    int atom;
    int species;
    int l;
    int zeta;
    int m; // Real-harmonic column: 0, cos(phi), sin(phi), cos(2phi), ...
};

/// Independent, untruncated NAO projectors for spectral analysis.
/// Never changes the onsite/DFT+U projector singleton or its workspaces.
class NaoPdos
{
  public:
    void build(const UnitCell& cell, const std::string& orbital_dir, double qmax,
               double dq, int rank, std::ofstream& log);
    /// Return column-major Phi(G,orbital), including Bloch/atomic phases.
    std::vector<std::complex<double>> evaluate(
        const UnitCell& cell, const std::vector<ModuleBase::Vector3<double>>& gk);
    const std::vector<PdosOrbital>& orbitals() const { return orbitals_; }

  private:
    std::vector<std::unique_ptr<RadialProjection::RadialProjector>> radial_;
    std::vector<int> channels_;
    std::vector<PdosOrbital> orbitals_;
};
} // namespace projectors
#endif
