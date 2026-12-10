#ifndef ABACUS_TB09_AUGMENTATION_H
#define ABACUS_TB09_AUGMENTATION_H

#include <complex>
#include <iosfwd>
#include <memory>
#include <string>
#include <vector>

class AdjacentAtomInfo;
class Charge;
class Charge_Mixing;
class Parallel_Orbitals;
class TwoCenterIntegrator;
class UnitCell;
namespace hamilt
{
template <typename T> class HContainer;

/** One-center XC correction for a PBE norm-conserving LCAO Hamiltonian. */
class TB09Augmentation
{
  public:
    TB09Augmentation(const UnitCell& cell,
                     const std::string& pseudo_dir,
                     const std::string& mode, bool transverse,
                     const std::vector<AdjacentAtomInfo>& neighbors,
                     const TwoCenterIntegrator& integrator,
                     const Parallel_Orbitals& orbitals,
                     Charge& charge,
                     std::ostream& log);
    ~TB09Augmentation();

    void update_density(const HContainer<double>& density, const HContainer<double>* down, double mixing, double magnetic_mixing, bool use_history);
    void mix_collinear_density(Charge_Mixing& charge_mixer, int history_before);
    void contribute(HContainer<double>& hamiltonian, int spin) const;
    void contribute(HContainer<std::complex<double>>& hamiltonian, int spin) const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
}

#endif
