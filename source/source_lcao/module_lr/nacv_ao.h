#ifndef ABACUS_LR_NACV_AO_H
#define ABACUS_LR_NACV_AO_H

#include "source_psi/psi.h"
#include <vector>

class Parallel_Blkcyclic;
namespace container
{
class Tensor;
}

namespace LR
{
/// Borrow the dense orbital data for one Gamma-point transition, without the force grid.
struct NacvOrbitals
{
    const Parallel_Blkcyclic &ao;
    const Parallel_Blkcyclic &pc;
    const std::vector<Parallel_Blkcyclic> &px;
    const psi::Psi<double> &psi_ks;
    const std::vector<int> &nocc;
    const std::vector<int> &nvirt;
    int nk;
    int nbasis;
};

/**
 * @brief Sum the spin-resolved interstate AO densities for an auxiliary CIS pair.
 * @param[in] orb_ctx Validated orbitals and complete spin windows.
 * @param[in] ground True for a reference-to-excited transition.
 * @param[in] open_shell Whether the local amplitudes have alpha and beta blocks.
 * @param[in] bra Packed bra amplitudes; unused for the reference.
 * @param[in] ket Packed ket amplitudes, up block followed by down for UKS.
 * @param[in] spin_channel Closed-shell LR adaptation, or zero for UKS.
 * @return Owned spin-summed AO coefficients for the orbital connection.
 */
container::Tensor nac_density_ao(
    const NacvOrbitals &orb_ctx,
    bool ground,
    bool open_shell,
    const double *bra,
    const double *ket,
    int spin_channel);

/**
 * @brief Form D - D^T in the same distributed layout as the AO density.
 * @param[in] density Local column-major interstate density.
 * @param[in] ao Square AO matrix distribution.
 * @return Antisymmetric density for the moving-basis contraction.
 */
container::Tensor antisymmetric_ao_density(const container::Tensor &density, const Parallel_Blkcyclic &ao);
} // namespace LR

#endif
