#ifndef DFPT_SYMM_H
#define DFPT_SYMM_H

#include "source_base/complexmatrix.h"
#include "source_base/matrix3.h"
#include "source_base/vector3.h"

#include <complex>
#include <map>
#include <vector>

namespace ModuleDFPT
{

/// Whether GS representatives omit time-reversal partners. Symmetry 0
/// retains no k-star table, so compare its original MP and stored counts.
/// For symmetry 1, KListIO records appended TR operations after nrotk.
bool has_gamma_tr_reduction(
    int symmetry_mode,
    int spatial_operation_count,
    int full_mesh_count,
    int representative_count,
    const std::vector<std::map<int, ModuleBase::Vector3<double>>> &k_stars);

/**
 * @brief Little group of a wave vector including time reversal (B1).
 *
 * Returns the indices of the space-group operations whose rotation maps
 * q onto +q or -q modulo a reciprocal-lattice vector:
 * R q = s q + G, s = +-1: the union of the unitary little co-group
 * (s = +1, QE's nsymq) and the antiunitary-eligible set (s = -1, the
 * rotations that preserve q when composed with time reversal; the
 * response at -q is the conjugate response at q). For a
 * time-reversal-invariant q the two branches coincide; for a generic q
 * the antiunitary branch still contributes inversion (theta*i fixes
 * every q), so the result always contains the identity and inversion.
 * Callers needing only the unitary co-group (the symdvscf rotation
 * average) must re-filter on the s = +1 branch.
 *
 * The reciprocal test is the dot-product integrality
 * (R q - s q) . a_i / 2pi in Z for every direct primitive vector a_i
 * (rows of latvec). This form is immune to the all-same-parity
 * subtlety of non-primitive lattices that a cartesian-integrality
 * check misses: at the fcc L point the cartesian difference
 * (1, 0, -1)*2pi/a is integral but not a reciprocal-lattice vector,
 * which would wrongly admit C2y into the little group.
 *
 * Membership is convention-immune: an operation and its inverse either
 * both fix q mod G or both do not, so the forward/backward gmatrix
 * conventions give the same index set.
 */
std::vector<int> little_group_of_q(
    const ModuleBase::Matrix3 &latvec,
    const ModuleBase::Matrix3 *gmatrix,
    int nops,
    const ModuleBase::Vector3<double> &q_cart);

/// One (k, k+q) response pair representative with its orbit weight.
struct KQPair
{
    ModuleBase::Vector3<double> k_frac;  ///< representative mesh k, wrapped to [0,1)
    ModuleBase::Vector3<double> kq_frac; ///< k + q, wrapped to [0,1)
    int orbit_size;                      ///< number of mesh points this pair represents
};

/**
 * @brief Representatives of the (k, k+q) response pairs over a full mesh (B1).
 *
 * Reduces the full k mesh to orbit representatives of the UNITARY little
 * co-group of q (the s = +1 branch: QE's nsymq), and returns one pair
 * (k, k + q) per orbit with the orbit size as weight. The plain weighted
 * sum over these representatives is the input the G_q projection of the
 * later symmetrization step closes on (P(A) = F requires the list to be
 * reduced with respect to the same group the projector runs over).
 *
 * The orbits are generated in cartesian k space through the rotation
 * images R = latvec^-1 G latvec, which makes the orbit PARTITION immune
 * to the forward/backward gmatrix conventions ({R} and {R^T} generate
 * the same orbits because the cartesian images are orthogonal); the
 * Gamma case reproduces the standard k-mesh IBZ reduction as the
 * convention anchor.
 *
 * Inert infrastructure: nothing consumes it yet.
 */
std::vector<KQPair> kq_pair_reps(
    const ModuleBase::Matrix3 &latvec,
    const ModuleBase::Matrix3 *gmatrix,
    int nops,
    const ModuleBase::Vector3<double> &q_frac,
    const std::vector<ModuleBase::Vector3<double>> &mesh_frac);

/// One operation's forward action on the displacement-mode orbit:
/// rot_cart rotates Cartesian COLUMN displacements, kg rotates Miller
/// ROWS, and gtrans_frac is the direct-fractional translation. The
/// rotation acting on the mode (a, d_hat) gives (image_atom(a),
/// R d_hat) resolved into the 3N mode basis.
struct ModeOpImage
{
    std::vector<int> image_atom;             ///< image_atom[iat] = image atom of atom iat
    ModuleBase::Matrix3 rot_cart;            ///< Cartesian column rotation (latvec^-1 gmatrix latvec)^T;
                                             ///< the (i_dir, j_dir) element is the mode-mixing weight
    ModuleBase::Matrix3 kg;                  ///< Miller-row rotation gmatrix^-T, not rot_cart^T
    ModuleBase::Vector3<double> gtrans_frac; ///< fractional translation
};

/**
 * @brief Build the mode-action table of the displacement orbit (B2 / NS-1).
 *
 * For every space-group operation (gmatrix, gtrans, atom image from
 * isym_rotiat), the displacement mode (iat, idir) maps to
 * (image_atom, R . e_idir) whose direction components resolve through
 * the Cartesian column rotation. The table is the upert equivalent of QE
 * for the 3N displacement basis.
 *
 * Explicit inputs (governance rule 1): the ops and atom maps come from
 * the symmetry module state; the lattice converts the fractional ops
 * to cartesian rotations.
 */
std::vector<ModeOpImage> build_mode_images(
    const ModuleBase::Matrix3 &latvec,
    const ModuleBase::Matrix3 *gmatrix,
    const ModuleBase::Vector3<double> *gtrans,
    const std::vector<std::vector<int>> &atom_images,
    int nops,
    int nat);

/**
 * @brief Joint projection of the displacement-mode response densities (B2 / NS-1).
 *
 * P(A)_{g(a),i} += R_g(i,j) T_g(A_{a,j}) / nops: every mode's G-space
 * response receives forward-rotated copies with consistent atom images,
 * Cartesian direction mixing and rhog_rotate_one phases (the
 * reciprocal-rep grid rotation with the gtrans gauge phase). The
 * projection runs inside the self-consistent cycle (QE psymdvscf
 * position): the mixed density each iteration sees the projected
 * vector, which is the group-theoretic identity P(A) = F for the
 * plain IBZ weighted sums (design doc section 3.1/3.5).
 *
 * modes_in / modes_out: per-mode G-space coefficient arrays sized like
 * the rho G-list; the grid-mapping parameters mirror rhog_rotate_one.
 */
void project_drho_modes(
    const std::vector<std::vector<std::complex<double>>> &modes_in,
    const std::vector<ModeOpImage> &ops,
    std::vector<std::vector<std::complex<double>>> &modes_out,
    int *ixyz2ipw,
    int nx,
    int ny,
    int nz,
    int fftnx,
    int fftny,
    int fftnz);

/** Complete the Gamma k-star sum of a Cartesian bilinear response.
 *
 * For the IBZ weighted matrix M, return average_g U_g M U_g^T, with
 * U_g the joint atom/Cartesian-direction action. Include the conjugate
 * partners at Gamma for the nonmagnetic time-reversal completion. This reconstructs
 * the missing star contributions after solving in the projected SCF
 * potential. It does not fix an incorrect potential or an unconverged
 * response. Wavefunctions are never averaged across band gauges.
 */
void reconstruct_gamma_matrix(const std::vector<ModeOpImage> &ops, ModuleBase::ComplexMatrix &matrix);

} // namespace ModuleDFPT
#endif // DFPT_SYMM_H
