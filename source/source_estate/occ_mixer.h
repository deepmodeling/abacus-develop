#ifndef OCC_MIXER_H
#define OCC_MIXER_H

#include "source_estate/occ_matrix.h"
#include "source_base/module_mixing/mixing.h"

#include <vector>

class UnitCell;

/**
 * @brief Mixing of the DFT+U on-site occupation matrix.
 *
 * Owns the flattened occupation-matrix buffers used by the charge-mixing
 * machinery (PW path). LCAO occupation mixing stays in the LCAO module.
 *
 * The flat layout reuses the uterm_mat_index offset table: for nspin=2
 * the buffer is split into [all_up | all_dn] halves; for nspin=1/4 a single
 * block per atom is used. Serialization to/from the nested OccupationMatrix
 * is delegated to OccupationMatrix::{write_to_flat, read_from_flat,
 * write_save_to_flat}.
 *
 * An OccMatMixer instance exists only when mixing is enabled, so its
 * presence doubles as the "mixing on" flag (no mutable workflow switch).
 *
 * Charge_Mixing owns and resets the auxiliary mixing history.
 * This class borrows that history and its charge-mixing coefficients to
 * allocate and mix the flat buffers; it owns no independent mixing history.
 */
class OccMatMixer
{
  public:
    OccMatMixer() = default;
    ~OccMatMixer() = default;

    /**
     * @brief Allocate the flat buffers and bind the layout table.
     * @param cell          unit cell (borrowed, must outlive this object)
     * @param l_channel  per-type correlated-l table (borrowed)
     * @param flat_index    per-atom offset table, i.e. uterm_mat_index (borrowed)
     * @param total_size    total flat-buffer size (== uterm_mat.size())
     */
    void init(const UnitCell* cell,
              const std::vector<int>* l_channel,
              const std::vector<int>* flat_index,
              int total_size);

    /**
     * @brief Seed uom_save from the live occupation matrix loaded from file.
     *
     * Used when init_occ_mat != 0 (restart from dm_onsite_ini.txt) so that
     * the first mixing step has a meaningful "previous" matrix.
     */
    void seed_save(const OccupationMatrix& occmat);

    /**
     * @brief Begin an SCF iteration: flatten the saved occ into uom_save_.
     *
     * The caller must already have snapshotted occ into occ_save via
     * OccupationMatrix::copy_to_save; this only flattens that snapshot into
     * uom_save_ for the mixing history.
     */
    void begin_iter(OccupationMatrix& occmat);

    /**
     * @brief Flatten the freshly-computed occupation matrix into uom_.
     */
    void collect(const OccupationMatrix& occmat);

    /// Allocate the charge-owned occupation history after charge initialization.
    void allocate_mixing_history(Base_Mixing::Mixing* mixing, Base_Mixing::Mixing_Data& history);

    /// Mix the flat buffers after the caller checks for fresh charge coefficients.
    void mix(Base_Mixing::Mixing* mixing, Base_Mixing::Mixing_Data& history);

    /**
     * @brief Write the (already mixed) uom_ buffer back into the occupation
     *        matrix after mix().
     */
    void write_back(OccupationMatrix& occmat);

    /// Total flat-buffer size.
    int flat_size() const { return static_cast<int>(uom_.size()); }

    /// Mutable access to the new / mixed flat buffer (used by mix()).
    std::vector<double>& uom() { return uom_; }
    /// Mutable access to the previous flat buffer (used by mix()).
    std::vector<double>& uom_save() { return uom_save_; }

  private:
    bool initialized_ = false; ///< A complete projection or file seed is available.
    std::vector<double> uom_;      ///< new / mixed flat occupation matrix
    std::vector<double> uom_save_; ///< previous flat occupation matrix
    const std::vector<int>* index_ = nullptr;        ///< borrowed uterm_mat_index
    const UnitCell* cell_ = nullptr;                 ///< borrowed unit cell
    const std::vector<int>* l_channel_ = nullptr; ///< borrowed l_channel table
};

namespace occupation_mixing
{
/// Borrow occupation state; the optional mixer exists only when mixing is enabled.
struct State
{
    int init_occ_mat;
    const std::vector<int> &l_channel;
    OccupationMatrix &occmat;
    OccMatMixer *mixer;
};

/// The initial SCF step has no projected matrix; mode 2 keeps the file matrix fixed.
bool should_project(int iter, int istep, int init_occ_mat);

/// Bind charge-owned history and snapshot only when a new projection will follow.
void prepare(int iter, int istep, int init_occ_mat, const UnitCell& cell,
             const std::vector<int>& l_channel, OccupationMatrix& occmat,
             OccMatMixer* mixer, Base_Mixing::Mixing* mixing,
             Base_Mixing::Mixing_Data& history);
} // namespace occupation_mixing

#endif
