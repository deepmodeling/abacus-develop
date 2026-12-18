#include "dftu_nao_op.h"

#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_base/tool_quit.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_lcao/module_operator_lcao/operator_lcao.h"
#include "source_pw/module_pwdft/dftu_base.h"
#include "source_base/parallel_reduce.h"
#include "source_cell/klist.h"
#include "source_cell/module_symmetry/symmetry.h"

#include <array>
#include <cassert>

#include "dftu_nao_adj.h"
#include "dftu_nao_fs_r.h"
#include "dftu_nao_ijr.h"
#include "dftu_nao_pots.h"
#include "dftu_full_dc.h"
#include <stdexcept>

namespace
{
/// Temporary stateless linear occupation mixing for LCAO onsite DFT+U only.
/// TODO: Replace this implementation once LCAO and PW occupation mixing are
/// unified using the charge mixing framework.
/// Mix the projected local buffer with the existing occupation block when
/// initialized is true; otherwise preserve the first unseeded projection.
/// Does not write occupation or own history. The caller commits the result
/// and then marks its atom/spin block initialized. File input seeds flags only.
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
        ModuleBase::WARNING_QUIT("mix_onsite_occ_linear",
                                 "LCAO occupation mixing block size changed");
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

} // namespace

template <typename TK, typename TR>
hamilt::DFTU_onsite<hamilt::OperatorLCAO<TK, TR>>::DFTU_onsite(HS_Matrix_K<TK>* hsk_in,
                                                 const std::vector<ModuleBase::Vector3<double>>& kvec_d_in,
                                                 hamilt::HContainer<TR>* hR_in,
                                                 const UnitCell& ucell_in,
                                                 const Grid_Driver* GridD_in,
                                                 const TwoCenterIntegrator* intor,
                                                 const std::vector<double>& orb_cutoff,
                                                 Plus_U_Base* p_dftu,
                                                 const int nspin_in,
                                                 const double onsite_radius,
                                                 const module_dm::DensityMatrix<TK, double>* dm_in)
    : DFTU_onsite(hsk_in, kvec_d_in, hR_in, ucell_in, GridD_in, intor,
                  orb_cutoff, p_dftu, nspin_in, onsite_radius, dm_in, "fll", 1.0)
{
}

template <typename TK, typename TR>
hamilt::DFTU_onsite<hamilt::OperatorLCAO<TK, TR>>::DFTU_onsite(
    HS_Matrix_K<TK>* hsk_in,
    const std::vector<ModuleBase::Vector3<double>>& kvec_d_in,
    hamilt::HContainer<TR>* hR_in,
    const UnitCell& ucell_in,
    const Grid_Driver* GridD_in,
    const TwoCenterIntegrator* intor,
    const std::vector<double>& orb_cutoff,
    Plus_U_Base* p_dftu,
    const int nspin_in,
    const double onsite_radius,
    const module_dm::DensityMatrix<TK, double>* dm_in,
    const std::string& dc,
    const double alpha)
    : hamilt::OperatorLCAO<TK, TR>(hsk_in, kvec_d_in, hR_in),
      dc_(dc),
      alpha_(alpha),
      ucell(&ucell_in),
      dftu(p_dftu),
      dm_(dm_in),
      intor_(intor),
      orb_cutoff_(orb_cutoff),
      nspin(nspin_in)
{
    ModuleBase::timer::start("DFTU_onsite", "DFTU_onsite");
    this->cal_type = calculation_type::lcao_dftu;

    if (dc_ != "fll" && dc_ != "amf" && dc_ != "mixed")
    {
        throw std::invalid_argument("Unknown Full DFT+U double counting");
    }
    if (dc_ != "fll" && (nspin != 1 && nspin != 2))
    {
        throw std::invalid_argument("Full AMF/mixed requires collinear spin");
    }

    assert(this->ucell != nullptr);
    assert(this->dm_ != nullptr);

    // structure snapshot: both members depend only on the atomic structure
    // and are computed once here; the operator is rebuilt every ionic step.
    // Kept in the constructor body (not the initializer list) so failures
    // inside these calls are easy to debug.
    this->adjs_all = DFTU_LCAO::build_adjacent_atoms(
        this->ucell, this->dftu, GridD_in, this->orb_cutoff_, onsite_radius);
    const Parallel_Orbitals* pv = this->hR->get_atom_pair(0).get_paraV();
    this->nlm_tot = DFTU_LCAO::cal_nlm_all(*this->ucell, *this->dftu, *this->intor_, this->adjs_all, *pv);

    ModuleBase::timer::end("DFTU_onsite", "DFTU_onsite");
}

template <typename TK, typename TR>
bool hamilt::DFTU_onsite<hamilt::OperatorLCAO<TK, TR>>::should_restore_symmetric_dmr() const
{
    return !this->dftu->is_occmat_ready() && this->kv_ != nullptr
           && ModuleSymmetry::Symmetry::symm_flag == 1 && !this->kv_->kstars.empty();
}

template <typename TK, typename TR>
void hamilt::DFTU_onsite<hamilt::OperatorLCAO<TK, TR>>::ensure_symmetry_rotation(
    const Parallel_Orbitals& pv)
{
    if (this->symrot_built_)
    {
        return;
    }

    const std::array<int, 3> period{this->kv_->nmp[0], this->kv_->nmp[1], this->kv_->nmp[2]};
    const std::vector<ModuleSymmetry::TC> bvk_cells
        = ModuleSymmetry::Symmetry_rotation_k::get_bvk_cells(period);
    this->symrot_.find_irred_sector(this->ucell->symm,
                                    this->ucell->atoms,
                                    this->ucell->nat,
                                    this->ucell->ntype,
                                    this->ucell->iat2it,
                                    this->ucell->iat2ia,
                                    bvk_cells,
                                    period,
                                    this->ucell->lat);
    this->symrot_.cal_Ms(*this->kv_,
                         this->ucell->symm,
                         this->ucell->atoms,
                         this->ucell->latvec,
                         this->ucell->lmax,
                         this->ucell->nat,
                         this->ucell->iat2it,
                         this->ucell->iat2ia,
                         pv.para_2d(),
                         this->nspin);
    this->symrot_built_ = true;
}

template <typename TK, typename TR>
std::vector<ModuleBase::Vector3<double>>
hamilt::DFTU_onsite<hamilt::OperatorLCAO<TK, TR>>::build_full_bz_kvectors(const int nspin0) const
{
    // restore_dm() returns the stars owned by this k-point pool. Build the
    // matching k-vector sequence using the same local-to-global IBZ mapping.
    const int nk_local = this->kv_->get_nks() / nspin0;
    const int nks_ibz_global = static_cast<int>(this->kv_->kstars.size());
    std::vector<ModuleBase::Vector3<double>> kvec_d_full;
    for (int ik_local = 0; ik_local < nk_local; ++ik_local)
    {
        const int ik_ibz = this->kv_->ik2iktot[ik_local] % nks_ibz_global;
        for (const std::pair<const int, ModuleBase::Vector3<double>>& isym_kvd
             : this->kv_->kstars[ik_ibz])
        {
            kvec_d_full.push_back(isym_kvd.second);
        }
    }
    return kvec_d_full;
}

template <typename TK, typename TR>
void hamilt::DFTU_onsite<hamilt::OperatorLCAO<TK, TR>>::contribute_from_symmetric_dmr(
    const Parallel_Orbitals& pv)
{
    this->ensure_symmetry_rotation(pv);

    const int nspin0 = (this->nspin == 2) ? 2 : 1;
    const std::vector<ModuleBase::Vector3<double>> kvec_d_full
        = this->build_full_bz_kvectors(nspin0);
    const int nks_full = static_cast<int>(kvec_d_full.size());
    module_dm::DensityMatrix<TK, double> dmr_sym(&pv, nspin0, kvec_d_full, nks_full);
    dmr_sym.init_dmr(*this->dm_->get_dmr_ptr(1));
    dmr_sym.get_dmk_vec()
        = this->symrot_.restore_dm(*this->kv_, this->dm_->get_dmk_vec(), pv.para_2d());
    dmr_sym.cal_dmr(-1);

    const hamilt::HContainer<double>* dmr = dmr_sym.get_dmr_ptr(this->current_spin + 1);
    this->contribute_hubbard_atoms(pv, dmr);
}

template <typename TK, typename TR>
void hamilt::DFTU_onsite<hamilt::OperatorLCAO<TK, TR>>::contribute_hubbard_atoms(
    const Parallel_Orbitals& pv,
    const hamilt::HContainer<double>* dmr)
{
    int atom_index = 0;
    for (int iat0 = 0; iat0 < this->ucell->nat; iat0++)
    {
        int T0 = 0;
        int I0 = 0;
        this->ucell->iat2iait(iat0, &I0, &T0);
        if (!this->dftu->has_l_channel(T0))
        {
            continue;
        }

        const int target_L = this->dftu->get_l_channel(T0);
        const int tlp1 = 2 * target_L + 1;
        AdjacentAtomInfo& adjs = this->adjs_all[atom_index++];
        const int spin_fold = (this->nspin == 4) ? 4 : 1;
        std::vector<double> occ(tlp1 * tlp1 * spin_fold, 0.0);

        if (!this->dftu->is_occmat_ready())
        {
            assert(dmr != nullptr);
            DFTU_LCAO::compute_occ_from_dmr(*this->ucell,
                                             iat0,
                                             this->nspin,
                                             adjs,
                                             pv,
                                             this->nlm_tot,
                                             *dmr,
                                             occ);
            if (this->occ_linear_initialized_ != nullptr)
            {
                const int occupation_spins = this->nspin == 2 ? 2 : 1;
                const int block = iat0 * occupation_spins + this->current_spin;
                unsigned char& initialized = this->occ_linear_initialized_->at(block);
                const bool has_previous = initialized != 0;
                mix_onsite_occ_linear(this->dftu->occmat(), iat0, target_L,
                                                this->current_spin, this->occ_linear_beta_, has_previous, occ);
                this->dftu->occmat().set_flat(iat0, target_L, this->current_spin, occ);
                initialized = 1;
            }
            else
            {
                this->dftu->occmat().set_flat(iat0, target_L, this->current_spin, occ);
            }
        }
        else
        {
            DFTU_LCAO::load_occ_from_file(
                *this->dftu, iat0, target_L, this->nspin, this->current_spin, occ);
        }

        const double u_value = this->dftu->get_u_current(T0);
        std::vector<double> pot_onsite_tmp(occ.size());
        double u_energy = this->dftu->get_energy();
        if (dc_ == "fll")
        {
            DFTU_LCAO::cal_pot_onsite(occ, tlp1, u_value, pot_onsite_tmp.data(), u_energy);
        }
        else
        {
            const double weight = (dc_ == "amf") ? 0.0 : alpha_;
            std::vector<double> potential;
            double band_correction = 0.0;
            DFTU_LCAO::evaluate_full_dc(occ, tlp1, u_value, weight, potential, band_correction);
            // Match the existing Full projector contraction's transposed layout.
            for (int m = 0; m < tlp1; ++m)
            {
                for (int n = 0; n < tlp1; ++n)
                {
                    pot_onsite_tmp[m * tlp1 + n] = potential[n * tlp1 + m];
                }
            }
            u_energy += band_correction;
        }
        this->dftu->set_energy(u_energy);

        std::vector<TR> pot_onsite(occ.size());
        DFTU_LCAO::transfer_pot_onsite(pot_onsite_tmp, pot_onsite);
        DFTU_LCAO::accumulate_hr_for_iat0<TR>(
            *this->ucell, this->hR, this->nlm_tot, iat0, adjs, pv, pot_onsite);
    }
}

template <typename TK, typename TR>
void hamilt::DFTU_onsite<hamilt::OperatorLCAO<TK, TR>>::finish_spin_step()
{
    if (this->nspin == 1)
    {
        this->dftu->set_double_energy();
    }
    if (this->current_spin == this->nspin - 1 || this->nspin == 4)
    {
        if (this->dftu->get_init_occ_mat() != 2)
        {
            this->dftu->set_occmat_stale();
        }
    }
    if (this->nspin == 2)
    {
        this->current_spin = 1 - this->current_spin;
    }
}

// contributeHR()
/**
 * @brief Contribute DFT+U Hamiltonian to real-space HR matrix
 * 
 * @details This function handles different scenarios based on:
 * 1. Whether occ_mat (occupation matrix) is read from file (is_occmat_ready)
 * 2. Spin configuration (nspin=1, 2, or 4)
 * 3. SCF iteration stage (first vs subsequent iterations)
 * 
 * Case 1: Occ_mat NOT ready (!is_occmat_ready)
 *   - First electronic iteration: calculates occupation matrix from density matrix (DMR)
 *     * Fetches the real-space DMR via dm_->get_dmr_ptr()
 *     * Accumulates contributions from all atom pairs via DFTU_LCAO::cal_occ_ijr()
 *     * Performs MPI reduction to sum occ across processes
 *     * Stores result via set_occ_mat_flat() for use in pot_onsite calculation
 *     * For nspin=1: occ is scaled by 0.5 (since only one spin channel computed)
 *   - Subsequent iterations: occ_mat is computed fresh each iteration from updated DMR
 * 
 * Case 2: Occ_mat IS ready (is_occmat_ready, i.e., read from occ_mat.txt file)
 *   - First electronic iteration: uses pre-read occ_mat directly without DMR calculation
 *     * Skips DMR-based occ calculation entirely
 *     * Reads occ_mat from stored data via get_occ_mat()
 *     * Different indexing for nspin=4 vs nspin=1/2 (see below)
 *   - After first iteration: set_occmat_stale() is called to force recomputation
 * 
 * Spin configurations:
 *   nspin=1 (non-spin-polarized):
 *     - Single spin channel, occ computed once
 *     - Energy correction doubled at end (set_double_energy)
 *     - current_spin always 0
 *   
 *   nspin=2 (collinear spin-polarized):
 *     - Two separate spin channels (spin-up: 0, spin-down: 1)
 *     - current_spin toggles between 0 and 1 across iterations
 *     - set_occmat_stale() called when current_spin == 1 (last spin)
 *     - HR accumulated separately for each spin
 *   
 *   nspin=4 (non-collinear/SOC):
 *     - Single 4x4 Pauli matrix representation per atom
 *     - occ has 4*(2l+1)^2 elements (spin_fold=4)
 *     - get_occ_mat uses spin=0, ipol indices for Pauli blocks
 *     - set_occmat_stale() always called (current_spin check always true)
 *     - No current_spin toggling (all spins handled simultaneously)
 * 
 * @warning THREAD SAFETY: DFTU_LCAO::cal_hr_ijr() updates shared HR matrix entries.
 *          Different iat0 may contribute to same HR(iat1, iat2, R), requiring
 *          critical section protection for multithreaded correctness.
 *          TODO: Consider refactoring to atom_row_list pattern (see nonlocal.cpp)
 *          for better parallel performance instead of critical section.
 */
template <typename TK, typename TR>
void hamilt::DFTU_onsite<hamilt::OperatorLCAO<TK, TR>>::contributeHR()
{
    ModuleBase::TITLE("DFTU_onsite", "contributeHR");
    // Early exit: DMR not available (first SCF iteration before the first
    // diagonalization) AND occ_mat not yet initialized
    const bool dmr_null = (this->dm_ == nullptr || !this->dm_->is_dmr_ready());
    const bool occ_mat_not_init = !this->dftu->is_occmat_ready();

    if (dmr_null && occ_mat_not_init)
    {
        return;
    }
    if (this->current_spin == 0)
    {
        this->dftu->set_energy(0.0);
    }
    ModuleBase::timer::start("DFTU_onsite", "contributeHR");

    const Parallel_Orbitals* pv = this->hR->get_atom_pair(0).get_paraV();
    // nlm_tot is precomputed in the constructor (structure snapshot)

    if (this->should_restore_symmetric_dmr())
    {
        this->contribute_from_symmetric_dmr(*pv);
    }
    else
    {
        const hamilt::HContainer<double>* dmr = nullptr;
        if (!this->dftu->is_occmat_ready())
        {
            dmr = this->dm_->get_dmr_ptr(this->current_spin + 1);
        }
        this->contribute_hubbard_atoms(*pv, dmr);
    }

    this->finish_spin_step();
    ModuleBase::timer::end("DFTU_onsite", "contributeHR");
}

template class hamilt::DFTU_onsite<hamilt::OperatorLCAO<double, double>>;
template class hamilt::DFTU_onsite<hamilt::OperatorLCAO<std::complex<double>, double>>;
template class hamilt::DFTU_onsite<hamilt::OperatorLCAO<std::complex<double>, std::complex<double>>>;
