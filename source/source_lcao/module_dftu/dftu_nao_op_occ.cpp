#include "dftu_nao_op.h"

#include "dftu_full_dc.h"
#include "dftu_nao_fs_r.h"
#include "dftu_nao_ijr.h"
#include "dftu_nao_pots.h"
#include "source_base/tool_quit.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_estate/occ_matrix.h"
#include "source_pw/module_pwdft/dftu_base.h"

#include <cassert>
#include <complex>
#include <vector>

namespace
{
/// Temporary stateless linear occupation mixing for LCAO onsite DFT+U only.
/// TODO: Replace this implementation once LCAO and PW occupation mixing are
/// unified using the charge mixing framework.
/// Mix the projected local buffer with the existing occupation block when
/// initialized is true; otherwise preserve the first unseeded projection.
/// Does not write occupation or own history. The caller commits the result
/// and then marks its atom/spin block initialized. File input seeds flags only.
void mix_onsite_occ_linear(
    const OccupationMatrix &occupation,
    const int atom,
    const int l,
    const int spin,
    const double beta,
    const bool initialized,
    std::vector<double> &output)
{
    const ModuleBase::matrix &previous = occupation.mat(atom, l, spin);
    const std::size_t size = previous.nr * previous.nc;
    if (output.size() != size)
    {
        ModuleBase::WARNING_QUIT("mix_onsite_occ_linear", "LCAO occupation mixing block size changed");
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
void hamilt::DFTU_onsite<hamilt::OperatorLCAO<TK, TR>>::contribute_hubbard_atoms(
    const Parallel_Orbitals &pv, const hamilt::HContainer<double> *dmr)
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
        AdjacentAtomInfo &adjs = this->adjs_all[atom_index++];
        const int spin_fold = (this->nspin == 4) ? 4 : 1;
        std::vector<double> occ(tlp1 * tlp1 * spin_fold, 0.0);

        if (!this->dftu->is_occmat_ready())
        {
            assert(dmr != nullptr);
            DFTU_LCAO::compute_occ_from_dmr(*this->ucell, iat0, this->nspin, adjs, pv, this->nlm_tot, *dmr, occ);
            if (this->occ_linear_initialized_ != nullptr)
            {
                const int occupation_spins = this->nspin == 2 ? 2 : 1;
                const int block = iat0 * occupation_spins + this->current_spin;
                unsigned char &initialized = this->occ_linear_initialized_->at(block);
                const bool has_previous = initialized != 0;
                mix_onsite_occ_linear(
                    this->dftu->occmat(), iat0, target_L, this->current_spin, this->occ_linear_beta_, has_previous,
                    occ);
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
            DFTU_LCAO::load_occ_from_file(*this->dftu, iat0, target_L, this->nspin, this->current_spin, occ);
        }

        const double u_value = this->dftu->get_u_current(T0);
        double u_energy = this->dftu->get_energy();
        const std::vector<TR> pot_onsite = this->onsite_potential(occ, tlp1, u_value, u_energy);
        this->dftu->set_energy(u_energy);
        DFTU_LCAO::accumulate_hr_for_iat0<TR>(*this->ucell, this->hR, this->nlm_tot, iat0, adjs, pv, pot_onsite);
    }
}

template <typename TK, typename TR>
std::vector<TR> hamilt::DFTU_onsite<hamilt::OperatorLCAO<TK, TR>>::onsite_potential(
    const std::vector<double>& occ, int tlp1, double u_value, double& u_energy) const
{
    std::vector<double> pot_onsite_tmp(occ.size());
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

    std::vector<TR> pot_onsite(occ.size());
    DFTU_LCAO::transfer_pot_onsite(pot_onsite_tmp, pot_onsite);
    return pot_onsite;
}

template <typename TK, typename TR>
void hamilt::DFTU_onsite<hamilt::OperatorLCAO<TK, TR>>::add_stored_potential(
    hamilt::HContainer<TR>& hr, int spin) const
{
    // Match contributeHR's empty-state case. For a stale SCF occupation the
    // stored matrix is still the one used to assemble the last Hamiltonian.
    if ((this->dm_ == nullptr || !this->dm_->is_dmr_ready()) && !this->dftu->is_occmat_ready())
    {
        return;
    }
    const Parallel_Orbitals& pv = *hr.get_paraV();
    int atom_index = 0;
    for (int iat0 = 0; iat0 < this->ucell->nat; ++iat0)
    {
        const int T0 = this->ucell->iat2it[iat0];
        if (!this->dftu->has_l_channel(T0))
        {
            continue;
        }
        const int target_L = this->dftu->get_l_channel(T0);
        const int tlp1 = 2 * target_L + 1;
        const AdjacentAtomInfo& adjs = this->adjs_all[atom_index++];
        const int spin_fold = this->nspin == 4 ? 4 : 1;
        std::vector<double> occ(tlp1 * tlp1 * spin_fold);
        DFTU_LCAO::load_occ_from_file(*this->dftu, iat0, target_L, this->nspin, spin, occ);
        const double u_value = this->dftu->get_u_current(T0);
        double unused_energy = 0.0;
        const std::vector<TR> pot_onsite = this->onsite_potential(occ, tlp1, u_value, unused_energy);
        DFTU_LCAO::accumulate_hr_for_iat0(*this->ucell, &hr, this->nlm_tot, iat0, adjs, pv, pot_onsite);
    }
}

template void hamilt::DFTU_onsite<hamilt::OperatorLCAO<double, double>>::add_stored_potential(
    hamilt::HContainer<double>&, int) const;
template void hamilt::DFTU_onsite<hamilt::OperatorLCAO<std::complex<double>, double>>::add_stored_potential(
    hamilt::HContainer<double>&, int) const;
template void hamilt::DFTU_onsite<hamilt::OperatorLCAO<std::complex<double>, std::complex<double>>>::add_stored_potential(
    hamilt::HContainer<std::complex<double>>&, int) const;

template void hamilt::DFTU_onsite<hamilt::OperatorLCAO<double, double>>::contribute_hubbard_atoms(
    const Parallel_Orbitals &, const hamilt::HContainer<double> *);
template void hamilt::DFTU_onsite<hamilt::OperatorLCAO<std::complex<double>, double>>::contribute_hubbard_atoms(
    const Parallel_Orbitals &, const hamilt::HContainer<double> *);
template void
hamilt::DFTU_onsite<hamilt::OperatorLCAO<std::complex<double>, std::complex<double>>>::contribute_hubbard_atoms(
    const Parallel_Orbitals &, const hamilt::HContainer<double> *);
