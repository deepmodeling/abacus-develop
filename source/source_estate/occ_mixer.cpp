#include "source_estate/occ_mixer.h"

#include <algorithm>

void OccMatMixer::init(const UnitCell* cell,
                       const std::vector<int>* l_channel,
                       const std::vector<int>* flat_index,
                       const int nspin,
                       const int total_size)
{
    this->cell_ = cell;
    this->l_channel_ = l_channel;
    this->index_ = flat_index;
    this->nspin_ = nspin;
    this->uom_.resize(total_size, 0.0);
    this->uom_save_.resize(total_size, 0.0);
    this->initialized_.assign(total_size, 0);
}

void OccMatMixer::seed_save(const OccupationMatrix& occmat)
{
    occmat.write_to_flat(*this->cell_, *this->l_channel_,
                          *this->index_, this->uom_save_);
    std::fill(this->initialized_.begin(), this->initialized_.end(), 1);
}

void OccMatMixer::begin_iter(OccupationMatrix& occmat)
{
    occmat.write_save_to_flat(*this->cell_, *this->l_channel_,
                              *this->index_, this->uom_save_);
}

void OccMatMixer::collect(const OccupationMatrix& occmat)
{
    occmat.write_to_flat(*this->cell_, *this->l_channel_,
                         *this->index_, this->uom_);
    if (std::find(this->initialized_.begin(), this->initialized_.end(), 1) == this->initialized_.end())
    {
        this->uom_save_ = this->uom_;
    }
    std::fill(this->initialized_.begin(), this->initialized_.end(), 1);
}

void OccMatMixer::write_back(OccupationMatrix& occmat)
{
    occmat.read_from_flat(*this->cell_, *this->l_channel_,
                          *this->index_, this->uom_);
}

// Legacy LCAO dft_plus_u=2 only; retain the existing k/gamma nested-matrix kernel.
void OccMatMixer::mix_plain(OccupationMatrix& occmat, const double beta)
{
    elecstate::mix_occ_with_save(occmat.data(), occmat.data_save(),
                                 *this->cell_, *this->l_channel_,
                                 this->nspin_, beta);
}
