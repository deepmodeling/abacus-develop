#include "source_estate/occ_mixer.h"

void OccMatMixer::init(const UnitCell* cell,
                       const std::vector<int>* l_channel,
                       const std::vector<int>* flat_index,
                       const int total_size)
{
    this->cell_ = cell;
    this->l_channel_ = l_channel;
    this->index_ = flat_index;
    this->uom_.resize(total_size, 0.0);
    this->uom_save_.resize(total_size, 0.0);
    this->initialized_ = false;
}

void OccMatMixer::seed_save(const OccupationMatrix& occmat)
{
    occmat.write_to_flat(*this->cell_, *this->l_channel_,
                          *this->index_, this->uom_save_);
    this->initialized_ = true;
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
    if (!this->initialized_)
    {
        this->uom_save_ = this->uom_;
    }
    this->initialized_ = true;
}

void OccMatMixer::write_back(OccupationMatrix& occmat)
{
    occmat.read_from_flat(*this->cell_, *this->l_channel_,
                          *this->index_, this->uom_);
}
