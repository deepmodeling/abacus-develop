#include "source_estate/occ_mixer.h"
#include "source_base/parallel_common.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"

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

void OccMatMixer::allocate_mixing_history(Base_Mixing::Mixing* mixing, Base_Mixing::Mixing_Data& history)
{
    ModuleBase::TITLE("OccMatMixer", "allocate_mixing_history");
    ModuleBase::timer::start("OccMatMixer", "allocate_mixing_history");
    if (!this->uom_.empty())
    {
        // The flat buffer already includes every spin channel (including nspin=2).
        mixing->init_mixing_data(history, this->flat_size(), sizeof(double));
        history.reset();
    }
    ModuleBase::timer::end("OccMatMixer", "allocate_mixing_history");
}

void OccMatMixer::mix(Base_Mixing::Mixing* mixing, Base_Mixing::Mixing_Data& history)
{
    ModuleBase::TITLE("OccMatMixer", "mix");
    ModuleBase::timer::start("OccMatMixer", "mix");
    mixing->push_data(history, this->uom_save_.data(), this->uom_.data(), nullptr, false);
    mixing->mix_data(history, this->uom_.data());
    ModuleBase::timer::end("OccMatMixer", "mix");
#ifdef __MPI
    // Synchronize mixed occupations across ranks, as in the DMR mixing kernel.
    Parallel_Common::bcast_double(this->uom_.data(), this->flat_size());
#endif
}

void OccMatMixer::write_back(OccupationMatrix& occmat)
{
    occmat.read_from_flat(*this->cell_, *this->l_channel_,
                          *this->index_, this->uom_);
}

namespace occupation_mixing
{
bool should_project(const int iter, const int istep, const int init_occ_mat)
{
    return init_occ_mat != 2 && !(iter == 1 && istep == 0);
}

void prepare(const int iter, const int istep, const int init_occ_mat, const UnitCell& cell,
             const std::vector<int>& l_channel, OccupationMatrix& occmat,
             OccMatMixer* mixer, Base_Mixing::Mixing* mixing,
             Base_Mixing::Mixing_Data& history)
{
    if (iter == 1 && mixer != nullptr)
    {
        mixer->allocate_mixing_history(mixing, history);
    }
    if (should_project(iter, istep, init_occ_mat))
    {
        occmat.copy_to_save(cell, l_channel);
        if (mixer != nullptr)
        {
            mixer->begin_iter(occmat);
        }
    }
}
} // namespace occupation_mixing
