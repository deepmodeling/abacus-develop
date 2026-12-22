#include "read_input.h"

namespace ModuleIO
{
void ReadInput::item_elec_stru()
{
    // The order of the helpers below determines the parameter order in the
    // generated documentation (docs/advanced/input_files/input-main.md), so it
    // must stay basis -> occ -> mix -> iter -> lcao. Preserve this ordering
    // when adding new parameters.
    item_elec_stru_basis();
    item_elec_stru_occ();
    item_elec_stru_mix();
    item_elec_stru_iter();
    item_elec_stru_lcao();
}
} // namespace ModuleIO
