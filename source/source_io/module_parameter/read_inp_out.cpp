#include "read_input.h"

namespace ModuleIO
{
void ReadInput::item_output()
{
    // The order of the helpers below determines the parameter order in the
    // generated documentation (docs/advanced/input_files/input-main.md), so it
    // must stay basic -> wfc -> band -> mat_hs -> mat_core -> misc. Preserve
    // this ordering when adding new parameters.
    item_output_basic();
    item_output_wfc();
    item_output_band();
    item_output_mat_hs();
    item_output_mat_core();
    item_output_misc();
}
} // namespace ModuleIO
