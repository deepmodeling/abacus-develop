#include "read_input.h"

namespace ModuleIO
{
void ReadInput::item_md()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    // 9. Molecular dynamics
    item_md_core();
    item_md_cell();
    item_md_ext();
}
} // namespace ModuleIO
