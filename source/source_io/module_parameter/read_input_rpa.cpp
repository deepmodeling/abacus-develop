#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/tool_quit.h"

namespace ModuleIO
{

void ReadInput::item_rpa()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("rpa_ccp_rmesh_times");
        item.annotation = "how many times larger the radial mesh required for "
                          "calculating Columb potential is to that "
                          "of atomic orbitals";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "How many times larger the radial mesh required is to that of atomic orbitals in the postprocess calculation of the bare Coulomb matrix for RPA, GW, etc.";
        item.default_value = "10";
        item.unit = "";
        read_sync_double(input.rpa_ccp_rmesh_times);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.rpa_ccp_rmesh_times < 1)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "rpa_ccp_rmesh_times must >= 1");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("rpa_cut_coulomb");
        item.annotation = "post-SCF truncated Coulomb kernel for RPA/GW export";
        item.category = "Exact Exchange (LCAO)";
        item.type = "String";
        item.description = "Post-SCF cut-Coulomb kernel: hard preserves Spencer truncation; log_erfc uses erfc(log(r/Rc)/log(rpa_cut_width))/2r. Applies to Fock components in compressed and uncompressed cut exports; Erfc components retain their existing kernel. Non-default kernel/radius requests require a Fock component. Full Coulomb is unchanged. Forces and stresses for log_erfc are not validated.";
        item.default_value = "hard";
        item.unit = "";
        read_sync_string(input.rpa_cut_coulomb);
        item.domain.set_choices({"hard", "log_erfc"});
        this->add_item(item);
    }
    {
        Input_Item item("rpa_cut_radius");
        item.annotation = "radius convention for post-SCF cut Coulomb";
        item.category = "Exact Exchange (LCAO)";
        item.type = "String";
        item.description = "legacy preserves the existing cutoff radius. inscribed uses half the shortest nonzero BvK superlattice vector, including the lattice scale in Bohr. Applies only to Fock components; inscribed is rejected if the RPA Coulomb configuration has no Fock component. Independent of rpa_cut_coulomb; intended for controlled radius-versus-smoothing comparisons.";
        item.default_value = "legacy";
        item.unit = "";
        read_sync_string(input.rpa_cut_radius);
        item.domain.set_choices({"legacy", "inscribed"});
        this->add_item(item);
    }
    {
        Input_Item item("rpa_cut_width");
        item.annotation = "multiplicative width of the log-erfc cutoff";
        item.category = "Exact Exchange (LCAO)";
        item.type = "Real";
        item.description = "Width factor for log_erfc. Must be finite and greater than 1 and at most 1.25. The default matches the logged Si FHI-aims width; it is not a universal FHI-aims constant. The finite radial integration range must resolve the smooth tail.";
        item.default_value = "1.091868692359";
        item.unit = "";
        read_sync_double(input.rpa_cut_width);
        item.domain.set_rule("value>1 and value<=1.25");
        this->add_item(item);
    }
}
} // namespace ModuleIO
