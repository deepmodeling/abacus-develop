#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/tool_quit.h"

namespace ModuleIO
{

void ReadInput::item_deepks_bessel()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("bessel_descriptor_lmax");
        item.annotation = "lmax used in generating spherical bessel functions";
        item.category = "DeePKS";
        item.type = "Integer";
        item.description = "the maximum angular momentum of the Bessel functions generated as the projectors in DeePKS - NOte: To generate such projectors, set calculation type to gen_bessel in ABACUS. See also calculation.";
        item.default_value = "2";
        item.unit = "";
        item.set_availability("calculation==gen_bessel");
        read_sync_int(input.bessel_descriptor_lmax);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_descriptor_ecut");
        item.annotation = "energy cutoff for spherical bessel functions(Ry)";
        item.category = "DeePKS";
        item.type = "String";
        item.description = "energy cutoff of Bessel functions";
        item.default_value = "same as ecutwfc";
        item.unit = "Ry";
        item.set_availability("calculation==gen_bessel");
        read_sync_string(input.bessel_descriptor_ecut);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.bessel_descriptor_ecut == "default")
            {
                para.input.bessel_descriptor_ecut = std::to_string(para.input.ecutwfc);
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (std::stod(para.input.bessel_descriptor_ecut) < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "bessel_descriptor_ecut must >= 0");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("bessel_descriptor_tolerence");
        item.annotation = "tolerence for spherical bessel root";
        item.category = "DeePKS";
        item.type = "Real";
        item.description = "tolerance for searching the zeros of Bessel functions";
        item.default_value = "1.0e-12";
        item.unit = "";
        item.set_availability("calculation==gen_bessel");
        read_sync_double(input.bessel_descriptor_tolerence);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_descriptor_rcut");
        item.domain.set_rule("value>=0");
        item.annotation = "radial cutoff for spherical bessel functions(a.u.)";
        item.category = "DeePKS";
        item.type = "Real";
        item.description = "cutoff radius of Bessel functions";
        item.default_value = "6.0";
        item.unit = "Bohr";
        item.set_availability("calculation==gen_bessel");
        read_sync_double(input.bessel_descriptor_rcut);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_descriptor_smooth");
        item.annotation = "spherical bessel smooth or not";
        item.category = "DeePKS";
        item.type = "Boolean";
        item.description = "smooth the Bessel functions at radius cutoff";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("calculation==gen_bessel");
        read_sync_bool(input.bessel_descriptor_smooth);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_descriptor_sigma");
        item.annotation = "sphereical bessel smearing_sigma";
        item.category = "DeePKS";
        item.type = "Real";
        item.description = "smooth parameter at the cutoff radius of projectors";
        item.default_value = "0.1";
        item.unit = "Bohr";
        item.set_availability("calculation==gen_bessel");
        read_sync_double(input.bessel_descriptor_sigma);
        this->add_item(item);
    }
}
} // namespace ModuleIO
