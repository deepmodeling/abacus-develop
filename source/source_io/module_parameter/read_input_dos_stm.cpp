#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"

namespace ModuleIO
{

void ReadInput::item_dos_stm()
{
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("dos_edelta_ev");
        item.annotation = "delta energy for dos";
        item.category = "Density of states";
        item.type = "Real";
        item.description = "The step size in writing Density of States (DOS). The default value was changed from 0.01 to 0.03 eV.";
        item.default_value = "0.03";
        item.unit = "eV";
        read_sync_double(input.dos_edelta_ev);
        this->add_item(item);
    }
    {
        Input_Item item("dos_sigma");
        item.annotation = "gauss b coefficeinet(default=0.07)";
        item.category = "Density of states";
        item.type = "Real";
        item.description = "The width of the Gaussian factor when obtaining smeared Density of States (DOS)";
        item.default_value = "0.07";
        item.unit = "eV";
        read_sync_double(input.dos_sigma);
        this->add_item(item);
    }
    {
        Input_Item item("dos_scale");
        item.annotation = "scale dos range by";
        item.category = "Density of states";
        item.type = "Real";
        item.description = "Defines the energy range of DOS output as (emax-emin)*(1+dos_scale), centered at (emax+emin)/2. This parameter will be used when dos_emin and dos_emax are not set.";
        item.default_value = "0.01";
        item.unit = "eV";
        read_sync_double(input.dos_scale);
        this->add_item(item);
    }
    // DOS
    {
        Input_Item item("dos_emin_ev");
        item.annotation = "minimal range for dos";
        item.category = "Density of states";
        item.type = "Real";
        item.description = R"(The minimal range for Density of States (DOS)
* If set, "dos_scale" will be ignored.)";
        item.default_value = "Minimal eigenenergy of";
        item.unit = "eV";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.dos_emin_ev = doublevalue;
            para.sys.dos_setemin = true;
        };
        sync_double(input.dos_emin_ev);
        add_bool_bcast(sys.dos_setemin);
        this->add_item(item);
    }
    {
        Input_Item item("dos_emax_ev");
        item.annotation = "maximal range for dos";
        item.category = "Density of states";
        item.type = "Real";
        item.description = R"(The maximal range for Density of States (DOS)
* If set, "dos_scale" will be ignored.)";
        item.default_value = "Maximal eigenenergy of";
        item.unit = "eV";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            para.input.dos_emax_ev = doublevalue;
            para.sys.dos_setemax = true;
        };
        sync_double(input.dos_emax_ev);
        add_bool_bcast(sys.dos_setemax);
        this->add_item(item);
    }
    {
        Input_Item item("dos_nche");
        item.annotation = "stochastic DOS expansion order";
        item.category = "Density of states";
        item.type = "Integer";
        item.description = R"(The stochastic DOS expansion order (Chebyshev for method_sto = 1, physical-H Lanczos for method_sto = 2). The DOS file sum is the original endpoint-inclusive sampled cumulative. For method 2, the log also reports continuous spectral weight and the integral over the requested energy window. Its error column is the successive-order difference, or a Gaussian Lipschitz bound when the requested order is one.)";
        item.default_value = "100";
        item.unit = "";
        read_sync_int(input.dos_nche);
        this->add_item(item);
    }
    {
        Input_Item item("stm_bias");
        item.annotation = "bias voltage used to calculate ldos";
        item.category = "Density of states";
        item.type = "Real Real(optional) Integer(optional)";
        item.description = R"(The bias voltage used to calculate local density of states to simulate scanning tunneling microscope, see details in out_ldos. When using three parameters:

* The first parameter specifies the initial bias voltage value.
* The second parameter defines the voltage increment (step size between consecutive bias values).
* The third parameter determines the total number of voltage points)";
        item.default_value = "1.0";
        item.unit = "V";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count != 1 && count != 3)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "stm_bias should have 1 or 3 values");
            }
            para.input.stm_bias[0] = std::stod(item.str_values[0]);
            para.input.stm_bias[1] = (count == 3) ? std::stod(item.str_values[1]) : 0.1;
            para.input.stm_bias[2] = (count == 3) ? std::stod(item.str_values[2]) : 1;
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.stm_bias[2] <= 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "stm_bias[2] should be greater than 0");
            }
            if (para.input.stm_bias[1] == 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "stm_bias[1] should be nonzero");
            }
        };
        sync_doublevec(input.stm_bias, 3, 0);
        this->add_item(item);
    }
    {
        Input_Item item("ldos_line");
        item.annotation = "start and end point of the line (direct coordinates) and number of points";
        item.category = "Density of states";
        item.type = "Real*6 Integer(optional)";
        item.description = "Specify the path of the three-dimensional space and display LDOS in the form of a two-dimensional color chart, see details in out_ldos. The first three paramenters are the direct coordinates of the start point, the next three paramenters are the direct coordinates of the end point, and the final one is the number of points along the path, whose default is 100.";
        item.default_value = "0.0 0.0 0.0 0.0 0.0 1.0 100";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            const size_t count = item.get_size();
            if (count != 6 && count != 7)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "ldos_line should have 6 or 7 values");
            }
            for (int i = 0; i < 6; ++i)
            {
                para.input.ldos_line[i] = std::stod(item.str_values[i]);
            }
            para.input.ldos_line[6] = (count == 7) ? std::stoi(item.str_values[6]) : 100;
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.ldos_line[6] <= 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "ldos_line[6] should be greater than 0");
            }
        };
        sync_doublevec(input.ldos_line, 7, 0);
        this->add_item(item);
    }
}
} // namespace ModuleIO
