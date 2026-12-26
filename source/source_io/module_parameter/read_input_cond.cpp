#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"

namespace ModuleIO
{

void ReadInput::item_cond()
{
    // Electronic Conductivity
    {
        Input_Item item("cal_cond");
        item.annotation = "calculate electronic conductivities";
        item.category = "Electronic conductivities";
        item.type = "Boolean";
        item.description = "Whether to calculate electronic conductivities.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==pw");
        read_sync_bool(input.cal_cond);
        this->add_item(item);
    }
    {
        Input_Item item("cond_che_thr");
        item.annotation = "control the error of Chebyshev expansions for conductivities";
        item.category = "Electronic conductivities";
        item.type = "Real";
        item.description = "Control the error of Chebyshev expansions for conductivities.";
        item.default_value = "1e-8";
        item.unit = "";
        item.set_availability("esolver_type==sdft");
        read_sync_double(input.cond_che_thr);
        this->add_item(item);
    }
    {
        Input_Item item("cond_dw");
        item.annotation = "frequency interval for conductivities";
        item.category = "Electronic conductivities";
        item.type = "Real";
        item.description = "Frequency interval () for frequency-dependent conductivities.";
        item.default_value = "0.1";
        item.unit = "eV";
        item.set_availability("basis_type==pw");
        read_sync_double(input.cond_dw);
        this->add_item(item);
    }
    {
        Input_Item item("cond_wcut");
        item.annotation = "cutoff frequency (omega) for conductivities";
        item.category = "Electronic conductivities";
        item.type = "Real";
        item.description = "Cutoff frequency for frequency-dependent conductivities.";
        item.default_value = "10.0";
        item.unit = "eV";
        item.set_availability("basis_type==pw");
        read_sync_double(input.cond_wcut);
        this->add_item(item);
    }
    {
        Input_Item item("cond_dt");
        item.annotation = "t interval to integrate Onsager coefficiencies";
        item.category = "Electronic conductivities";
        item.type = "Real";
        item.description = "Time interval () to integrate Onsager coefficients.";
        item.default_value = "0.02";
        item.unit = "a.u.";
        item.set_availability("basis_type==pw");
        read_sync_double(input.cond_dt);
        this->add_item(item);
    }
    {
        Input_Item item("cond_dtbatch");
        item.annotation = "exp(iH*dt*cond_dtbatch) is expanded with Chebyshev expansion";
        item.category = "Electronic conductivities";
        item.type = "Integer";
        item.description = R"(exp(iH\dt\cond_dtbatch) is expanded with Chebyshev expansion to calculate conductivities. It is faster but costs more memory.
* If cond_dtbatch = 0: Autoset this parameter to make expansion orders larger than 100.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==sdft");
        read_sync_int(input.cond_dtbatch);
        this->add_item(item);
    }
    {
        Input_Item item("cond_smear");
        item.annotation = "Smearing method for conductivities";
        item.category = "Electronic conductivities";
        item.type = "Integer";
        item.description = R"(Smearing method for conductivities
* 1: Gaussian smearing
* 2: Lorentzian smearing)";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.cond_smear);
        this->add_item(item);
    }
    {
        Input_Item item("cond_fwhm");
        item.annotation = "FWHM for conductivities";
        item.category = "Electronic conductivities";
        item.type = "Real";
        item.description = "FWHM for conductivities. For Gaussian smearing, ; for Lorentzian smearing, .";
        item.default_value = "0.4";
        item.unit = "eV";
        item.set_availability("basis_type==pw");
        read_sync_double(input.cond_fwhm);
        this->add_item(item);
    }
    {
        Input_Item item("cond_nonlocal");
        item.annotation = "Nonlocal effects for conductivities";
        item.category = "Electronic conductivities";
        item.type = "Boolean";
        item.description = R"(Whether to consider nonlocal potential correction when calculating velocity matrix .
* True: .
* False: .)";
        item.default_value = "True";
        item.unit = "";
        item.set_availability("basis_type==pw");
        read_sync_bool(input.cond_nonlocal);
        this->add_item(item);
    }
    {
        Input_Item item("cond_mgga_vel");
        item.annotation = "Meta-GGA velocity correction for conductivities";
        read_sync_bool(input.cond_mgga_vel);
        this->add_item(item);
    }
}
} // namespace ModuleIO
