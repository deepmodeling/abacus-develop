#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"

namespace ModuleIO
{

void ReadInput::item_deltaspin()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("sc_mag_switch");
        item.domain.add_requirement("sc_mag_switch==true", "nspin in [2, 4]");
        item.annotation = "switch to control spin-constrained DFT";
        item.category = "Spin-Constrained DFT";
        item.type = "Boolean";
        item.description = "Switch to control spin-constrained DFT calculation";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.sc_mag_switch);
        this->add_item(item);
    }
    {
        Input_Item item("decay_grad_switch");
        item.annotation = "switch to control gradient break condition";
        item.category = "Spin-Constrained DFT";
        item.type = "Boolean";
        item.description = "Switch to control gradient break condition in spin-constrained DFT";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.decay_grad_switch);
        this->add_item(item);
    }
    {
        Input_Item item("sc_thr");
        item.domain.set_rule("value>=0");
        item.annotation = "Convergence criterion of spin-constrained iteration (RMS) in uB";
        item.category = "Spin-Constrained DFT";
        item.type = "Real";
        item.description = "Convergence criterion of spin-constrained iteration (RMS) in uB";
        item.default_value = "1.0e-6";
        item.unit = "uB";
        item.set_availability("sc_mag_switch==true");
        read_sync_double(input.sc_thr);
        this->add_item(item);
    }
    {
        Input_Item item("nsc");
        item.domain.set_rule("value>0");
        item.annotation = "Maximal number of spin-constrained iteration";
        item.category = "Spin-Constrained DFT";
        item.type = "Integer";
        item.description = "Maximal number of spin-constrained iteration";
        item.default_value = "100";
        item.unit = "";
        item.set_availability("sc_mag_switch==true");
        read_sync_int(input.nsc);
        this->add_item(item);
    }
    {
        Input_Item item("nsc_min");
        item.domain.set_rule("value>0");
        item.annotation = "Minimum number of spin-constrained iteration";
        item.category = "Spin-Constrained DFT";
        item.type = "Integer";
        item.description = "Minimum number of spin-constrained iteration";
        item.default_value = "2";
        item.unit = "";
        item.set_availability("sc_mag_switch==true");
        read_sync_int(input.nsc_min);
        this->add_item(item);
    }
    {
        Input_Item item("alpha_trial");
        item.domain.set_rule("value>0");
        item.annotation = "Initial trial step size for lambda in eV/uB^2";
        item.category = "Spin-Constrained DFT";
        item.type = "Real";
        item.description = "Initial trial step size for lambda in eV/uB^2";
        item.default_value = "0.01";
        item.unit = "eV/uB^2";
        item.set_availability("sc_mag_switch==true");
        read_sync_double(input.alpha_trial);
        this->add_item(item);
    }
    {
        Input_Item item("sccut");
        item.domain.set_rule("value>0");
        item.annotation = "Maximal step size for lambda in eV/uB";
        item.category = "Spin-Constrained DFT";
        item.type = "Real";
        item.description = "Maximal step size for lambda in eV/uB";
        item.default_value = "3.0";
        item.unit = "eV/uB";
        item.set_availability("sc_mag_switch==true");
        read_sync_double(input.sccut);
        this->add_item(item);
    }
    {
        Input_Item item("sc_drop_thr");
        item.annotation = "Convergence criterion ratio of lambda iteration in Spin-constrained DFT";
        item.category = "Spin-Constrained DFT";
        item.type = "Real";
        item.description = "Convergence criterion ratio of lambda iteration in Spin-constrained DFT";
        item.default_value = "1.0e-2";
        item.unit = "";
        item.set_availability("sc_mag_switch==true");
        read_sync_double(input.sc_drop_thr);
        this->add_item(item);
    }
    {
        Input_Item item("sc_scf_thr");
        item.domain.set_rule("value>0");
        item.annotation = "Density error threshold for inner loop of spin-constrained SCF";
        item.category = "Spin-Constrained DFT";
        item.type = "Real";
        item.description = "Density error threshold for inner loop of spin-constrained SCF";
        item.default_value = "1.0e-4";
        item.unit = "";
        item.set_availability("sc_mag_switch==true");
        read_sync_double(input.sc_scf_thr);
        this->add_item(item);
    }
    {
        Input_Item item("sc_direction_only");
        item.annotation = "only optimize the direction of magnetization";
        item.category = "Spin-Constrained DFT";
        item.type = "Boolean";
        item.description = R"(When true, only the direction of the magnetic moment is constrained to the target direction, while the magnitude is allowed to vary freely. This is useful for studying magnetic anisotropy or when the magnitude of the moment is determined by the electronic structure rather than an external constraint.

When false (default), both the direction and magnitude of the magnetic moment are constrained to the target values.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("sc_mag_switch==true");
        read_sync_bool(input.sc_direction_only);
        this->add_item(item);
    }
    {
        Input_Item item("sc_lambda_strategy");
        item.domain.set_choices({"bfgs", "bfgs2", "linear_response", "augmented_lagrangian", "hybrid_delayed", "linear_scan"});
        item.annotation = "lambda update strategy for spin-constrained DFT";
        item.category = "Spin-Constrained DFT";
        item.type = "String";
        item.description = R"(Lambda update strategy for spin-constrained DFT:
* bfgs: BFGS quasi-Newton method
* linear_response: linear response (Scheme B)
* augmented_lagrangian: augmented Lagrangian (Scheme C)
* hybrid_delayed: hybrid delayed update (Scheme D)
* linear_scan: linear sweep of lambda for testing magnetic moment response)";
        item.default_value = "bfgs";
        item.unit = "";
        item.set_availability("sc_mag_switch==true");
        read_sync_string(input.sc_lambda_strategy);
        this->add_item(item);
    }
    {
        Input_Item item("sc_scan_lambda_start");
        item.annotation = "start value for linear lambda scan (eV/uB)";
        item.category = "Spin-Constrained DFT";
        item.type = "Float";
        item.description = "Starting lambda value for linear_scan strategy. Only used when sc_lambda_strategy=linear_scan.";
        item.default_value = "0.0";
        item.unit = "eV/uB";
        item.set_availability("sc_mag_switch==true and sc_lambda_strategy==linear_scan");
        read_sync_double(input.sc_scan_lambda_start);
        this->add_item(item);
    }
    {
        Input_Item item("sc_scan_lambda_end");
        item.annotation = "end value for linear lambda scan (eV/uB)";
        item.category = "Spin-Constrained DFT";
        item.type = "Float";
        item.description = "Ending lambda value for linear_scan strategy. Only used when sc_lambda_strategy=linear_scan.";
        item.default_value = "1.0";
        item.unit = "eV/uB";
        item.set_availability("sc_mag_switch==true and sc_lambda_strategy==linear_scan");
        read_sync_double(input.sc_scan_lambda_end);
        this->add_item(item);
    }
    {
        Input_Item item("sc_scan_steps");
        item.annotation = "number of steps for linear lambda scan";
        item.category = "Spin-Constrained DFT";
        item.type = "Integer";
        item.description = "Number of lambda values to scan. Only used when sc_lambda_strategy=linear_scan.";
        item.default_value = "20";
        item.unit = "";
        item.set_availability("sc_mag_switch==true and sc_lambda_strategy==linear_scan");
        read_sync_int(input.sc_scan_steps);
        this->add_item(item);
    }

    // Quasiatomic Orbital analysis
}
} // namespace ModuleIO
