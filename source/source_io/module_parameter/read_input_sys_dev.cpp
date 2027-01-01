#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/global_function.h"
#include "source_base/module_device/device.h"
#include "source_base/tool_quit.h"

#include <unistd.h>
#include <algorithm>

namespace ModuleIO
{

void ReadInput::item_sys_dev()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("mem_saver");
        item.domain.set_choices({"0", "1"});
        item.domain.add_requirement("calculation in [scf, relax]", "mem_saver==0");
        item.annotation = "Only for nscf calculations. if set to 1, then a "
                          "memory saving technique will be used for "
                          "many k point calculations.";
        item.category = "System variables";
        item.type = "Integer";
        item.description = R"(Save memory when performing nscf calculations.
* 0: no memory saving techniques are used.
* 1: a memory saving technique will be used for many k point calculations. In SDFT/MDFT, the KS wave functions are initialized and solved one k point at a time; stochastic projections and eigenvalues are retained.
  KS orbitals are retained at every k point instead when needed for conductivity, forces, stress,
  KS wave-function output, Wannier90, Berry phase or onsite/spin projections.

Legal values are 0 and 1. For calculation=scf or relax, mem_saver must be 0; setting it to 1 is an input error rather than being reset to 0.)";
        item.default_value = "0";
        item.set_availability("calculation==nscf and basis_type==pw");
        read_sync_int(input.mem_saver);
        this->add_item(item);
    }
    {
        Input_Item item("cal_stress");
        item.annotation = "calculate the stress or not";
        item.category = "System variables";
        item.type = "Boolean";
        item.description = R"(If set to True, calculate the stress at the end of the electronic iteration.
In socket_driver mode, this flag independently controls whether the returned frame advertises stress/virial.)";
        item.default_rule = InputDefault(InputStage::Numerical, InputValue(false));
        read_sync_bool(input.cal_stress);
        this->add_item(item);
    }
    {
        Input_Item item("diago_proc");
        item.annotation = "the number of procs used to do diagonalization";
        item.category = "System variables";
        item.type = "Integer";
        item.description = R"(* 0: it will be set to the number of MPI processes.
* >0: it specifies the number of processes used for carrying out diagonalization. Must be less than or equal to total number of MPI processes.)";
        item.default_rule = InputDefault::process_count(InputStage::Numerical);
        item.set_availability("basis_type==pw");
        read_sync_int(input.diago_proc);
        this->add_item(item);
    }
    {
        Input_Item item("nbspline");
        item.annotation = "the order of B-spline basis";
        item.category = "System variables";
        item.type = "Integer";
        item.description = "If set to a natural number, a Cardinal B-spline interpolation will be used to calculate "
                          "Structure Factor. nbspline represents the order of B-spline basis and a larger one can get "
                          "more accurate results but cost more. It is turned off by default.";
        item.default_value = "-1";
        read_sync_int(input.nbspline);
        this->add_item(item);
    }
    {
        Input_Item item("device");
        item.domain.set_choices({"cpu", "gpu"});
        item.annotation = "the computing device for ABACUS";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Specifies the computing device for ABACUS.

Available options are:
* cpu: for CPUs via Intel, AMD, or Other supported CPU devices
* gpu: for GPUs via CUDA or ROCm.

[NOTE] ks_solver must also be set to the algorithms supported. lcao_in_pw currently does not support gpu.)";
        item.default_rule = InputDefault(InputStage::Environment, InputValue(std::string("cpu")));
        read_sync_string(input.device);

        this->add_item(item);
    }
    {
        Input_Item item("precision");
        item.domain.set_choices({"single", "double"});
        item.domain.add_requirement("precision==single", "basis_type!=lcao");
        item.annotation = "the computing precision for ABACUS";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Specifies the precision when performing scf calculation.
* single: single precision
* double: double precision
PW Kohn-Sham DFT+U and DeltaSpin onsite corrections require double precision.
PW RT-TDDFT does not support DFT+U or spin constraints at any precision.)";
        item.default_value = "double";
        item.set_availability("basis_type==pw");
        read_sync_string(input.precision);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const Input_para& inp = para.inp;
            const bool pw_onsite_solver = inp.basis_type == "pw"
                                          && (inp.esolver_type == "ksdft" || inp.esolver_type == "tddft");
            if (pw_onsite_solver && inp.precision == "single")
            {
                if (inp.esolver_type == "tddft")
                {
                    if (inp.dft_plus_u != 0)
                    {
                        ModuleBase::WARNING_QUIT(
                            "ReadInput",
                            "PW RT-TDDFT does not support DFT+U at any precision; set dft_plus_u=0.");
                    }
                    if (inp.sc_mag_switch)
                    {
                        ModuleBase::WARNING_QUIT(
                            "ReadInput",
                            "PW RT-TDDFT does not support spin constraints at any precision; set sc_mag_switch=false.");
                    }
                }
                if (inp.dft_plus_u != 0)
                {
                    ModuleBase::WARNING_QUIT(
                        "ReadInput",
                        "PW DFT+U requires precision = double; single precision onsite corrections are not supported.");
                }
                if (inp.sc_mag_switch)
                {
                    ModuleBase::WARNING_QUIT(
                        "ReadInput",
                        "PW DeltaSpin requires precision = double; single precision onsite corrections are not supported.");
                }
            }
            // cpu single precision is not supported while float_fftw lib is not available
            if (para.inp.device == "cpu" && para.inp.precision == "single")
            {
#ifndef __FLOAT_FFTW
                ModuleBase::WARNING_QUIT(
                    "ReadInput",
                    "Single precision with cpu is not supported while float_fftw lib is not available; \
            \n Please recompile with cmake flag \"-DENABLE_FLOAT_FFTW=ON\".\n");
#endif
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("gint_precision");
        item.domain.set_choices({"single", "double", "mix"});
        item.domain.add_requirement("gint_precision!=double", "basis_type==lcao and nspin!=4");
        item.annotation = "the computing precision for LCAO grid integral";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Specifies the precision when performing grid integral in LCAO calculations.
* single: single precision
* double: double precision
* mix: mixed precision, starting from single precision and switching to double precision when the SCF residual becomes small enough)";
        item.default_value = "double";
        item.set_availability("basis_type==lcao");
        read_sync_string(input.gint_precision);
        this->add_item(item);
    }
    {
        Input_Item item("timer_enable_nvtx");
        item.annotation = "enable NVTX labeling for profiling or not";
        item.category = "System variables";
        item.type = "Boolean";
        item.description = R"(Controls whether NVTX profiling labels are emitted by the timer. This feature is only effective on CUDA platforms.

* True: Enable NVTX profiling labels in the timer.
* False: Disable NVTX profiling labels in the timer.)";
        item.default_value = "False";
        read_sync_bool(input.timer_enable_nvtx);
        this->add_item(item);
    }
}
} // namespace ModuleIO
