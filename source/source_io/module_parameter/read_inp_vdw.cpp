#include "read_input.h"
#include "read_input_tool.h"

namespace ModuleIO
{
// vdw_method and the parameters of the rVV10 nonlocal correlation; the items of the pairwise corrections follow in
// item_model().
void ReadInput::item_vdw()
{
    {
        Input_Item item("vdw_method");
        item.domain.set_choices({"none", "d2", "d3_0", "d3_bj", "d4", "rvv10"});
        // The rVV10 response kernel needed by DFPT and LR-TDDFT forces is not implemented.
        item.domain.add_requirement(
            "vdw_method==rvv10",
            "esolver_type!=dfpt and (cal_force==false or (esolver_type!=lr and esolver_type!=ks-lr))");
        item.annotation = "the method of calculating vdw (none ; d2 ; d3_0 ; d3_bj ; d4 ; rvv10)";
        item.category = "vdW correction";
        item.type = "String";
        item.description = R"(Specifies the method used for Van der Waals (VdW) correction. Available options are:
* d2: Grimme's D2 dispersion correction method
* d3_0: Grimme's DFT-D3(0) dispersion correction method (zero-damping)
* d3_bj: Grimme's DFTD3(BJ) dispersion correction method (BJ-damping)
* d4: Grimme's DFT-D4 dispersion correction method using the external DFT-D4 library
* rvv10: rVV10 nonlocal correlation evaluated self-consistently and added to the exchange-correlation energy, potential, forces and stress of dft_functional; see rvv10_b and rvv10_c
* none: no vdW correction

[NOTE] ABACUS automatically loads DFT-D3 parameters for supported functionals according to dft_functional setting. Individual user values overwrite the corresponding tabulated values. Setting all four of vdw_s6, vdw_s8, vdw_a1 and vdw_a2 defines a fully custom set and bypasses functional lookup.

[NOTE] vdw_method rvv10 does not support DFPT or LR-TDDFT forces. LR-TDDFT spectra use the kernel selected by xc_kernel, without the rVV10 response.)";
        item.default_value = "none";
        item.unit = "";
        read_sync_string(input.vdw_method);
        this->add_item(item);
    }
    {
        Input_Item item("rvv10_b");
        item.domain.set_rule("value>0");
        item.annotation = "rVV10 parameter b";
        item.category = "vdW correction";
        item.type = "Real";
        item.description
            = R"(Parameter b of rVV10, which sets the short-range damping. Choose the value published for the intended functional: 6.3 of the original rVV10 (rPW86-PBE), 15.7 for SCAN, 11.95 for r2SCAN.)";
        item.default_value = "6.3";
        item.unit = "";
        item.set_availability("vdw_method==rvv10");
        read_sync_double(input.rvv10_b);
        this->add_item(item);
    }
    {
        Input_Item item("rvv10_c");
        item.domain.set_rule("value>=0");
        item.annotation = "rVV10 parameter C";
        item.category = "vdW correction";
        item.type = "Real";
        item.description = "Parameter C of rVV10, which sets the gradient dependence of the local polarizability; "
                           "0.0093 in the original rVV10 and in the SCAN and r2SCAN parametrizations.";
        item.default_value = "0.0093";
        item.unit = "";
        item.set_availability("vdw_method==rvv10");
        read_sync_double(input.rvv10_c);
        this->add_item(item);
    }
}
} // namespace ModuleIO
