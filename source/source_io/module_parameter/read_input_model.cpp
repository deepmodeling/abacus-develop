#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"
#include "read_input_sccs.h"
namespace ModuleIO
{
void ReadInput::item_model()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    // Electric field and dipole correction
    {
        Input_Item item("efield_flag");
        item.annotation = "add electric field";
        item.category = "Electric field and dipole correction";
        item.type = "Boolean";
        item.description = R"(Added the electric field.
* True: A saw-like potential simulating an electric field is added to the bare ionic potential.
* False: Not added the electric field.
[NOTE] LR-TDDFT excited-state forces and relaxation do not support this external field: the moving-AO correction is not implemented.)";
        item.default_value = "False";
        item.unit = "";
        item.check_value = [](const Input_Item&, const Parameter& para) {
            const Input_para& input = para.input;
            const bool lr = input.esolver_type == "lr" || input.esolver_type == "ks-lr";
            const bool forces = input.cal_force || input.calculation == "relax";
            if (lr && forces && input.efield_flag)
            {
                ModuleBase::WARNING_QUIT(
                    "ReadInput",
                    "LR-TDDFT forces and relaxation with efield_flag are not supported: moving-AO correction is missing");
            }
        };
        read_sync_bool(input.efield_flag);
        this->add_item(item);
    }
    {
        Input_Item item("dip_cor_flag");
        item.domain.add_requirement("dip_cor_flag==true", "efield_flag==true");
        item.annotation = "dipole correction";
        item.category = "Electric field and dipole correction";
        item.type = "Boolean";
        item.description = R"(Added a dipole correction to the bare ionic potential.
* True: A dipole correction is also added to the bare ionic potential.
* False: A dipole correction is not added to the bare ionic potential.

[NOTE] Note: If you do not want any electric field, the parameter efield_amp should be set to zero. This should ONLY be used in a slab geometry for surface calculations, with the discontinuity FALLING IN THE EMPTY SPACE.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("efield_flag==true");
        read_sync_bool(input.dip_cor_flag);
        this->add_item(item);
    }
    {
        Input_Item item("efield_dir");
        item.domain.add_requirement("gate_flag==true and efield_flag==true", "dip_cor_flag==true");
        item.annotation = "the direction of the electric field or dipole correction";
        item.category = "Electric field and dipole correction";
        item.type = "Integer";
        item.description = R"(The direction of the electric field or dipole correction is parallel to the reciprocal lattice vector, so the potential is constant in planes defined by FFT grid points, efield_dir can set to 0, 1 or 2.
* 0: parallel to the first reciprocal lattice vector
* 1: parallel to the second reciprocal lattice vector
* 2: parallel to the third reciprocal lattice vector)";
        item.default_value = "2";
        item.unit = "";
        item.set_availability("efield_flag==true");
        read_sync_int(input.efield_dir);
        this->add_item(item);
    }
    {
        Input_Item item("efield_pos_max");
        item.annotation = "position of the maximum of the saw-like potential "
                          "along crystal axis efield_dir";
        item.category = "Electric field and dipole correction";
        item.type = "Real";
        item.description = "Position of the maximum of the saw-like potential along crystal axis efield_dir, within the unit cell, 0 <= efield_pos_max < 1.";
        item.default_value = "Autoset to center of vacuum - width of vacuum / 20";
        item.unit = "";
        item.set_availability("efield_flag==true");
        read_sync_double(input.efield_pos_max);
        this->add_item(item);
    }
    {
        Input_Item item("efield_pos_dec");
        item.annotation = "zone in the unit cell where the saw-like potential decreases";
        item.category = "Electric field and dipole correction";
        item.type = "Real";
        item.description = "Zone in the unit cell where the saw-like potential decreases, 0 < efield_pos_dec < 1.";
        item.default_value = "Autoset to width of vacuum / 10";
        item.unit = "";
        item.set_availability("efield_flag==true");
        read_sync_double(input.efield_pos_dec);
        this->add_item(item);
    }
    {
        Input_Item item("efield_amp");
        item.annotation = "amplitude of the electric field";
        item.category = "Electric field and dipole correction";
        item.type = "Real";
        item.description = R"(Amplitude of the electric field. The saw-like potential increases with slope efield_amp in the region from efield_pos_max+efield_pos_dec-1) to (efield_pos_max), then decreases until (efield_pos_max+efield_pos_dec), in units of the crystal vector efield_dir.

[NOTE] Note: The change of slope of this potential must be located in the empty region, or else unphysical forces will result.)";
        item.default_value = "0.0";
        item.unit = "a.u., 1 a.u. = 51.4220632*10^10 V/m.";
        item.set_availability("efield_flag==true");
        read_sync_double(input.efield_amp);
        this->add_item(item);
    }

    // Gate field
    {
        Input_Item item("gate_flag");
        item.annotation = "compensating charge or not";
        item.category = "Gate field (compensating charge)";
        item.type = "Boolean";
        item.description = R"(Controls the addition of compensating charge by a charged plate for charged cells.
* true: A charged plate is placed at the zgate position to add compensating charge. The direction is determined by efield_dir.
* false: No compensating charge is added.)";
        item.default_value = "false";
        item.unit = "";
        read_sync_bool(input.gate_flag);
        this->add_item(item);
    }
    {
        Input_Item item("zgate");
        item.annotation = "position of charged plate";
        item.category = "Gate field (compensating charge)";
        item.type = "Real";
        item.description = "Position of the charged plate in the unit cell";
        item.default_value = "0.5";
        item.unit = "Unit cell size";
        read_sync_double(input.zgate);
        this->add_item(item);
    }

    {
        Input_Item item("block");
        item.annotation = "add a block potential or not";
        item.category = "Gate field (compensating charge)";
        item.type = "Boolean";
        item.description = R"(Controls the addition of a potential barrier to prevent electron spillover.
* true: A potential barrier is added from block_down to block_up with a height of block_height. If dip_cor_flag is set to true, efield_pos_dec is used to smoothly increase and decrease the potential barrier.
* false: No potential barrier is added.)";
        item.default_value = "false";
        item.unit = "";
        read_sync_bool(input.block);
        this->add_item(item);
    }
    {
        Input_Item item("block_down");
        item.annotation = "low bound of the block";
        item.category = "Gate field (compensating charge)";
        item.type = "Real";
        item.description = "Lower beginning of the potential barrier";
        item.default_value = "0.45";
        item.unit = "Unit cell size";
        read_sync_double(input.block_down);
        this->add_item(item);
    }
    {
        Input_Item item("block_up");
        item.annotation = "high bound of the block";
        item.category = "Gate field (compensating charge)";
        item.type = "Real";
        item.description = "Upper beginning of the potential barrier";
        item.default_value = "0.55";
        item.unit = "Unit cell size";
        read_sync_double(input.block_up);
        this->add_item(item);
    }
    {
        Input_Item item("block_height");
        item.annotation = "height of the block";
        item.category = "Gate field (compensating charge)";
        item.type = "Real";
        item.description = "Height of the potential barrier";
        item.default_value = "0.1";
        item.unit = "Rydberg";
        read_sync_double(input.block_height);
        this->add_item(item);
    }

    // Implicit solvation: imp_sol, the original model, then SCCS.
    {
        Input_Item item("imp_sol");
        item.annotation = "implicit solvent model";
        item.category = "Implicit solvation model";
        item.type = "Integer";
        item.description = "Implicit solvation model:\n"
                           "* 0: no implicit solvent.\n"
                           "* 1: the original ABACUS implicit solvation model.\n"
                           "* 2: the self-consistent continuum solvation model (SCCS). Supported scope: CPU KS-DFT "
                           "(esolver_type ksdft, device cpu) with basis_type pw or lcao; calculation scf (energies and "
                           "forces) or fixed-cell relax, no stress (cal_stress and cell-relax are rejected); nspin 1 "
                           "or 2; assume_isolated none, pcc_0d or pcc_2d; no electric/gate field, DFT-1/2, DeePKS or "
                           "dm_to_rho. Use assume_isolated pcc_0d or pcc_2d for charged systems: with assume_isolated "
                           "none a charged cell only prints a warning and runs, and its energy then depends on the "
                           "cell size because the periodic Poisson solver drops the G = 0 net charge. With pcc_0d or "
                           "pcc_2d, see sccs_lowpass_p1 for the accuracy of forces.\n\n"
                           "Legacy Boolean values (true/false) are read as 1/0.";
        item.default_value = "0";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            std::string error;
            const bool valid = parse_imp_sol(item.str_values[0], para.input.imp_sol, error);
            if (!valid) { ModuleBase::WARNING_QUIT("ReadInput", error); }
        };
        sync_int(input.imp_sol);
        item.check_value = [](const Input_Item&, const Parameter& para) {
            std::string error;
            const bool valid = check_sccs_inp(para.input, error);
            if (!valid) { ModuleBase::WARNING_QUIT("ReadInput", error); }
        };
        this->add_item(item);
    }
    {
        Input_Item item("eb_k");
        item.annotation = "the relative permittivity of the bulk solvent";
        item.category = "Implicit solvation model";
        item.type = "Real";
        item.description = "The relative permittivity of the bulk solvent, 80 for water";
        item.default_value = "80";
        item.unit = "";
        item.set_availability("imp_sol==1");
        read_sync_double(input.eb_k);
        this->add_item(item);
    }
    {
        Input_Item item("tau");
        item.annotation = "the effective surface tension parameter";
        item.category = "Implicit solvation model";
        item.type = "Real";
        item.description = "The effective surface tension parameter that describes the cavitation, the dispersion, and the repulsion interaction between the solute and the solvent which are not captured by the electrostatic terms";
        item.default_value = "1.0798e-05";
        item.unit = "";
        read_sync_double(input.tau);
        this->add_item(item);
    }
    {
        Input_Item item("sigma_k");
        item.annotation = "the width of the diffuse cavity";
        item.category = "Implicit solvation model";
        item.type = "Real";
        item.description = "The width of the diffuse cavity that is implicitly determined by the electronic structure of the solute";
        item.default_value = "0.6";
        item.unit = "";
        read_sync_double(input.sigma_k);
        this->add_item(item);
    }
    {
        Input_Item item("nc_k");
        item.annotation = "the cut-off charge density";
        item.category = "Implicit solvation model";
        item.type = "Real";
        item.description = "The value of the electron density at which the dielectric cavity forms";
        item.default_value = "0.00037";
        item.unit = "";
        read_sync_double(input.nc_k);
        this->add_item(item);
    }
    this->item_vdw();
    this->item_sccs();

}
} // namespace ModuleIO
