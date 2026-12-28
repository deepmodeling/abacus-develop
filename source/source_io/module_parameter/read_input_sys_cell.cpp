#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/global_function.h"

#include <iostream>

namespace ModuleIO
{

void ReadInput::item_sys_cell()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("latname");
        item.annotation = "the name of lattice name";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Specifies the type of Bravais lattice. When set to none, the three lattice vectors are supplied explicitly in STRU file.

Available options are:
* none: free structure
* sc: simple cubic
* fcc: face-centered cubic
* bcc: body-centered cubic
* hexagonal: hexagonal
* trigonal: trigonal
* st: simple tetragonal
* bct: body-centered tetragonal
* so: orthorhombic
* baco: base-centered orthorhombic
* fco: face-centered orthorhombic
* bco: body-centered orthorhombic
* sm: simple monoclinic
* bacm: base-centered monoclinic
* triclinic: triclinic)";
        item.default_value = "none";
        read_sync_string(input.latname);
        this->add_item(item);
    }
    {
        Input_Item item("assume_isolated");
        item.annotation = "isolated-system electrostatic correction";
        item.category = "System variables";
        item.type = "String";
        item.description = R"(Used to perform a calculation assuming an isolated system in a 3D supercell.

Available options are:
* none: regular periodic calculation without isolated-system correction.
* mt_0d: self-consistent Martyna-Tuckerman (MT) electrostatics for a molecule in an orthogonal cell. The three lengths may differ. Use Gamma only and cal_stress=0.
* mt_2d: MT electrostatics for a slab. The open lattice vector (isolated_2d_axis) must be perpendicular to the periodic plane. Use Gamma sampling along that vector. The two periodic vectors may be oblique. With cal_stress=1 the total stress is projected onto the periodic plane, in units of energy per three-dimensional cell volume.
* pcc_0d: self-consistent point-counter-charge (PCC) correction for a molecule in a cubic cell.
* pcc_2d: self-consistent PCC correction for a slab, open along the lattice vector selected by isolated_2d_axis (default: the third) and periodic along the other two. The open vector must be perpendicular to the periodic plane (rewrite a tilted cell as the equivalent perpendicular one), and the k-point sampling along it must be Gamma only. The monopole term uses the open planar kernel that vanishes on the plane of the charge, -pi*Q*L/(3*A) with L the cell length along the open vector and A the periodic area, so the energy of a charged slab converges with the vacuum size; it is referenced to zero potential on the plane of the charge. ENVIRON uses -pi*Q/(3*L), so charged-slab energies agree with ENVIRON only for A = L^2.
* makov-payne, m-p, mp: compute the Makov-Payne correction to the total energy and estimate a corrected vacuum level for eigenvalue alignment. This option is available only for cubic lattices (latname = sc, fcc, or bcc).

Both MT options support PW and LCAO KS-DFT, nspin 1 or 2, SCF and fixed-cell relax in vacuum. E_mt includes the ionic, electronic and mixed image terms. Each open length L must be at least twice the extent of the charge distribution. The minimum-image ionic span is only a lower bound. Increase the vacuum and density cutoff to check convergence. The molecular kernel uses erf(alpha*r)/r with alpha = 7/min(L) in atomic units.

For mt_2d the planar interaction is -2*pi*|z|/A in Hartree atomic units for |z| <= L/2, where A is the periodic area and L is the open length. The potential of a charged plane vanishes on the plane, as in pcc_2d. The reported energy, electron potential, eigenvalues and in-plane stress already use this reference. A charged sheet has a physical electric field in vacuum. A neutral polar sheet can have two different vacuum plateaus.

MT does not support SCCS. For a future coupling, the stored correction K (Ry Bohr^3) gives the full Coulomb kernel W (Hartree Bohr^3) as W(G) = K(G)/2 + 4*pi/|G|^2 for nonzero G in inverse Bohr. At G=0 the periodic term is absent. W(0) = K(0)/2 is the cell integral of erf(alpha*r)/r plus pi/alpha^2 in 0D and -pi*L^2/2 in 2D. Multiply by cell-averaged Fourier coefficients of signed charge (ions minus electron number density) and use the unscaled inverse FFT for the potential of a positive test charge. The electron potential has the opposite sign. The ionic Gaussian moment compensation is separate from W.

The PCC correction folds at the midpoint of the largest gap between periodic ionic projections along each cell axis for pcc_0d or along the open axis for pcc_2d. Tied largest gaps produce a warning because the selected gap may depend on the cell origin. Check energy and force convergence with vacuum size and keep the electron density and any dielectric transition small near the fold planes.

pcc_0d and pcc_2d contribute to the energy, the potential and the fixed-cell forces; the correction energy is printed as E_pcc. They require CPU KS-DFT (esolver_type ksdft) with basis_type pw or lcao, calculation scf or relax, and nspin 1 or 2, without efield_flag, gate_flag, cal_stress, DFT-1/2, deepks output or dm_to_rho. With imp_sol=2, pcc_0d and pcc_2d support SCF energies, forces and fixed-cell relax; imp_sol=1 is not supported.

MT follows G. J. Martyna and M. E. Tuckerman, J. Chem. Phys. 110, 2810 (1999), doi:10.1063/1.477923.
For the periodic background and the vacuum field of a charged sheet see M. J. Rutter, Electron. Struct. 3, 015002 (2021), doi:10.1088/2516-1075/abeda2. ABACUS selects the source-plane reference above for both slab corrections.
Theory: G. Makov and M. C. Payne, Phys. Rev. B 51, 4014 (1995); PCC: O. Andreussi and N. Marzari, Phys. Rev. B 90, 245101 (2014).)";
        item.default_value = "none";
        read_sync_string(input.assume_isolated);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.assume_isolated == "m-p" || para.input.assume_isolated == "mp")
            {
                para.input.assume_isolated = "makov-payne";
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const std::vector<std::string> allowed = {"none", "makov-payne", "m-p", "mp", "pcc_0d", "pcc_2d", "mt_0d", "mt_2d"};
            if (std::find(allowed.begin(), allowed.end(), para.input.assume_isolated) == allowed.end())
            {
                ModuleBase::WARNING_QUIT("ReadInput", nofound_str(allowed, "assume_isolated"));
            }
            if ((para.input.assume_isolated == "makov-payne" || para.input.assume_isolated == "m-p"
                 || para.input.assume_isolated == "mp")
                && para.input.latname != "sc" && para.input.latname != "fcc" && para.input.latname != "bcc")
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "Makov-Payne correction is available only for cubic lattices: latname = sc, fcc, or bcc.");
            }
            const Input_para& inp = para.input;
            const bool mt = inp.assume_isolated == "mt_0d" || inp.assume_isolated == "mt_2d";
            if (mt || inp.assume_isolated == "pcc_0d" || inp.assume_isolated == "pcc_2d")
            {
                std::string error;
                if (mt && inp.imp_sol != 0) { error = "requires vacuum (imp_sol=0)"; }
                else if (inp.imp_sol == 1) { error = "cannot be combined with imp_sol=1"; }
                else if (inp.nspin != 1 && inp.nspin != 2) { error = "requires nspin 1 or 2"; }
                else if (!mt && inp.device != "cpu") { error = "requires device cpu"; }
                else if (mt && (!inp.vl_in_h || !inp.vion_in_h || !inp.vh_in_h)) { error = "requires local and Hartree potentials"; }
                else if (inp.esolver_type != "ksdft") { error = "requires esolver_type ksdft"; }
                else if (inp.basis_type != "pw" && inp.basis_type != "lcao") { error = "requires basis_type pw or lcao"; }
                else if (inp.calculation != "scf" && inp.calculation != "relax") { error = "requires calculation scf or fixed-cell relax"; }
                else if (inp.efield_flag) { error = "cannot be combined with efield_flag"; }
                else if (inp.gate_flag) { error = "cannot be combined with gate_flag"; }
                else if (inp.cal_stress && inp.assume_isolated != "mt_2d") { error = "does not support cal_stress"; }
                else if (inp.dfthalf_type != 0) { error = "cannot be combined with dfthalf_type"; }
                else if (inp.deepks_scf || inp.deepks_out_labels || inp.deepks_bandgap || inp.deepks_v_delta)
                {
                    error = "cannot be combined with DeePKS correction or output";
                }
                else if (inp.dm_to_rho) { error = "cannot be combined with dm_to_rho"; }
                if (!error.empty())
                {
                    const std::string message = inp.assume_isolated + " " + error;
                    ModuleBase::WARNING_QUIT("ReadInput", message);
                }
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("isolated_2d_axis");
        item.domain.set_choices({"0", "1", "2"});
        item.annotation = "open lattice vector for pcc_2d and mt_2d";
        item.category = "System variables";
        item.type = "Integer";
        item.description = "For pcc_2d and mt_2d, choose 0, 1 or 2 for the first, second or third open lattice vector in LATTICE_VECTORS. The selected vector must be perpendicular to the periodic plane. Use Gamma-only sampling along it. Symmetry operations must preserve this axis up to a sign. Operations that keep its sign may only translate it by whole periods. The legacy spelling pcc_2d_axis is accepted. If both names are present, isolated_2d_axis takes precedence.";
        item.default_value = "2";
        item.set_availability("assume_isolated in [pcc_2d, mt_2d]");
        read_sync_int(input.isolated_2d_axis);
        this->add_item(item);
    }
    {
        Input_Item item("pcc_2d_axis");
        item.domain.set_choices({"0", "1", "2"});
        item.annotation = "legacy alias for isolated_2d_axis";
        item.category = "System variables";
        item.type = "Integer";
        item.description = "Legacy alias for isolated_2d_axis in pcc_2d and mt_2d. The canonical name takes precedence.";
        item.default_value = "2";
        item.set_availability("assume_isolated in [pcc_2d, mt_2d]");
        // Only the canonical item writes and broadcasts the resolved value.
        item.domain.scalar();
        item.domain.bind(AvailabilityValueKind::Integer,
                         [](const Parameter& para) { return InputValue(para.input.isolated_2d_axis); });
        item.read_value = [this](const Input_Item& item, Parameter& para) {
            if (!this->is_explicit("isolated_2d_axis"))
            {
                para.input.isolated_2d_axis = intvalue;
            }
        };
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (item.is_read() && intvalue != para.input.isolated_2d_axis)
            {
                // The warning log is not open yet during INPUT validation.
                std::cerr << "Warning: conflicting slab axes. isolated_2d_axis overrides pcc_2d_axis.\n";
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("cell_factor");
        item.annotation = "used in the construction of the pseudopotential tables";
        item.category = "System variables";
        item.type = "Real";
        item.description = "Used in the construction of the pseudopotential tables. "
                          "For cell-relax calculations, this is automatically set to 2.0.";
        item.default_value = "1.2";
        read_sync_double(input.cell_factor);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.calculation == "cell-relax" && para.input.cell_factor < 2.0)
            {
                para.input.cell_factor = 2.0; // follows QE
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("pseudo_dir");
        item.annotation = "the directory containing pseudo files";
        item.category = "Input files";
        item.type = "String";
        item.description = "The directory of pseudopotential files. This parameter is combined with the "
                          "pseudopotential filenames in the STRU file to form the complete pseudopotential file paths.";
        item.default_value = "\"\"";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            if(item.get_size() == 0)
            {
                para.input.pseudo_dir = "";
            }
            else
            {
                para.input.pseudo_dir = to_dir(strvalue);
            }
        };
        sync_string(input.pseudo_dir);
        this->add_item(item);
    }
    {
        Input_Item item("orbital_dir");
        item.annotation = "the directory containing orbital files";
        item.category = "Input files";
        item.type = "String";
        item.description = "The directory to save numerical atomic orbitals. This parameter is combined with "
                          "orbital filenames in the STRU file to form the complete orbital file paths.";
        item.default_value = "\"\"";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            if(item.get_size() == 0)
            {
                para.input.orbital_dir = "";
            }
            else
            {
                para.input.orbital_dir = to_dir(strvalue);
            }
        };
        sync_string(input.orbital_dir);
        this->add_item(item);
    }
    {
        Input_Item item("read_file_dir");
        item.annotation = "directory of files for reading";
        item.category = "Input files";
        item.type = "String";
        item.description = "Location of files, such as the electron density (chgs1.cube), required as a starting point. "
                           "Standalone LR first reads the complete chg.cube/chgs*.cube set. If unavailable, it reads "
                           "the binary density file {suffix}-CHARGE-DENSITY.restart and performs inverse FFT onto the current grid. "
                           "The stored spin count must match the requested nspin exactly. "
                           "This reads ground-state density only; it does not resume a previous calculation.";
        item.default_value = "OUT.$suffix";
        read_sync_string(input.read_file_dir);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.read_file_dir == "auto")
            {
                para.input.read_file_dir = "OUT." + para.input.suffix;
            }
            para.input.read_file_dir = to_dir(para.input.read_file_dir);
        };
        this->add_item(item);
    }
}
} // namespace ModuleIO
