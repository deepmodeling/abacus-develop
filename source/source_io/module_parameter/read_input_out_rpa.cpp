#include "source_base/formatter.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"

namespace ModuleIO
{

void ReadInput::item_output_rpa()
{
    {
        Input_Item item("rpa");
        item.annotation = "true:generate output files used in rpa calculation; "
                          "false:(default)";
        item.category = "Output information";
        item.type = "Boolean";
        item.description = "Generate output files used in rpa calculations."
                          "\n\n[NOTE] If symmetry is set to 1, additional files containing the necessary information for "
                          "exploiting symmetry in the subsequent rpa calculation will be output: "
                          "irreducible_sector.txt, symrot_k.txt and symrot_R.txt.";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.rpa);
        this->add_item(item);
    }
    {
        Input_Item item("rpa_out_vel");
        item.annotation = "whether to output velocity matrix for librpa";
        item.category = "Output information";
        item.type = "Boolean";
        item.description = " Velocity matrix in KS basis (in unit of eV *Angstrom). Loop layer: spin -> k -> direction -> KS_basis1 -> KS_basis2.";
        item.default_value = "False";
        item.unit = "eV * A";
        item.set_availability("basis_type==lcao");
        read_sync_bool(input.rpa_out_vel);
        this->add_item(item);
    }
    {
        Input_Item item("rpa_outdir");
        item.annotation = "output directory for librpa";
        item.category = "Output information";
        item.type = "String";
        item.description = "The directory to save files for LibRPA. By default the files are written "
                          "to the librpa directory of the ABACUS output directory (OUT.<suffix>/librpa/).";
        item.default_value = "\"\"";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_string(input.rpa_outdir);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            // An empty value selects the librpa directory of the output directory.
            if (para.input.rpa_outdir.empty())
            {
                para.input.rpa_outdir = "OUT." + para.input.suffix + "/librpa";
            }
            para.input.rpa_outdir = to_dir(para.input.rpa_outdir);
        };
        this->add_item(item);
    }
    {
        Input_Item item("out_librpa_ver");
        item.domain.set_choices({"0", "1"});
        item.annotation = "LibRPA output reader version";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Select the LibRPA file protocol: 0 for legacy text output and 1 for reader-v1 output. Reader-v1 supports symmetry-reduced Monkhorst-Pack grids and requires a uniform Monkhorst-Pack KPT grid.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_int(input.out_librpa_ver);
        this->add_item(item);
    }
    {
        Input_Item item("out_librpa_2d_coulomb_method");
        item.domain.set_choices({"ewald", "direct_mixed_fourier"});
        item.annotation = "reader-v1 full Coulomb kernel of a slab";
        item.category = "Output information";
        item.type = "String";
        item.description = "Select the reader-v1 full Coulomb output of a slab: ewald uses the "
                          "strict-2D Ewald sums, direct_mixed_fourier uses a direct mixed-Fourier "
                          "evaluation with its own convergence controls. "
                          "direct_mixed_fourier requires rpa 1, out_librpa_ver 1, exx_ewald_dim 2 and "
                          "exx_singularity_correction massidda. The slab has to lie in the xy plane "
                          "with a Gamma-centered Monkhorst-Pack mesh. Mixed Coulomb kernels and "
                          "out_ri_cv are not supported by this output.";
        item.default_value = "ewald";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_string(input.out_librpa_2d_coulomb_method);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_librpa_2d_coulomb_method != "direct_mixed_fourier")
            {
                return;
            }
            if (!para.input.rpa)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "out_librpa_2d_coulomb_method=direct_mixed_fourier needs rpa=1");
            }
            if (para.input.out_librpa_ver != 1 || para.input.exx_ewald_dim != 2)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "out_librpa_2d_coulomb_method=direct_mixed_fourier needs "
                                         "out_librpa_ver=1 and exx_ewald_dim=2");
            }
            if (para.input.out_ri_cv)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "out_librpa_2d_coulomb_method=direct_mixed_fourier is "
                                         "incompatible with out_ri_cv");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("out_librpa_2d_direct_ecut");
        item.annotation = "reciprocal cutoff of the direct mixed-Fourier 2D Coulomb output";
        item.category = "Output information";
        item.type = "Real";
        item.description = "Reciprocal cutoff in Ry of the direct mixed-Fourier slab Coulomb output. "
                          "It sets both the in-plane G-vector sphere and the kz integration limit, "
                          "and must be converged for each auxiliary basis.";
        item.default_value = "0";
        item.unit = "Ry";
        item.set_availability("basis_type==lcao");
        read_sync_double(input.out_librpa_2d_direct_ecut);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_librpa_2d_coulomb_method == "direct_mixed_fourier"
                && !(para.input.out_librpa_2d_direct_ecut > 0.0))
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "out_librpa_2d_coulomb_method=direct_mixed_fourier needs "
                                         "a positive out_librpa_2d_direct_ecut");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("out_librpa_2d_direct_kz_order");
        item.annotation = "kz quadrature order of the direct mixed-Fourier 2D Coulomb output";
        item.category = "Output information";
        item.type = "Integer";
        item.description = "Positive transformed-kz Gauss-Legendre order of the direct mixed-Fourier "
                          "slab Coulomb output. It must be converged independently of the reciprocal cutoff.";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("basis_type==lcao");
        read_sync_int(input.out_librpa_2d_direct_kz_order);
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (para.input.out_librpa_2d_coulomb_method == "direct_mixed_fourier"
                && para.input.out_librpa_2d_direct_kz_order <= 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         "out_librpa_2d_coulomb_method=direct_mixed_fourier needs "
                                         "a positive out_librpa_2d_direct_kz_order");
            }
        };
        this->add_item(item);
    }
}
} // namespace ModuleIO
