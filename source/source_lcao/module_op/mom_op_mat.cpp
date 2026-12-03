#include "mom_op_mat.h"

#include "source_base/basis_flattened_indexing.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/parallel_common.h"
#include "source_base/timer.h"
#include "source_basis/module_nao/two_center_bundle.h"
#include "source_basis/module_ao/elem_basis_idx_orb.h"
#include "source_basis/module_ao/orb_read.h"
#include "source_cell/unitcell.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_io/module_parameter/input_parameter.h"
#include "velocity_op.h"

#include "source_io/module_hs/hsr_writer.h"
#include "source_io/module_output/write_notice.h"

#include <complex>
#include <string>
#include <vector>

namespace Momentum_op
{

namespace
{

/// @brief Build the CSR filename for one momentum component.
/// @param axis        'x', 'y' or 'z'
/// @param output_dir  directory prefix (e.g. "MAT/")
/// @param istep       zero-based ionic step index
/// @param out_app_flag 0 = fixed name overwritten, 1 = fixed name appended, 2 = per-step g{step} name
std::string make_filename(const char axis,
                          const std::string& output_dir,
                          const int istep,
                          const int out_app_flag)
{
    std::string base = output_dir + "pr";
    base.push_back(axis);
    if (out_app_flag == 2 && istep >= 0)
    {
        base += "g" + std::to_string(istep + 1);
    }
    base += "_nao.csr";
    return base;
}

} // anonymous namespace

void calculate(const int istep,
               const UnitCell& ucell,
               Grid_Driver& gd,
               TwoCenterBundle& two_center_bundle,
               const Parallel_Orbitals& pv,
               const LCAO_Orbitals& orb,
               const std::string& output_dir,
               const Input_para& inp,
               const bool is_output_rank,
               std::ofstream* ofs_running)
{
    ModuleBase::TITLE("Momentum_op", "calculate");
    ModuleBase::timer::start("Momentum_op", "calculate");

    if (inp.out_mat_p.empty() || inp.out_mat_p[0] == 0)
    {
        ModuleBase::timer::end("Momentum_op", "calculate");
        return;
    }

    std::string write_error;
    if (is_output_rank)
    {
        // Assemble on rank 0 in a serial layout. A distributed HContainer owns
        // only rank-local matrix elements and cannot be written directly as the
        // complete CSR matrix.
        Parallel_Blkcyclic serial_layout;
        serial_layout.set_serial(pv.para_2d().nrglb(), pv.para_2d().ncglb());

        // --- Build the flattened basis indexing used by Velocity_op ---
        const ModuleBase::Element_Basis_Index::Range range =
            ModuleBase::Element_Basis_Index::construct_range(orb);
        const ModuleBase::Element_Basis_Index::IndexLNM hierarchy =
            ModuleBase::Element_Basis_Index::construct_index(range);
        const BasisFlattenedIndexing basis(hierarchy, ucell.iat2it, ucell.get_npol());

        // --- Construct the velocity (momentum) operator kernel ---
        Velocity_op<std::complex<double>> vel_op(
            &ucell,
            &gd,
            basis,
            serial_layout,
            orb,
            two_center_bundle.overlap_orb.get());

        // --- Compute the gradient (kinetic) term and the nonlocal commutator term.
        //     Both accumulate into the same per-component HContainer inside Velocity_op. ---
        vel_op.calculate_grad_term();
        vel_op.calculate_vcomm_r();

        // --- Write each Cartesian component ---
        const char axes[3] = {'x', 'y', 'z'};
        const std::string label[3] = {
            "Momentum operator px matrix (a.u.)",
            "Momentum operator py matrix (a.u.)",
            "Momentum operator pz matrix (a.u.)"};
        const std::string note
            = "p = -i nabla + i [V_nl, r], Hermitian operator in the local atomic basis; "
              "only the scalar (npol = 1) block is written.";

        const int precision = inp.out_mat_p.size() > 1 ? inp.out_mat_p[1] : 8;
        const int out_app_flag = inp.out_app_flag;

        for (int c = 0; c < 3; ++c)
        {
            hamilt::HContainer<std::complex<double>>* comp = vel_op.get_current_term_pointer(c);
            if (comp == nullptr)
            {
                write_error = "Velocity_op returned a null HContainer for component " + std::to_string(c);
                break;
            }

            const std::string filename = make_filename(axes[c], output_dir, istep, out_app_flag);
            const bool append = (out_app_flag == 1) && (istep > 0);
            // get_s passes istep = -1; the CSR header prints one-based step indices,
            // so normalize it to the single "first" record like the other matrices.
            const int header_istep = istep >= 0 ? istep : 0;

            const double unit_conversion = 1.0;
            const double sparse_threshold = 1e-10;
            const bool written = ModuleIO::write_hcontainer_csr(filename,
                                                                &ucell,
                                                                precision,
                                                                comp,
                                                                header_istep,
                                                                append,
                                                                0,      // ispin: spin-independent scalar block
                                                                1,      // nspin: single scalar block written
                                                                label[c],
                                                                note,
                                                                0.0,    // efermi_eV: not applicable
                                                                false,  // has_efermi
                                                                false,  // write_empty
                                                                unit_conversion,
                                                                sparse_threshold);
            if (!written)
            {
                write_error = "Failed to write momentum operator matrix file: " + filename;
                break;
            }
            if (ofs_running != nullptr)
            {
                ModuleIO::write_matrix_notice(*ofs_running, "p(R)", filename);
            }
        }
    }

    // Only rank 0 writes, but every rank must receive the same failure before
    // continuing so a disk error cannot leave ranks in inconsistent states.
    Parallel_Common::bcast_string(write_error);
    if (!write_error.empty())
    {
        ModuleBase::WARNING_QUIT("Momentum_op::calculate", write_error);
    }

    ModuleBase::timer::end("Momentum_op", "calculate");
}

} // namespace Momentum_op
