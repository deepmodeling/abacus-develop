#include "write_dmr.h"

#include "source_io/module_hs/hs_sparse_io_detail.h"
#include "source_io/module_output/spin_tag.h"
#include "source_io/module_output/write_notice.h"

#include "source_base/global_variable.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "source_hamilt/module_hcontainer/output_hcontainer.h"

#include <iomanip>
#include <sstream>

namespace ModuleIO
{
std::string dmr_gen_fname(const int out_type, const int ispin, const bool numbered, const int istep)
{
    const std::string spin_suffix = "s" + std::to_string(ispin + 1);
    if (out_type == 1)
    {
        // spa stands for sparse
        return detail::make_sparse_R_filename("dmr", spin_suffix, numbered, istep, ".csr");
    }
    else if (out_type == 2)
    {
        return detail::make_sparse_R_filename("dmr", spin_suffix, numbered, istep, ".npz");
    }
    ModuleBase::WARNING("write_dmr", "the output type of density matrix DM(R) should be csr or npz.");
    return "dmr.csr";
}

void write_dmr_csr(std::string& fname,
                   const UnitCell *ucell,
                   const int precision,
                   hamilt::HContainer<double>* dm_serial,
                   const int istep,
                   const int ispin,
                   const int nspin,
                   const bool append)
{
    // A standalone HContainer carries no k-point provenance.
    const DmrMesh unknown = {};
    write_dmr_csr(fname, ucell, precision, dm_serial, istep, ispin, nspin, append, unknown);
}

namespace
{
constexpr char mesh_tag[] = " | kmesh ";
}

bool dmr_matches_mesh(const std::string& filename, const DmrMesh& target, int spin)
{
    std::ifstream input(filename);
    std::string line;
    if (!target.gamma_centered() || !std::getline(input, line) || !std::getline(input, line))
    {
        return false;
    }
    const std::size_t pos = line.find(mesh_tag);
    if (pos == std::string::npos)
    {
        return false;
    }
    std::istringstream data(line.substr(pos + sizeof(mesh_tag) - 1));
    DmrMesh source = {};
    if (!(data >> source.period[0] >> source.period[1] >> source.period[2]
               >> source.shift[0] >> source.shift[1] >> source.shift[2] >> source.nspin))
    {
        return false;
    }
    data >> std::ws;
    if (!data.eof())
    {
        return false;
    }
    int channels = 0;
    int index = 0;
    if (!(input >> channels))
    {
        return false;
    }
    std::getline(input, line);
    return (input >> index) && index == spin + 1 && channels == target.nspin
           && source.nspin == target.nspin && source.period == target.period && source.gamma_centered();
}

void check_dmr_restart(const std::string& filename, const DmrMesh& mesh, int spin, int rank, std::ostream& log)
{
    int compatible = 1;
    if (rank == 0)
    {
        log << " Read density matrix for EXX from " << filename << std::endl;
        compatible = dmr_matches_mesh(filename, mesh, spin);
    }
    Parallel_Reduce::reduce_min(compatible);
    if (!compatible)
    {
        const std::string message = "Missing or incompatible EXX restart header in " + filename
            + ". Regenerate with out_dmr 1 using the same Gamma-centered mesh and spin setup.";
        ModuleBase::WARNING_QUIT("ModuleIO::check_dmr_restart", message);
    }
}

void write_dmr_csr(std::string& fname,
                   const UnitCell* ucell,
                   const int precision,
                   hamilt::HContainer<double>* dm_serial,
                   const int istep,
                   const int ispin,
                   const int nspin,
                   const bool append,
                   const DmrMesh& mesh)
{
    // write the head: ION step number, basis number and R loop number

    std::ofstream ofs;

    // The first written step of a run (or a single-point SCF) truncates the
    // fixed file so a rerun does not keep stale records; later steps append
    // only when the caller asks for it (mode 1).
    const bool append_now = append && (istep > 0);
    if (append_now)
    {
        ofs.open(fname, std::ios::app);
    }
    else
    {
        ofs.open(fname);
    }
    ModuleIO::detail::check_output_file_open(ofs, fname, "ModuleIO::write_dmr_csr");

    std::ostringstream description;
    description << " # print density matrix in real space DM(R)";
    if (mesh.period[0] > 0)
    {
        description << mesh_tag << mesh.period[0] << ' ' << mesh.period[1] << ' ' << mesh.period[2]
                    << std::setprecision(17) << ' ' << mesh.shift[0] << ' ' << mesh.shift[1]
                    << ' ' << mesh.shift[2] << ' ' << mesh.nspin;
    }
    const ModuleIO::detail::CsrTextHeader header = {
        istep + 1,
        description.str(),
        nspin,
        ispin + 1,
        dm_serial->get_nbasis(),
        static_cast<int>(dm_serial->size_R_loop()),
        ucell,
        std::string(),
        false,
        0.0,
        false,
        ""};
    ModuleIO::detail::write_csr_text_header(ofs, header);

    // write HR_serial to ofs
    const double unit_conversion = 1.0;
    const double sparse_threshold = 1e-10;
    hamilt::Output_HContainer<double> dmr(dm_serial, ofs, unit_conversion, sparse_threshold, precision);
    dmr.write();
    ofs.close();
}

void write_dmr(const std::vector<hamilt::HContainer<double>*> dmr,
               const UnitCell* ucell,
               const int precision,
               const Parallel_Blkcyclic& paraV,
               const int out_app_flag,
               const int* iat2iwt,
               const int nat,
               const std::string& dmr_dir,
               const int istep,
               const DmrMesh& mesh,
               std::ofstream& ofs_running)
{
    const int nspin = dmr.size();
    assert(nspin > 0);
    // Mode 1 appends one frame per ionic step; the first step (istep == 0)
    // truncates the fixed file so a rerun does not keep stale records. Only
    // mode 2 embeds the step in the name.
    const bool append = (out_app_flag == 1) && (istep > 0);
    const bool numbered = (out_app_flag == 2);
    for (int ispin = 0; ispin < nspin; ispin++)
    {
        const int nbasis = dmr[ispin]->get_nbasis();

        // gather the parallel matrix to serial matrix
#ifdef __MPI
        Parallel_Orbitals serialV;
        serialV.para_2d().set_serial(nbasis, nbasis);
        serialV.set_atomic_trace(iat2iwt, nat, nbasis);
        hamilt::HContainer<double> dm_serial(&serialV);
        hamilt::gatherParallels(*dmr[ispin], &dm_serial, 0);
#else
        hamilt::HContainer<double> dm_serial(*dmr[ispin]);
#endif

        if (GlobalV::MY_RANK == 0)
        {
            // out_type = 1, csr format;
            // out_type = 2, npz format (currently not support)
            const int out_type = 1;
            std::string fname = dmr_dir + dmr_gen_fname(out_type, ispin, numbered, istep);
            write_dmr_csr(fname, ucell, precision, &dm_serial, istep, ispin, nspin, append, mesh);
            ModuleIO::write_matrix_notice(ofs_running, "DM(R)", ispin, nspin, fname);
        }
    }
}

} // namespace ModuleIO
