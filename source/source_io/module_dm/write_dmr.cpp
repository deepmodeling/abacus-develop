#include "write_dmr.h"

#include "source_io/module_hs/hs_sparse_io_detail.h"
#include "source_io/module_output/spin_tag.h"
#include "source_io/module_output/write_notice.h"

#include "source_cell/klist.h"
#include "source_base/global_variable.h"
#include "source_base/parallel_common.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "source_hamilt/module_hcontainer/output_hcontainer.h"

#include <cmath>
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

namespace
{
constexpr char kmesh_tag[] = " | kmesh ";

// Every representative has the same fractional N*k. Raw KPT offsets alone
// would miss the half-step of an even Monkhorst-Pack mesh.
ModuleBase::Vector3<double> kmesh_shift(const K_Vectors& kv)
{
    ModuleBase::Vector3<double> shift;
    for (int i = 0; i < 3; ++i)
    {
        const double offset = std::remainder(kv.kvec_d.front()[i] * kv.nmp[i], 1.0);
        shift[i] = std::abs(offset) < 1e-10 ? 0.0 : offset;
    }
    return shift;
}
} // namespace

bool is_gamma_centered_kmesh(const K_Vectors& kv)
{
    return !kv.kvec_d.empty() && kmesh_shift(kv).norm2() == 0.0;
}

std::string dmr_restart_error(const std::string& filename, const std::array<int, 3>& period, int nspin, int spin)
{
    std::ifstream input(filename);
    if (!input)
    {
        return "Cannot open DM(R) file.";
    }
    const char invalid[] = "Missing or invalid DM(R) metadata. Regenerate with out_dmr 1.";
    std::string line;
    if (!std::getline(input, line) || !std::getline(input, line))
    {
        return invalid;
    }
    const std::size_t pos = line.find(kmesh_tag);
    if (pos == std::string::npos)
    {
        return invalid;
    }
    std::istringstream data(line.substr(pos + sizeof(kmesh_tag) - 1));
    std::array<int, 3> source;
    ModuleBase::Vector3<double> shift;
    int source_nspin = 0;
    int channels = 0;
    int index = 0;
    if (!(data >> source[0] >> source[1] >> source[2] >> shift.x >> shift.y >> shift.z >> source_nspin))
    {
        return invalid;
    }
    data >> std::ws;
    if (!data.eof() || !(input >> channels))
    {
        return invalid;
    }
    std::getline(input, line);
    if (!(input >> index))
    {
        return invalid;
    }

    if (source != period || shift.x != 0.0 || shift.y != 0.0 || shift.z != 0.0)
    {
        std::ostringstream msg;
        msg << "Incompatible k mesh. Expected " << period[0] << ' ' << period[1] << ' ' << period[2]
            << " with shift (0, 0, 0), found " << source[0] << ' ' << source[1] << ' ' << source[2]
            << " with shift (" << shift.x << ", " << shift.y << ", " << shift.z << ").";
        return msg.str();
    }
    if (source_nspin != nspin || channels != nspin || index != spin + 1)
    {
        std::ostringstream msg;
        msg << "Incompatible spin data. Expected nspin = " << nspin << ", channel " << spin + 1 << " of " << nspin
            << ", found nspin = " << source_nspin << ", channel " << index << " of " << channels << '.';
        return msg.str();
    }
    return {};
}

void check_dmr_restart(const std::string& filename, const std::array<int, 3>& period,
                       int nspin, int spin, int rank, std::ostream& log)
{
    std::string error;
    if (rank == 0)
    {
        log << " Read density matrix for EXX from " << filename << std::endl;
        error = dmr_restart_error(filename, period, nspin, spin);
    }
    Parallel_Common::bcast_string(error);
    if (!error.empty())
    {
        const std::string message = filename + ": " + error;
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
                   const K_Vectors* kv)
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
    if (kv && !kv->kvec_d.empty())
    {
        const ModuleBase::Vector3<double> shift = kmesh_shift(*kv);
        description << kmesh_tag << kv->nmp[0] << ' ' << kv->nmp[1] << ' ' << kv->nmp[2]
                    << std::setprecision(17) << ' ' << shift.x << ' ' << shift.y << ' ' << shift.z << ' ' << nspin;
    }
    // A spinor calculation stores one real DM(R) container.
    const int channels = nspin == 4 ? 1 : nspin;
    const ModuleIO::detail::CsrTextHeader header = {
        istep + 1,
        description.str(),
        channels,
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
               const std::string& dmr_dir,
               const int istep,
               const K_Vectors* kv,
               const int nspin,
               std::ofstream& ofs_running)
{
    const int channels = static_cast<int>(dmr.size());
    assert(channels > 0);
    // Mode 1 appends one frame per ionic step; the first step (istep == 0)
    // truncates the fixed file so a rerun does not keep stale records. Only
    // mode 2 embeds the step in the name.
    const bool append = (out_app_flag == 1) && (istep > 0);
    const bool numbered = (out_app_flag == 2);
    for (int ispin = 0; ispin < channels; ispin++)
    {
        const int nbasis = dmr[ispin]->get_nbasis();

        // gather the parallel matrix to serial matrix
#ifdef __MPI
        Parallel_Orbitals serialV;
        serialV.para_2d().set_serial(nbasis, nbasis);
        const int* iat2iwt = ucell->get_iat2iwt();
        serialV.set_atomic_trace(iat2iwt, ucell->nat, nbasis);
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
            write_dmr_csr(fname, ucell, precision, &dm_serial, istep, ispin, nspin, append, kv);
            ModuleIO::write_matrix_notice(ofs_running, "DM(R)", ispin, channels, fname);
        }
    }
}

} // namespace ModuleIO
