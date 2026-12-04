#include "source_io/module_efield/td_efield_io.h"

#include "source_base/constants.h"
#include "source_base/fs_compat.h"
#include "source_base/tool_quit.h"
#include "source_io/module_output/write_notice.h"

#include <cstddef>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace
{

std::string field_out_path(const std::string& output_dir, const std::size_t field_index, const bool dipole)
{
    std::stringstream path;
    const char* prefix = dipole ? "dfield_" : "efield_";
    path << output_dir << prefix << field_index + 1 << ".txt";
    return path.str();
}

} // namespace

namespace ModuleIO
{

void init_efield_out(
    const std::string &output_dir,
    const elecstate::TDFieldManager &manager,
    const bool &restart,
    std::ofstream *log)
{
    // A restart continues an existing time series. A fresh calculation opens
    // every configured file with `out`, which truncates any previous series.
    if (restart)
    {
        return;
    }

    const bool dipole = manager.gauge() == 3;
    if (!manager.file_source())
    {
        const std::size_t field_count = manager.fields().size();
        for (std::size_t field_index = 0; field_index < field_count; ++field_index)
        {
            const std::string output_path = field_out_path(output_dir, field_index, dipole);
            std::ofstream output(output_path.c_str(), std::ofstream::out);
            if (!output)
            {
                ModuleBase::WARNING_QUIT(
                    "ModuleIO::init_efield_out", "Cannot prepare electric-field file " + output_path + "!");
            }
            if (dipole)
            {
                const elecstate::TDField &field = manager.fields()[field_index];
                const elecstate::PeriodicDipole *source = field.periodic_dipole();
                const int direction = field.direction() + 1;
                output << std::setprecision(17) << "# time(fs) source_dipole_moment(e*Bohr); Cartesian direction=" << direction
                       << "; source(Bohr)=" << source->position.x << " " << source->position.y << " " << source->position.z
                       << "; sigma(Bohr)=" << source->width << "; periodic_3d zero_mean_field\n";
            }
            const std::string full_path = ModuleBase::absolute_path_for_log(output_path);
            const std::string property = dipole ? "Periodic dipole moment" : "Electric-field component";
            write_notice(*log, property, full_path);
        }
    }

    const std::string output_path = output_dir + "efield_total.txt";
    std::ofstream output(output_path.c_str());
    if (!output)
    {
        ModuleBase::WARNING_QUIT("ModuleIO::init_efield_out", "Cannot prepare efield_total.txt.");
    }
    output << std::left << std::setw(10) << "# time(fs)" << std::right;
    for (const char *label : {"Ex(V/Angstrom)", "Ey(V/Angstrom)", "Ez(V/Angstrom)"})
    {
        output << "  " << std::setw(19) << label;
    }
    output << "  # ";
    if (manager.file_source())
    {
        output << "endpoint finite differences\n";
    }
    else if (dipole)
    {
        output << "periodic dipoles: zero macroscopic field\n";
    }
    else
    {
        output << "sum of analytic fields\n";
    }
    const std::string full_path = ModuleBase::absolute_path_for_log(output_path);
    write_notice(*log, "Total electric field", full_path);
}

void append_efield(const elecstate::TDFieldManager &manager, const std::string &output_dir)
{
    const double time_fs = manager.current_step() * manager.dt_ha() * ModuleBase::AU_to_FS;
    // Keep the complete time series, including zero fields outside the analytic window.
    {
        std::ofstream output((output_dir + "efield_total.txt").c_str(), std::ofstream::app);
        if (!output)
        {
            ModuleBase::WARNING_QUIT("ModuleIO::append_efield", "Cannot append efield_total.txt.");
        }
        output << std::right << std::fixed << std::setprecision(6) << std::setw(10) << time_fs;
        output << std::scientific << std::setprecision(12);
        for (int direction = 0; direction < 3; ++direction)
        {
            output << "  " << std::setw(19)
                   << manager.efield_ha()[direction] * ModuleBase::Hartree_to_eV / ModuleBase::BOHR_TO_A;
        }
        output << '\n';
    }
    if (manager.file_source())
    {
        return;
    }

    const bool dipole = manager.gauge() == 3;
    const std::vector<double>& field_values = manager.field_vals_ha();
    for (std::size_t field_index = 0; field_index < field_values.size(); ++field_index)
    {
        // Keep one file per input occurrence even when directions repeat.
        const std::string output_path = field_out_path(output_dir, field_index, dipole);
        std::ofstream output(output_path.c_str(), std::ofstream::app);
        if (!output)
        {
            ModuleBase::WARNING_QUIT(
                "ModuleIO::append_efield", "Cannot append electric-field file " + output_path + "!");
        }
        // Convert only at the user-visible output boundary: time to fs and the
        // electric field to V/Angstrom. Dipole moments are written in e*Bohr.
        const double value = dipole ? field_values[field_index]
                                    : field_values[field_index] * ModuleBase::Hartree_to_eV / ModuleBase::BOHR_TO_A;
        output << std::right << std::fixed << std::setprecision(6) << std::setw(10) << time_fs << "  " << std::scientific
               << std::setprecision(12) << std::setw(19) << value
               << std::endl;
    }
}

} // namespace ModuleIO
