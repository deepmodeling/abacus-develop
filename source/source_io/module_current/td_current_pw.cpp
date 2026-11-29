#include "source_io/module_current/td_current_pw.h"

#include "source_base/tool_quit.h"

#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits.h>
#include <unistd.h>

namespace ModuleIO
{
void write_current_pw(
    const pw::TDCurrentResult &current,
    const int istep,
    const int nk_per_spin,
    const bool out_current_k,
    const std::string &out_dir)
{
    // The initial endpoint starts a new series; later endpoints append.
    const std::ios::openmode mode = istep == 0 ? std::ios::out | std::ios::trunc : std::ios::app;
    // Always write the total current when this routine is enabled.
    std::string filename_tot = out_dir + "current_tot.txt";
    std::ofstream fout_tot;
    fout_tot.open(filename_tot, mode);
    if (!fout_tot)
    {
        ModuleBase::WARNING_QUIT("write_current_pw", "Cannot open " + filename_tot);
    }
    fout_tot << std::right << std::setw(6) << istep + 1 << std::scientific << std::setprecision(12);
    for (double value : current.total)
    {
        fout_tot << "  " << std::setw(19) << value;
    }
    fout_tot << std::endl;
    fout_tot.close();
    if (!fout_tot)
    {
        ModuleBase::WARNING_QUIT("write_current_pw", "Failed to write " + filename_tot);
    }

    // Optionally write the contribution from each k point.
    if (out_current_k)
    {
        for (int ik = 0; ik < static_cast<int>(current.per_k.size() / 3); ++ik)
        {
            // Use a one-based spin index in the output filename.
            int is = ik / nk_per_spin + 1;
            int k_idx = ik % nk_per_spin + 1;

            std::string filename_k = out_dir + "current_s" + std::to_string(is) + "k" + std::to_string(k_idx) + ".txt";
            std::ofstream fout_k;
            fout_k.open(filename_k, mode);
            if (!fout_k)
            {
                ModuleBase::WARNING_QUIT("write_current_pw", "Cannot open " + filename_k);
            }
            const std::int64_t offset = static_cast<std::int64_t>(ik) * 3;
            fout_k << std::right << std::setw(6) << istep + 1 << std::scientific << std::setprecision(12);
            for (int direction = 0; direction < 3; ++direction)
            {
                fout_k << "  " << std::setw(19) << current.per_k[offset + direction];
            }
            fout_k << std::endl;
            fout_k.close();
            if (!fout_k)
            {
                ModuleBase::WARNING_QUIT("write_current_pw", "Failed to write " + filename_k);
            }
        }
    }
}

void write_ion_current_pw(
    const pw::TDCurrentResult &current,
    const int &step,
    const std::string &out_dir,
    std::ostream *log)
{
    // Start both current series at the initial endpoint and append subsequent samples.
    const std::ios::openmode mode = step == 0 ? std::ios::out | std::ios::trunc : std::ios::app;
    for (int combined = 0; combined < 2; ++combined)
    {
        const std::string name = combined ? "current_eion.txt" : "current_ion.txt";
        const std::string path = out_dir + name;
        std::ofstream file(path, mode);
        if (!file)
        {
            ModuleBase::WARNING_QUIT("write_ion_current_pw", "Cannot open " + path);
        }

        if (step == 0)
        {
            std::string full_path = path;
            if (path[0] != '/')
            {
                char cwd[PATH_MAX];
                const std::size_t capacity = sizeof(cwd);
                if (getcwd(cwd, capacity) == nullptr)
                {
                    ModuleBase::WARNING_QUIT("write_ion_current_pw", "Cannot resolve the output directory.");
                }
                full_path = std::string(cwd) + "/" + path;
            }
            *log << " Write file: " << full_path << '\n';
        }

        // Both files use charge current per volume in Hartree atomic units.
        file << std::right << std::setw(6) << step + 1 << std::scientific << std::setprecision(12);
        for (int d = 0; d < 3; ++d)
        {
            const double value = current.ionic[d] + (combined ? current.total[d] : 0.0);
            file << "  " << std::setw(19) << value;
        }
        file << '\n';

        file.close();
        if (!file)
        {
            ModuleBase::WARNING_QUIT("write_ion_current_pw", "Failed to write " + path);
        }
    }
}
} // namespace ModuleIO
