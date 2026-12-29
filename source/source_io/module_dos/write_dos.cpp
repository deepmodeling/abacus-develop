#include "write_dos.h"
#include "dos_npy_header.h"
#include <exception>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include "source_base/parallel_common.h"
#include "source_base/tool_quit.h"
#include "source_io/module_output/write_notice.h"

namespace ModuleIO
{
DosOutput decode_dos_output(int mode, const std::string& basis)
{
    if (mode < 0 || mode > 8 || (mode >= 3 && basis != "pw" && basis != "lcao"))
    {
        throw std::invalid_argument("Unsupported DOS output mode for " + basis);
    }
    DosOutput output = {mode, PdosMethod::None};
    if (mode == 0) { return output; }
    if (mode >= 3)
    {
        output.format = (mode - 1) % 2 + 1;
        if (mode <= 4) { output.method = PdosMethod::Direct; }
        else if (mode <= 6) { output.method = PdosMethod::Mulliken; }
        else { output.method = PdosMethod::Lowdin; }
    }
    else if (basis == "lcao") { output.method = PdosMethod::Mulliken; }
    return output;
}

void write_dos_npy(const std::string& path, const std::vector<DosSpectrum>& spectra)
{
    const std::size_t npoints = spectra.front().size();
    const std::size_t spins = spectra.size();
    const std::string field_type = "','=f8',(" + std::to_string(spins) + ",))";
    std::string fields = "('energy_eV','=f8')";
    for (const char* name : {"dos", "dos_int", "dos_smear", "dos_smear_int"})
    {
        fields += std::string(",('") + name + field_type;
    }

    std::ofstream out;
    const std::ios_base::iostate exception_mask = std::ios::badbit | std::ios::failbit;
    out.exceptions(exception_mask);
    out.open(path, std::ios::binary | std::ios::trunc);
    write_dos_npy_header(out, fields, npoints);
    // One shared energy, followed by all spin channels of each quantity.
    const std::size_t record_width = 1 + 4 * spins;
    std::vector<double> record(record_width);
    const std::size_t bytes = record.size() * sizeof(double);
    for (std::size_t n = 0; n < npoints; ++n)
    {
        record[0] = spectra.front()[n][0];
        for (std::size_t field = 0; field < 4; ++field)
        {
            for (std::size_t is = 0; is < spins; ++is)
            {
                record[1 + field * spins + is] = spectra[is][n][1 + field];
            }
        }
        out.write(reinterpret_cast<const char*>(record.data()), bytes);
    }
    out.close();
}

void write_dos_spectra(const K_Vectors& kv, const ModuleBase::matrix& eigenvalues,
                       const ModuleBase::matrix& occupations, int nbands, int nspin,
                       double emin, double emax, double de, double sigma, int format,
                       int istep, int out_app_flag, int precision, int bndpar,
                       const std::string& directory, int rank, std::ofstream& log)
{
    const int spins = nspin == 2 ? 2 : 1;
    std::vector<DosSpectrum> spectra(spins);
    for (int is = 0; is < spins; ++is)
    {
        std::ostringstream path;
        DosSpectrum* spectrum = nullptr;
        if (format == 2) { spectrum = &spectra[is]; }
        else
        {
            path << directory << "doss" << is + 1;
            if (istep >= 0 && out_app_flag == 2) { path << "g" << istep + 1; }
            path << ".txt";
        }
        const bool calculated = cal_dos(is, path.str(), de, emax, emin, sigma,
                kv.get_nks(), kv.get_nkstot(), kv.wk, kv.isk, nbands,
                eigenvalues, occupations, istep, out_app_flag, precision,
                bndpar, kv.para_k.kpar, spectrum);
        if (format == 2 && !calculated)
        {
            ModuleBase::WARNING_QUIT("write_dos_spectra", "Cannot calculate total DOS for dos.npy");
        }
        if (format != 2 && rank == 0) { write_notice(log, "DOS", is, nspin, path.str()); }
    }
    if (format == 2)
    {
        std::string error;
        const std::string path = directory + "dos.npy";
        if (rank == 0)
        {
            try
            {
                write_dos_npy(path, spectra);
                write_notice(log, "DOS", path);
            }
            catch (const std::exception& e) { error = path + ": " + e.what(); }
        }
        Parallel_Common::bcast_string(error);
        if (!error.empty()) { ModuleBase::WARNING_QUIT("write_dos_spectra", error); }
    }
}
}
