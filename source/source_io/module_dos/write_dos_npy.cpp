#include "write_dos_npy.h"
#include "dos_npy_header.h"
#include <fstream>

namespace ModuleIO
{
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
}
