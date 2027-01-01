#include "orb_io.h"
#include "source_base/parallel_common.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace
{
// Parse the complete file before any data broadcast. A failed extraction must
// never leave zero-filled radial data or an unchecked index in the output.
void read_orbital_data(std::ifstream& in, std::string& elem, double& ecut,
                       int& nr, double& dr, std::vector<int>& nzeta,
                       std::vector<std::vector<double>>& radials)
{
    if (!in.is_open()) { throw std::runtime_error("Cannot open orbital file."); }
    elem.clear();
    ecut = 0.0;
    nr = 0;
    dr = 0.0;
    nzeta.clear();
    radials.clear();
    std::string token;
    bool have_cutoff = false;
    bool have_grid = false;
    while (in >> token)
    {
        if (token == "Element")
        {
            if (!(in >> elem)) { throw std::runtime_error("Missing orbital element."); }
        }
        else if (token == "Cutoff(Ry)")
        {
            if (!(in >> ecut) || !std::isfinite(ecut) || ecut <= 0.0)
            {
                throw std::runtime_error("Invalid orbital energy cutoff.");
            }
            have_cutoff = true;
        }
        else if (token == "Lmax")
        {
            int lmax = -1;
            if (!(in >> lmax) || lmax < 0 || lmax == std::numeric_limits<int>::max() || !nzeta.empty())
            {
                throw std::runtime_error("Invalid or duplicate orbital Lmax.");
            }
            nzeta.resize(lmax + 1);
            for (int l = 0; l <= lmax; ++l)
            {
                std::string of;
                std::string label;
                if (!(in >> token >> of >> label >> nzeta[l]) || token != "Number" || of != "of" || nzeta[l] < 0)
                {
                    throw std::runtime_error("Invalid orbital count for l=" + std::to_string(l));
                }
            }
        }
        else if (token == "Mesh")
        {
            if (!(in >> nr) || nr < 2) { throw std::runtime_error("Invalid orbital radial mesh."); }
        }
        else if (token == "dr")
        {
            if (!(in >> dr) || !std::isfinite(dr) || dr <= 0.0)
            {
                throw std::runtime_error("Invalid orbital radial spacing.");
            }
            have_grid = true;
            break;
        }
    }
    if (elem.empty() || !have_cutoff || !have_grid || nr < 2 || nzeta.empty())
    {
        throw std::runtime_error("Incomplete orbital header.");
    }
    std::vector<int> offsets(nzeta.size());
    int nchi = 0;
    for (std::size_t l = 0; l < nzeta.size(); ++l)
    {
        offsets[l] = nchi;
        if (nzeta[l] > std::numeric_limits<int>::max() - nchi)
        {
            throw std::runtime_error("Orbital count overflows the supported index range.");
        }
        nchi += nzeta[l];
    }
    if (nchi == 0) { throw std::runtime_error("No radial orbitals in orbital file."); }
    radials.resize(nchi);
    for (int block = 0; block < nchi; ++block)
    {
        std::string angular;
        std::string radial_label;
        int type = -1;
        int l = -1;
        int zeta = -1;
        if (!(in >> token >> angular >> radial_label >> type >> l >> zeta)
            || token != "Type" || angular != "L" || radial_label != "N")
        {
            throw std::runtime_error("Missing or malformed orbital block " + std::to_string(block));
        }
        const std::string channel = "l=" + std::to_string(l) + ", zeta=" + std::to_string(zeta);
        if (l < 0 || l >= static_cast<int>(nzeta.size()) || zeta < 0 || zeta >= nzeta[l])
        {
            throw std::runtime_error("Invalid orbital index: " + channel);
        }
        std::vector<double>& radial = radials[offsets[l] + zeta];
        if (!radial.empty()) { throw std::runtime_error("Duplicate orbital block: " + channel); }
        radial.resize(nr);
        for (int ir = 0; ir < nr; ++ir)
        {
            if (!(in >> radial[ir]) || !std::isfinite(radial[ir]))
            {
                throw std::runtime_error("Missing or invalid radial value: " + channel + ", ir=" + std::to_string(ir));
            }
        }
    }
}
} // namespace

void ModuleIO::read_abacus_orb(std::ifstream& ifs, std::string& elem, double& ecut,
                               int& nr, double& dr, std::vector<int>& nzeta,
                               std::vector<std::vector<double>>& radials, const int rank)
{
    std::string error;
    if (rank == 0)
    {
        try { read_orbital_data(ifs, elem, ecut, nr, dr, nzeta, radials); }
        catch (const std::exception& e) { error = e.what(); }
    }
    // All ranks take the same error path before entering data broadcasts.
    Parallel_Common::bcast_string(error);
    if (!error.empty()) { ModuleBase::WARNING_QUIT("read_abacus_orb", error); }
    int shells = nzeta.size();
    int nchi = radials.size();
    Parallel_Common::bcast_string(elem);
    Parallel_Common::bcast_double(ecut);
    Parallel_Common::bcast_int(nr);
    Parallel_Common::bcast_double(dr);
    Parallel_Common::bcast_int(shells);
    Parallel_Common::bcast_int(nchi);
    if (rank != 0)
    {
        nzeta.resize(shells);
        radials.resize(nchi);
        for (std::vector<double>& radial : radials) { radial.resize(nr); }
    }
    Parallel_Common::bcast_int(nzeta.data(), shells);
    for (std::vector<double>& radial : radials)
    {
        Parallel_Common::bcast_double(radial.data(), nr);
    }
}

void ModuleIO::write_abacus_orb(std::ofstream& ofs,
                                const std::string& elem,
                                const double& ecut,
                                const int nr,
                                const double dr,
                                const std::vector<int>& nzeta,
                                const std::vector<std::vector<double>>& radials,
                                const int rank)
{
    const std::vector<std::string> spec = {"S", "P", "D", "F", "G", "H", "I", "J", "K"};

    if (rank == 0)
    {
        if (!ofs.is_open())
        {
            ModuleBase::WARNING_QUIT("AtomicRadials::write_abacus_orb", "Couldn't open orbital file.");
        }
        const int lmax = nzeta.size() - 1;

        for (int i = 0; i < 75; ++i)
        {
            ofs << "-";
        }
        ofs << std::endl;
        // left aligned
        ofs << std::left << std::setw(28) << "Element" << elem << std::endl;
        ofs << std::left << std::setw(28) << "Energy Cutoff(Ry)" << ecut << std::endl;
        // rcut .1f, not scientific
        ofs << std::left << std::setw(28) << "Radius Cutoff(a.u.)" 
            << std::fixed << std::setprecision(1) << dr * (nr - 1) << std::endl;
        ofs << std::left << std::setw(28) << "Lmax" << lmax << std::endl;
        for (int l = 0; l != nzeta.size(); ++l)
        {
            std::string title = "Number of " + spec[l] + "orbital-->";
            ofs << std::left << std::setw(28) << title << nzeta[l] << std::endl;
        }
        for (int i = 0; i < 75; ++i)
        {
            ofs << "-";
        }
        ofs << std::endl;
        ofs << "SUMMARY  END\n\n";
        ofs << std::left << std::setw(28) << "Mesh" << nr << std::endl;
        ofs << std::left << std::setw(28) << "dr" << std::fixed << std::setprecision(2) << dr << std::endl;

        int ichi = 0;
        for (int l = 0; l <= lmax; l++)
        {
            for (int izeta = 0; izeta < nzeta[l]; izeta++)
            {
                ofs << std::right << std::setw(20) << "Type"
                    << std::right << std::setw(20) << "L"
                    << std::right << std::setw(20) << "N" << std::endl;
                ofs << std::right << std::setw(20) << 0
                    << std::right << std::setw(20) << l
                    << std::right << std::setw(20) << izeta;
                for (int i = 0; i < nr; i++)
                {
                    if (i % 4 == 0)
                    {
                        ofs << std::endl;
                    }
                    ofs << std::left << std::setw(22) << std::setprecision(14) 
                        << std::scientific << radials[ichi][i];
                }
                ofs << std::endl;
                ichi++;
            }
        }
    }
    // ofs.close(); // like read_abacus_orb, who opens it, who closes it
}
