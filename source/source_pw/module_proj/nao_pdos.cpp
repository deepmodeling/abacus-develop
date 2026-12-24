#include "nao_pdos.h"

#include "source_base/constants.h"
#include "source_base/fs_compat.h"
#include "source_base/tool_quit.h"

#include <cmath>
#include <iostream>

namespace
{
// A checked reader is needed here: malformed radial indices must be diagnosed
// before indexing the arrays, and missing values must never become zeros.
void read_radials(const std::string& path, std::vector<double>& rgrid,
                  std::vector<int>& nzeta, std::vector<std::vector<double>>& radials)
{
    std::ifstream in(path.c_str());
    if (!in)
    {
        ModuleBase::WARNING_QUIT("NaoPdos", "Cannot open orbital file: " + path);
    }
    std::string token;
    int nr = 0;
    double dr = 0.0;
    bool grid_found = false;
    while (in >> token)
    {
        if (token == "Lmax")
        {
            int lmax = -1;
            if (!(in >> lmax) || lmax < 0 || lmax > 8)
            {
                ModuleBase::WARNING_QUIT("NaoPdos", "Invalid Lmax in " + path);
            }
            nzeta.resize(lmax + 1);
            for (int l = 0; l <= lmax; ++l)
            {
                if (!(in >> token >> token >> token >> nzeta[l]) || nzeta[l] < 0)
                {
                    ModuleBase::WARNING_QUIT("NaoPdos", "Invalid orbital counts in " + path);
                }
            }
        }
        else if (token == "Mesh")
        {
            if (!(in >> nr) || nr < 2)
            {
                ModuleBase::WARNING_QUIT("NaoPdos", "Invalid radial mesh in " + path);
            }
        }
        else if (token == "dr")
        {
            if (!(in >> dr) || !std::isfinite(dr) || dr <= 0.0)
            {
                ModuleBase::WARNING_QUIT("NaoPdos", "Invalid radial spacing in " + path);
            }
            grid_found = true;
            break;
        }
    }
    if (!grid_found || nr < 2 || nzeta.empty())
    {
        ModuleBase::WARNING_QUIT("NaoPdos", "Incomplete orbital header in " + path);
    }
    std::vector<int> offsets(nzeta.size());
    int nradials = 0;
    for (size_t l = 0; l < nzeta.size(); ++l)
    {
        offsets[l] = nradials;
        nradials += nzeta[l];
    }
    if (nradials == 0)
    {
        ModuleBase::WARNING_QUIT("NaoPdos", "No atomic orbitals in " + path);
    }
    radials.resize(nradials);
    for (int irad = 0; irad < nradials; ++irad)
    {
        int itype = -1;
        int l = -1;
        int zeta = -1;
        if (!(in >> token) || token != "Type" || !(in >> token) || token != "L"
            || !(in >> token) || token != "N" || !(in >> itype >> l >> zeta)
            || l < 0 || l >= static_cast<int>(nzeta.size()) || zeta < 0 || zeta >= nzeta[l])
        {
            ModuleBase::WARNING_QUIT("NaoPdos", "Invalid orbital block in " + path);
        }
        std::vector<double>& radial = radials[offsets[l] + zeta];
        if (!radial.empty())
        {
            ModuleBase::WARNING_QUIT("NaoPdos", "Duplicate orbital block in " + path);
        }
        radial.resize(nr);
        for (int ir = 0; ir < nr; ++ir)
        {
            if (!(in >> radial[ir]) || !std::isfinite(radial[ir]))
            {
                ModuleBase::WARNING_QUIT("NaoPdos", "Missing or invalid radial value in " + path);
            }
        }
    }
    rgrid.resize(nr);
    for (int ir = 0; ir < nr; ++ir)
    {
        rgrid[ir] = ir * dr;
    }
}
} // namespace

void projectors::NaoPdos::build(const UnitCell& cell, const std::string& orbital_dir,
                               double qmax, double dq, int rank, std::ofstream& log)
{
    radial_.clear();
    channels_.clear();
    orbitals_.clear();
    radial_.resize(cell.ntype);
    channels_.resize(cell.ntype, 0);
    const int nq = static_cast<int>(std::ceil(qmax / dq)) + 4;
    int iat = 0;
    for (int it = 0; it < cell.ntype; ++it)
    {
        if (cell.orbital_fn[it].empty())
        {
            ModuleBase::WARNING_QUIT("NaoPdos", "PW PDOS requires NUMERICAL_ORBITAL files in STRU.");
        }
        const std::string filename = orbital_dir + cell.orbital_fn[it];
        const std::string path = ModuleBase::absolute_path_for_log(filename);
        std::vector<double> rgrid;
        std::vector<int> nzeta;
        std::vector<std::vector<double>> radials;
        read_radials(path, rgrid, nzeta, radials);
        if (rank == 0)
        {
            std::cout << " Read PW PDOS orbitals from file: " << path << std::endl;
            log << " Read PW PDOS orbitals from file: " << path << std::endl;
        }
        std::vector<int> angular_momenta;
        for (int l = 0; l < static_cast<int>(nzeta.size()); ++l)
        {
            for (int iz = 0; iz < nzeta[l]; ++iz)
            {
                angular_momenta.push_back(l);
                channels_[it] += 2 * l + 1;
            }
        }
        radial_[it].reset(new RadialProjection::RadialProjector);
        radial_[it]->build_sbt_tab(rgrid, radials, angular_momenta, nq, dq);
        for (int ia = 0; ia < cell.atoms[it].na; ++ia)
        {
            for (int l = 0; l < static_cast<int>(nzeta.size()); ++l)
            {
                for (int iz = 0; iz < nzeta[l]; ++iz)
                {
                    for (int m = 0; m < 2 * l + 1; ++m)
                    {
                        const PdosOrbital orbital = {iat, it, l, iz, m};
                        orbitals_.push_back(orbital);
                    }
                }
            }
            ++iat;
        }
    }
}

std::vector<std::complex<double>> projectors::NaoPdos::evaluate(
    const UnitCell& cell, const std::vector<ModuleBase::Vector3<double>>& gk)
{
    const int npw = gk.size();
    std::vector<std::complex<double>> phi(orbitals_.size() * npw);
    // A pool rank can own no G vectors at a particular k point.
    if (npw == 0) { return phi; }
    size_t column = 0;
    for (int it = 0; it < cell.ntype; ++it)
    {
        std::vector<std::complex<double>> centered;
        radial_[it]->sbtft(gk, centered, 'r', cell.omega, cell.tpiba);
        for (int ia = 0; ia < cell.atoms[it].na; ++ia)
        {
            std::vector<std::complex<double>> phases(npw);
            for (int ig = 0; ig < npw; ++ig)
            {
                const double angle = -ModuleBase::TWO_PI * (gk[ig] * cell.atoms[it].tau[ia]);
                phases[ig] = std::complex<double>(std::cos(angle), std::sin(angle));
            }
            for (int ic = 0; ic < channels_[it]; ++ic)
            {
                for (int ig = 0; ig < npw; ++ig)
                {
                    phi[column * npw + ig] = centered[ic * npw + ig] * phases[ig];
                }
                ++column;
            }
        }
    }
    return phi;
}
