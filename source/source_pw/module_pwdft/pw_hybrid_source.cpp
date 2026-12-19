#include "pw_hybrid_source.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <dirent.h>
#include <fstream>
#include <istream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace
{
template <typename T>
void read_binary(std::istream &in, T &value)
{
    in.read(reinterpret_cast<char *>(&value), sizeof(T));
    if (!in)
    {
        throw std::runtime_error("Missing or truncated EXX source wavefunction");
    }
}
} // namespace

pw::ExxSourceHeader pw::read_exx_source_header(std::istream &in, int npol)
{
    ExxSourceHeader header{};
    int record = 0;
    read_binary(in, record);
    if (record != 72)
    {
        throw std::runtime_error("Invalid EXX source wavefunction header");
    }
    read_binary(in, header.ik);
    read_binary(in, header.nks);
    for (double &coordinate : header.kvec_c)
    {
        read_binary(in, coordinate);
        if (!std::isfinite(coordinate))
        {
            throw std::runtime_error("Invalid EXX source wavefunction k point");
        }
    }
    read_binary(in, header.weight);
    read_binary(in, header.npw);
    read_binary(in, header.nbands);
    read_binary(in, header.ecutwfc);
    read_binary(in, header.lat0);
    read_binary(in, header.tpiba);
    read_binary(in, record);
    if (record != 72 || header.ik <= 0 || header.nks < header.ik || header.nks > 100000 || header.nbands <= 0 ||
        header.nbands > 100000 || header.npw <= 0 || !std::isfinite(header.weight) || header.weight <= 0 ||
        !std::isfinite(header.ecutwfc) || header.ecutwfc <= 0 || !std::isfinite(header.lat0) || header.lat0 <= 0 ||
        !std::isfinite(header.tpiba) || header.tpiba <= 0)
    {
        throw std::runtime_error("Invalid EXX source wavefunction dimensions or metadata");
    }
    // Two 72-byte records, a Miller-index record, and complex<double> band records.
    const long long expected_bytes = 160LL + 8 + 12LL * header.npw + header.nbands * (8LL + 16LL * npol * header.npw);
    in.seekg(0, std::ios::end);
    if (!in || in.tellg() != expected_bytes)
    {
        throw std::runtime_error("Truncated or invalid EXX source wavefunction size");
    }
    return header;
}

void pw::read_exx_source_occupations(
    std::istream &in,
    const std::vector<ExxSourceHeader> &headers,
    int nspin,
    const std::string &smearing,
    ModuleBase::matrix &weights)
{
    const int spin_mult = nspin == 2 ? 2 : 1;
    const int nks = headers.size();
    if (nks == 0 || nks % spin_mult != 0)
    {
        throw std::runtime_error("Invalid EXX source spin dimensions");
    }
    const int nq = nks / spin_mult;
    const int nbands = headers.front().nbands;
    if (static_cast<long long>(nks) * nbands > 100000000)
    {
        throw std::runtime_error("Invalid EXX source occupation dimensions");
    }
    std::string line;
    int saved_spin = 0;
    bool spin_found = false;
    // The header may carry provenance comments and the ionic-step marker before
    // the "Spin number" line, so scan until the spin line is located.
    while (std::getline(in, line))
    {
        if (std::sscanf(line.c_str(), " Spin number %d", &saved_spin) == 1)
        {
            spin_found = true;
            break;
        }
        if (line.find(" spin=") != std::string::npos)
        {
            break;
        }
    }
    if (!spin_found || saved_spin != nspin)
    {
        throw std::runtime_error("Missing or incompatible EXX source eig_occ.txt");
    }
    weights.create(nks, nbands);
    // Methfessel-Paxton can overshoot both limits. Cold smearing can overshoot only the upper one.
    const bool mp = smearing == "mp" || smearing == "mp2";
    const bool cold = smearing == "mv" || smearing == "cold" || smearing == "marzari-vanderbilt";
    double total_weight = 0.0;
    for (int iq = 0; iq < nks; ++iq)
    {
        const pw::ExxSourceHeader &header = headers[iq];
        do
        {
            if (!std::getline(in, line))
            {
                throw std::runtime_error("Truncated EXX source eig_occ.txt");
            }
        } while (line.find_first_not_of(" \t\r") == std::string::npos);
        int spin = 0;
        int index = 0;
        int total = 0;
        int npw = 0;
        double q[3] = {};
        const int fields = std::sscanf(
            line.c_str(), " spin=%d k-point=%d/%d Cartesian=%lf %lf %lf (%d plane wave)", &spin, &index, &total, &q[0],
            &q[1], &q[2], &npw);
        if (fields != 7 || spin != iq / nq + 1 || index != iq % nq + 1 || total != nq || npw != header.npw ||
            header.ik != iq + 1 || header.nks != nks || header.nbands != nbands)
        {
            throw std::runtime_error("EXX source wavefunctions and eig_occ.txt dimensions differ");
        }
        if (iq < nq)
        {
            total_weight += header.weight;
        }
        else
        {
            const ExxSourceHeader &up = headers[iq - nq];
            if (header.weight != up.weight || !std::equal(header.kvec_c, header.kvec_c + 3, up.kvec_c))
            {
                throw std::runtime_error("EXX source spin channels must use the same q points and weights");
            }
        }
        for (int axis = 0; axis < 3; ++axis)
        {
            // eig_occ.txt prints Cartesian coordinates with at least eight significant digits.
            const double tolerance = 5e-8 * std::max(1.0, std::abs(header.kvec_c[axis]));
            if (!std::isfinite(q[axis]) || std::abs(q[axis] - header.kvec_c[axis]) > tolerance)
            {
                throw std::runtime_error("EXX source eig_occ.txt k point differs from wavefunction");
            }
        }
        for (int ib = 0; ib < nbands; ++ib)
        {
            std::getline(in, line);
            std::istringstream band(line);
            double energy = 0;
            band >> index >> energy >> weights(iq, ib);
            const bool parsed = static_cast<bool>(band);
            std::string extra;
            const bool trailing = static_cast<bool>(band >> extra);
            if (!parsed || trailing || index != ib + 1 || !std::isfinite(energy) || !std::isfinite(weights(iq, ib)))
            {
                throw std::runtime_error("Invalid EXX source occupation in eig_occ.txt");
            }
            if (!mp && (weights(iq, ib) < 0 || (!cold && weights(iq, ib) > header.weight + 1e-10)))
            {
                throw std::runtime_error(
                    "Invalid EXX source occupation at k point " + std::to_string(iq + 1) + ", band " +
                    std::to_string(ib + 1) + ". Check smearing_method in the source INPUT.info.");
            }
        }
    }
    if (std::abs(total_weight - (nspin == 1 ? 2.0 : 1.0)) > 1e-10)
    {
        throw std::runtime_error("EXX source k-point weights are not normalized");
    }
    in >> std::ws;
    if (!in.eof())
    {
        throw std::runtime_error("Unexpected trailing EXX source eig_occ.txt data; use a single SCF snapshot");
    }
}

int pw::open_exx_occ(const std::string &directory, int out_app_flag, std::ifstream *in)
{
    int selected = 0;
    std::string filename;
    if (out_app_flag == 0 || out_app_flag == 1)
    {
        filename = "eig_occ.txt";
    }
    else
    {
        DIR *dir = opendir(directory.c_str());
        if (dir == nullptr)
        {
            throw std::runtime_error("Cannot open EXX source directory " + directory);
        }
        while (const dirent *entry = readdir(dir))
        {
            int step = 0;
            const std::string name = entry->d_name;
            const bool fixed = out_app_flag < 0 && name == "eig_occ.txt";
            if (!fixed && (std::sscanf(entry->d_name, "eig_occg%d", &step) != 1 || step <= 0 ||
                              name != "eig_occg" + std::to_string(step) + ".txt"))
            {
                continue;
            }
            if (!filename.empty())
            {
                closedir(dir);
                throw std::runtime_error(
                    "Ambiguous EXX source occupations in " + directory + ". Keep only one source configuration.");
            }
            filename = name;
            selected = step;
        }
        closedir(dir);
        if (filename.empty())
        {
            throw std::runtime_error("Missing EXX source occupations in " + directory);
        }
    }
    in->open(directory + filename);
    if (!in->is_open())
    {
        throw std::runtime_error("Cannot open EXX source occupations " + directory + filename);
    }
    return selected;
}

int pw::read_occ_iter(std::istream &in)
{
    std::string line;
    while (in.peek() == '#' && std::getline(in, line))
    {
        int iter = 0;
        if (std::sscanf(line.c_str(), "# Iteration %d", &iter) == 1 && iter > 0)
        {
            return iter;
        }
    }
    throw std::runtime_error("Missing or invalid # Iteration in numbered EXX occupation file");
}
