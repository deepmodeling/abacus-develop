#include "chg_rhog_io.h"

#include "source_base/module_out/binstream.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/vector3.h"
#include "source_io/module_output/write_notice.h"

#include <algorithm>
#include <fstream>
#include <numeric>
#include <unistd.h>

namespace
{
inline void warn(
    std::ostream *os,
    const Parallel::ParaWorld &pw_world,
    const std::string &file,
    const std::string &desc)
{
    if (pw_world.rank() == 0 && os != nullptr)
    {
        *os << " " << file << "  warning : " << desc << std::endl;
    }
}

// Return the global FFT grid index (ixyz) of the mode if this rank owns it,
// or -1 when the mode lies outside the FFT grid or is owned by another rank.
int owned_fft_index(
    const ModulePW::PW_Basis *pw,
    const Parallel::ParaWorld &pw_world,
    const int nx,
    const int ny,
    const int nz,
    const int ix_in,
    const int iy_in,
    const int iz_in)
{
    if (ix_in <= -int((nx + 1) / 2) || ix_in >= int(nx / 2) + 1 || iy_in <= -int((ny + 1) / 2) ||
        iy_in >= int(ny / 2) + 1 || iz_in <= -int((nz + 1) / 2) || iz_in >= int(nz / 2) + 1)
    {
        // these planewaves are not used
        return -1;
    }
    int ix = ix_in;
    int iy = iy_in;
    int iz = iz_in;
    if (ix < 0)
    {
        ix += nx;
    }
    if (iy < 0)
    {
        iy += ny;
    }
    if (iz < 0)
    {
        iz += nz;
    }
    // guard against out-of-bounds access: for gamma_only grids the FFT index
    // arrays (fftixy2ip, etc.) are sized by the reduced fftnx/fftny, so a
    // wrapped index may fall outside the valid range
    if (ix >= pw->fftnx || iy >= pw->fftny)
    {
        return -1;
    }
    const int fftixy = iy + pw->fftny * ix;
    if (pw_world.rank() != pw->fftixy2ip[fftixy])
    {
        return -1;
    }
    return iz + nz * fftixy;
}

// Assign value to the local planewave with Miller indices (ix, iy, iz);
// returns false when the mode is not owned by this rank or outside the cutoff.
bool assign_local_mode(
    std::complex<double> *target,
    const int *fftixyz2ig,
    const ModulePW::PW_Basis *pw,
    const Parallel::ParaWorld &pw_world,
    const int nx,
    const int ny,
    const int nz,
    const int ix,
    const int iy,
    const int iz,
    const std::complex<double> value)
{
    const int ixyz = owned_fft_index(pw, pw_world, nx, ny, nz, ix, iy, iz);
    if (ixyz < 0)
    {
        return false;
    }
    const int ig = fftixyz2ig[ixyz];
    if (ig >= 0 && ig < pw->npw)
    {
        target[ig] = value;
        return true;
    }
    return false;
}

// Assign value to the global FFT grid used to merge gamma_mismatch reads.
bool assign_global_mode(
    std::vector<std::complex<double>> &global,
    const ModulePW::PW_Basis *pw,
    const Parallel::ParaWorld &pw_world,
    const int nx,
    const int ny,
    const int nz,
    const int ix,
    const int iy,
    const int iz,
    const std::complex<double> value)
{
    const int ixyz = owned_fft_index(pw, pw_world, nx, ny, nz, ix, iy, iz);
    if (ixyz < 0)
    {
        return false;
    }
    global[ixyz] = value;
    return true;
}

// A Nyquist component g = -n/2 is the same FFT grid point as +n/2. Only even
// n has a Nyquist endpoint; for odd n the -n/2 value is a regular mode and
// must be left untouched.
inline int canon_nyquist(const int g, const int n)
{
    return (n % 2 == 0 && g == -n / 2) ? n / 2 : g;
}
} // namespace

void module_charge::write_density_restart(
    Charge *charge,
    ModulePW::PW_Basis *pw_rhod,
    const ModuleBase::Matrix3 &reciprocal_lattice,
    const std::string &out_dir,
    const std::string &suffix,
    const int nspin,
    const bool gamma_only,
    const bool write_tau,
    const bool writer_pool,
    const Parallel::ParaWorld &pw_world,
    const bool log_write,
    std::ostream *warning,
    std::ofstream *running)
{
    const std::string prefix = out_dir + suffix;

    for (int is = 0; is < nspin; ++is)
    {
        pw_rhod->real2recip(charge->rho_save[is], charge->rhog_save[is]);
    }

    if (writer_pool)
    {
        const std::string filename = prefix + "-CHARGE-DENSITY.restart";
        const bool written =
            write_rhog(filename, gamma_only, pw_rhod, nspin, reciprocal_lattice, charge->rhog_save, pw_world, warning);
        if (written && log_write)
        {
            ModuleIO::write_notice(*running, "Charge density restart file", filename);
        }
    }

    if (write_tau)
    {
        std::vector<std::complex<double>> kin_g_space(nspin * charge->ngmc, {0.0, 0.0});
        std::vector<std::complex<double> *> kin_g;
        for (int is = 0; is < nspin; ++is)
        {
            std::complex<double> *spin_kin_g = kin_g_space.data() + is * charge->ngmc;
            kin_g.push_back(spin_kin_g);
            pw_rhod->real2recip(charge->kin_r_save[is], kin_g[is]);
        }

        if (writer_pool)
        {
            const std::string filename = prefix + "-TAU-DENSITY.restart";
            const bool written =
                write_rhog(filename, gamma_only, pw_rhod, nspin, reciprocal_lattice, kin_g.data(), pw_world, warning);
            if (written && log_write)
            {
                ModuleIO::write_notice(*running, "Kinetic energy density restart file", filename);
            }
        }
    }
}

namespace
{
bool read_rhog_impl(
    const std::string &filename,
    const ModulePW::PW_Basis *pw_rhod,
    const int nspin,
    std::complex<double> **rhog,
    const Parallel::ParaWorld &pw_world,
    std::ostream *os_warning,
    const bool require_same_spin)
{
    if (pw_rhod == nullptr)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "pw_rhod is null");
        return false;
    }
    if (rhog == nullptr)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "rhog is null");
        return false;
    }
    if (nspin != 1 && nspin != 2 && nspin != 4)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "nspin must be 1, 2, or 4");
        return false;
    }
    if (pw_rhod->nx <= 0 || pw_rhod->ny <= 0 || pw_rhod->nz <= 0)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "PW_Basis grid dimensions must be positive");
        return false;
    }

    const int nx = pw_rhod->nx;
    const int ny = pw_rhod->ny;
    const int nz = pw_rhod->nz;

    Binstream ifs;
    bool error = false;
    int gamma_only_in = 0;
    int npwtot_in = 0;
    int nspin_in = 0;
    int size = 0;
    double b1[3], b2[3], b3[3];

    if (pw_world.rank() == 0)
    {
        ifs.open(filename, "r");
        if (!ifs)
        {
            error = true;
        }
    }

    Parallel::bcast_bool(error, pw_world);

    if (error)
    {
        warn(os_warning, pw_world, "module_charge::read_rhog", "Can't open file " + filename);
        return false;
    }

    // whether the gamma_only setting of the file differs from the current run;
    // in that case the missing half sphere is filled by the Hermitian relation
    // rho(-G) = conj(rho(G)) instead of aborting the read
    bool gamma_mismatch = false;
    if (pw_world.rank() == 0)
    {
        ifs >> size >> gamma_only_in >> npwtot_in >> nspin_in >> size;
        ifs >> size >> b1[0] >> b1[1] >> b1[2] >> b2[0] >> b2[1] >> b2[2] >> b3[0] >> b3[1] >> b3[2] >> size;
        gamma_mismatch = (gamma_only_in != 0) != pw_rhod->gamma_only;
        if (npwtot_in > pw_rhod->npwtot)
        {
            warn(os_warning, pw_world, "module_charge::read_rhog", "some planewaves in file are not used");
        }
        else if (npwtot_in < pw_rhod->npwtot)
        {
            warn(os_warning, pw_world, "module_charge::read_rhog", "some planewaves in file are missing");
        }
        if ((nspin_in != 1 && nspin_in != 2 && nspin_in != 4) || nspin_in > nspin ||
            (require_same_spin && nspin_in != nspin))
        {
            warn(os_warning, pw_world, "module_charge::read_rhog", "unsupported spin channel count in restart");
            error = true;
        }
        if (nspin_in < nspin)
        {
            warn(os_warning, pw_world, "module_charge::read_rhog", "some spin channels in file are missing");
        }
    }

    Parallel::bcast_bool(error, pw_world);

    if (error)
    {
        return false;
    }

    Parallel::bcast_bool(gamma_mismatch, pw_world);
    if (gamma_mismatch)
    {
        // the restart file stores only one half sphere (gamma_only) while the
        // current run uses the other convention; the density is reconstructed
        // through rho(-G) = conj(rho(G))
        warn(
            os_warning, pw_world, "module_charge::read_rhog",
            "gamma_only read from file is inconsistent with INPUT, the missing half sphere is filled by conjugation");
    }

    Parallel::bcast_int(gamma_only_in, pw_world);
    Parallel::bcast_int(npwtot_in, pw_world);
    Parallel::bcast_int(nspin_in, pw_world);
    Parallel::bcast_double(b1, 3, pw_world);
    Parallel::bcast_double(b2, 3, pw_world);
    Parallel::bcast_double(b3, 3, pw_world);

    std::vector<int> miller(npwtot_in * 3);
    // once use ModuleBase::Vector3, it is highly bug-prone to assume the memory layout of the class.
    // The x, y and z of Vector3 will not always to be contiguous.
    // Instead, a relatively safe choice is to use std::vector, the memory layout is assumed
    // to be npwtot_in rows and 3 columns.
    if (pw_world.rank() == 0)
    {
        ifs >> size;
        for (int i = 0; i < npwtot_in; ++i) // loop over rows...
        {
            ifs >> miller[i * 3] >> miller[i * 3 + 1] >> miller[i * 3 + 2];
        }
        ifs >> size;
    }
    Parallel::bcast_int(miller.data(), miller.size(), pw_world);

    // set to zero
    for (int is = 0; is < nspin; ++is)
    {
        std::fill(rhog[is], rhog[is] + pw_rhod->npw, std::complex<double>(0.0, 0.0));
    }
    // maps ixyz tp ig
    std::vector<int> fftixyz2ig(pw_rhod->nxyz, -1); // map isz to ig.
    for (int ig = 0; ig < pw_rhod->npw; ++ig)
    {
        int isz = pw_rhod->ig2isz[ig];
        int iz = isz % nz;
        int is = isz / nz;
        int ixy = pw_rhod->is2fftixy[is];
        int ixyz = iz + nz * ixy;
        fftixyz2ig[ixyz] = ig;
    }
    std::vector<std::complex<double>> rhog_in(npwtot_in);
    for (int is = 0; is < nspin_in; ++is)
    {
        if (pw_world.rank() == 0)
        {
            ifs >> size;
            for (int i = 0; i < npwtot_in; ++i)
            {
                ifs >> rhog_in[i];
            }
            ifs >> size;
        }
        Parallel::bcast_complex(rhog_in.data(), rhog_in.size(), pw_world);

        if (!gamma_mismatch)
        {
            for (int i = 0; i < npwtot_in; ++i)
            {
                const int ix = miller[i * 3];
                const int iy = miller[i * 3 + 1];
                const int iz = miller[i * 3 + 2];
                assign_local_mode(rhog[is], fftixyz2ig.data(), pw_rhod, pw_world, nx, ny, nz, ix, iy, iz,
                                  rhog_in[i]);
            }
        }
        else
        {
            // The file stores only one half sphere; the missing half is
            // reconstructed via rho(-G) = conj(rho(G)).  G and -G may be
            // owned by different MPI ranks, and each rank only holds its own
            // local npw planewaves, so merging on the local index would make
            // the all-reduce counts disagree (or mix modes across ranks).
            // Instead every rank writes into an array indexed by the full FFT
            // grid point (nxyz is identical on all ranks), merges with a SUM
            // all-reduce, and then scatters back to the local planewaves.
            std::vector<std::complex<double>> global_rhog(pw_rhod->nxyz, std::complex<double>(0.0, 0.0));
            // A Nyquist component g = -n/2 denotes the same FFT grid point as
            // +n/2, so canonicalize the synthesized conjugate before the
            // Miller-index bounds check would reject -n/2.
            for (int i = 0; i < npwtot_in; ++i)
            {
                const int ix = miller[i * 3];
                const int iy = miller[i * 3 + 1];
                const int iz = miller[i * 3 + 2];
                const std::complex<double> value = rhog_in[i];
                assign_global_mode(global_rhog, pw_rhod, pw_world, nx, ny, nz, ix, iy, iz, value);
                if (ix != 0 || iy != 0 || iz != 0)
                {
                    const int cix = canon_nyquist(-ix, nx);
                    const int ciy = canon_nyquist(-iy, ny);
                    const int ciz = canon_nyquist(-iz, nz);
                    const std::complex<double> conj_value = std::conj(value);
                    assign_global_mode(global_rhog, pw_rhod, pw_world, nx, ny, nz, cix, ciy, ciz, conj_value);
                }
            }
#ifdef __MPI
            if (pw_world.size() > 1)
            {
                // Each FFT grid point is owned by exactly one rank, so a SUM
                // all-reduce merges the per-rank contributions without
                // double-counting.
                MPI_Allreduce(MPI_IN_PLACE, global_rhog.data(), pw_rhod->nxyz * 2,
                              MPI_DOUBLE, MPI_SUM, pw_world.comm());
            }
#endif
            // scatter the merged global grid back to the local planewaves
            for (int ig = 0; ig < pw_rhod->npw; ++ig)
            {
                const int isz = pw_rhod->ig2isz[ig];
                const int iz = isz % nz;
                const int is_stick = isz / nz;
                const int ixy = pw_rhod->is2fftixy[is_stick];
                rhog[is][ig] = global_rhog[iz + nz * ixy];
            }
        }

        if (nspin_in == 2 && nspin == 4 && is == 1)
        {
            for (int ig = 0; ig < pw_rhod->npw; ++ig)
            {
                rhog[3][ig] = rhog[1][ig];
            }
            std::fill(rhog[1], rhog[1] + pw_rhod->npw, std::complex<double>(0.0, 0.0));
            std::fill(rhog[2], rhog[2] + pw_rhod->npw, std::complex<double>(0.0, 0.0));
        }
    }

    if (pw_world.rank() == 0)
    {
        ifs.close();
    }
    return true;
}

} // namespace

bool module_charge::read_rhog(
    const std::string &filename,
    const ModulePW::PW_Basis *pw_rhod,
    const int nspin,
    std::complex<double> **rhog,
    const Parallel::ParaWorld &pw_world,
    std::ostream *os_warning)
{
    return read_rhog_impl(filename, pw_rhod, nspin, rhog, pw_world, os_warning, false);
}

bool module_charge::has_complete_charge_cubes(
    const std::string &directory, const int nspin, const Parallel::ParaWorld &world)
{
    bool complete = nspin == 1 || nspin == 2 || nspin == 4;
    if (world.rank() == 0)
    {
        for (int is = 0; is < nspin && complete; ++is)
        {
            const std::string name = nspin == 1 ? "chg.cube" : "chgs" + std::to_string(is + 1) + ".cube";
            const std::string filename = directory + name;
            complete = std::ifstream(filename).good();
        }
    }
    Parallel::bcast_bool(complete, world);
    return complete;
}

bool module_charge::read_rho_from_binary(
    const std::string &filename,
    const ModulePW::PW_Basis &rhopw,
    const int nspin,
    std::complex<double> **rhog,
    double **rho,
    const Parallel::ParaWorld &pw_world,
    std::ostream &log)
{
    if (rho == nullptr)
    {
        return false;
    }
    const bool loaded = read_rhog_impl(filename, &rhopw, nspin, rhog, pw_world, &log, true);
    if (!loaded)
    {
        return false;
    }
    for (int is = 0; is < nspin; ++is)
    {
        rhopw.recip2real(rhog[is], rho[is]);
    }
    if (pw_world.rank() == 0)
    {
        const std::string message = " Read electron density from binary file and perform inverse FFT: " + filename;
        log << message << std::endl;
        std::cout << message << std::endl;
    }
    return true;
}

bool module_charge::write_rhog(
    const std::string &fchg,
    const bool gamma_only,
    const ModulePW::PW_Basis *pw_rho,
    const int nspin,
    const ModuleBase::Matrix3 &GT,
    std::complex<double> **rhog,
    const Parallel::ParaWorld &pw_world,
    std::ostream *os_warning)
{
    if (pw_rho == nullptr)
    {
        warn(os_warning, pw_world, "module_charge::write_rhog", "pw_rho is null");
        return false;
    }
    if (rhog == nullptr)
    {
        warn(os_warning, pw_world, "module_charge::write_rhog", "rhog is null");
        return false;
    }
    if (nspin != 1 && nspin != 2 && nspin != 4)
    {
        warn(os_warning, pw_world, "module_charge::write_rhog", "nspin must be 1, 2, or 4");
        return false;
    }

    // only rank 0 in the domain writes the header; all ranks cooperate
    // on sequential writes synchronized by barriers.
    const int irank = pw_world.rank();
    const int nrank = pw_world.size();

    // write the header (by rank 0): gamma_only, ngm_g, nspin
    int size = 3;
    int ngm_g = pw_rho->npwtot;
    int gam = gamma_only;
    int nsp = nspin;

    std::ofstream ofs;
    Parallel::barrier(pw_world);

    if (irank == 0)
    {
        ofs.open(fchg, std::ios::binary);
        if (!ofs)
        {
            warn(os_warning, pw_world, "module_charge::write_rhog", "File I/O failure: cannot open file " + fchg);
            return false;
        }
        ofs.write(reinterpret_cast<char *>(&size), sizeof(size));
        ofs.write(reinterpret_cast<char *>(&gam), sizeof(gam));
        ofs.write(reinterpret_cast<char *>(&ngm_g), sizeof(ngm_g));
        ofs.write(reinterpret_cast<char *>(&nsp), sizeof(nsp));
        ofs.write(reinterpret_cast<char *>(&size), sizeof(size));
        // write the lattice vectors
        std::vector<double> b = {GT.e11, GT.e12, GT.e13, GT.e21, GT.e22, GT.e23, GT.e31, GT.e32, GT.e33};
        size = 9;
        ofs.write(reinterpret_cast<char *>(&size), sizeof(size));
        for (int i = 0; i < 9; ++i)
        {
            ofs.write(reinterpret_cast<char *>(&b[i]), sizeof(b[i]));
        }
        ofs.write(reinterpret_cast<char *>(&size), sizeof(size));
        ofs.close();
    }
    Parallel::barrier(pw_world);
    Parallel::barrier(pw_world);

    // write the G-vectors in Miller indices
    size = 3 * ngm_g;
    if (irank == 0)
    {
        ofs.open(fchg, std::ios::binary | std::ios::app);
        ofs.write(reinterpret_cast<char *>(&size), sizeof(size));
        ofs.close();
    }
    Parallel::barrier(pw_world);

    for (int i = 0; i < nrank; ++i)
    {
        if (i == irank)
        {
            ofs.open(fchg, std::ios::binary | std::ios::app);
            for (int ig = 0; ig < pw_rho->npw; ++ig)
            {
                const ModuleBase::Vector3<double> g = pw_rho->gdirect[ig];
                std::vector<int> miller = {int(g.x), int(g.y), int(g.z)};
                ofs.write(reinterpret_cast<char *>(&miller[0]), sizeof(miller[0]));
                ofs.write(reinterpret_cast<char *>(&miller[1]), sizeof(miller[1]));
                ofs.write(reinterpret_cast<char *>(&miller[2]), sizeof(miller[2]));
            }
            ofs.close();
        }
        Parallel::barrier(pw_world);
    }

    if (irank == 0)
    {
        ofs.open(fchg, std::ios::binary | std::ios::app);
        ofs.write(reinterpret_cast<char *>(&size), sizeof(size));
        ofs.close();
    }
    Parallel::barrier(pw_world);

    // write the rho(G) values
    std::complex<double> sum_check;
    size = ngm_g;
    for (int ispin = 0; ispin < nspin; ++ispin)
    {
        if (irank == 0)
        {
            ofs.open(fchg, std::ios::binary | std::ios::app);
            ofs.write(reinterpret_cast<char *>(&size), sizeof(size));
            ofs.close();
        }
        Parallel::barrier(pw_world);

        for (int i = 0; i < nrank; ++i)
        {
            if (i == irank)
            {
                ofs.open(fchg, std::ios::binary | std::ios::app);
                sum_check = 0.0;
                for (int ig = 0; ig < pw_rho->npw; ++ig)
                {
                    sum_check += rhog[ispin][ig];
                    ofs.write(reinterpret_cast<char *>(&rhog[ispin][ig]), sizeof(rhog[ispin][ig]));
                }
                ofs.close();
            }
            Parallel::barrier(pw_world);
        }

        if (irank == 0)
        {
            ofs.open(fchg, std::ios::binary | std::ios::app);
            ofs.write(reinterpret_cast<char *>(&size), sizeof(size));
            ofs.close();
        }
        Parallel::barrier(pw_world);
    }
    return true;
}

// self-consistency test with the following python code
// import numpy as np

// with open("rhog_read.txt") as f:
//     read = f.readlines()

// with open("rhog_write.txt") as f:
//     write = f.readlines()

// # convert c++ stype complex number (a,b) to python complex
// def to_complex(s):
//     a, b = s.replace("(", "").replace(")", "").split(",")
//     return complex(float(a), float(b))

// read = [[to_complex(rhog) for rhog in spin.strip().split()] for spin in read]
// write = [[to_complex(rhog) for rhog in spin.strip().split()] for spin in write]

// diff = np.array(read) - np.array(write)
// print(np.max(np.abs(diff)))
// test system: integrated test 118_PW_CHG_BINARY
// yielding error 5.290000000000175e-11
