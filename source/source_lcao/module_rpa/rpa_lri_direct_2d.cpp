#include "exx_lri.h"
#include "rpa_lri.h"
#include "rpa_lri_detail.h"
#include "source_io/module_parameter/input_parameter.h"
#include "exx_abfs_ctor_orbs.h"

#include "source_lcao/module_ri/direct_2d_coulomb.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
struct DirectBlock
{
    int pair_index = 0;
    int I = 0;
    int J = 0;
    std::int64_t offset = 0;
};

std::vector<DirectBlock> make_blocks(const std::vector<int>& atom_naux, const int rank, const int nproc)
{
    if (nproc <= 0 || rank < 0 || rank >= nproc)
    {
        throw std::runtime_error("Direct mixed-Fourier Coulomb output received invalid MPI rank metadata.");
    }
    std::vector<DirectBlock> blocks;
    const std::size_t natoms = atom_naux.size();
    for (std::size_t I = 0; I < natoms; ++I)
    {
        for (std::size_t J = I; J < natoms; ++J)
        {
            const std::size_t pair_index = RpaLriDetail::coulomb_atom_pair_index(I, J, natoms);
            // LibRPA assembles one dense matrix from the reader-v1 files of all
            // ranks and rejects a pair block that appears in more than one file.
            if (static_cast<int>(pair_index % static_cast<std::size_t>(nproc)) != rank)
            {
                continue;
            }
            if (pair_index > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
            {
                throw std::runtime_error("Direct mixed-Fourier Coulomb atom-pair index exceeds int32 range.");
            }
            DirectBlock block;
            block.pair_index = static_cast<std::int32_t>(pair_index);
            block.I = static_cast<int>(I);
            block.J = static_cast<int>(J);
            blocks.push_back(block);
        }
    }
    std::sort(blocks.begin(), blocks.end(), [](const DirectBlock& lhs, const DirectBlock& rhs) {
        return lhs.pair_index < rhs.pair_index;
    });
    return blocks;
}

/// Write the rank's share of the dense direct matrix in exactly the reader-v1
/// Coulomb layout used by RPA_LRI::out_coulomb_k_v1, so both methods produce
/// interchangeable files. Every upper-triangular atom pair is owned by one rank.
void write_direct_v1(const Direct2dCoulomb::QResult& q_result,
                     const std::string& outdir,
                     const int rank,
                     const int nproc,
                     std::ofstream& log)
{
    const Direct2dCoulomb::DenseMatrix& matrix = q_result.result.matrix;
    const std::vector<int>& atom_naux = q_result.atom_naux;
    const std::size_t naux = std::size_t(RpaLriDetail::sum_int_vector(atom_naux));
    if (naux != matrix.dimension || matrix.values.size() != naux * naux)
    {
        throw std::runtime_error("Direct mixed-Fourier Coulomb matrix size is inconsistent with the auxiliary basis.");
    }
    std::vector<DirectBlock> blocks = make_blocks(atom_naux, rank, nproc);
    const std::int64_t nblocks = static_cast<std::int64_t>(blocks.size());
    const std::int64_t header_size
        = static_cast<std::int64_t>(6 * sizeof(std::int32_t))
          + static_cast<std::int64_t>(atom_naux.size() * sizeof(std::int32_t))
          + nblocks * static_cast<std::int64_t>(sizeof(std::int32_t) + sizeof(std::int64_t));
    std::int64_t offset = header_size;
    std::vector<std::size_t> begins(atom_naux.size(), 0);
    for (std::size_t atom = 1; atom < atom_naux.size(); ++atom)
    {
        begins[atom] = begins[atom - 1] + static_cast<std::size_t>(atom_naux[atom - 1]);
    }
    for (DirectBlock& block : blocks)
    {
        block.offset = offset;
        const unsigned long long values = RpaLriDetail::checked_mul_u64(
            static_cast<unsigned long long>(atom_naux[static_cast<std::size_t>(block.I)]),
            static_cast<unsigned long long>(atom_naux[static_cast<std::size_t>(block.J)]),
            "Direct mixed-Fourier Coulomb block size");
        offset += RpaLriDetail::checked_i64_from_u64(
            RpaLriDetail::checked_mul_u64(values,
                                          static_cast<unsigned long long>(sizeof(std::complex<double>)),
                                          "Direct mixed-Fourier Coulomb block size"),
            "Direct mixed-Fourier Coulomb block size");
    }

    std::stringstream name;
    name << "V_full_" << q_result.iq << "_r" << rank << ".dat";
    const std::string out_name = outdir + name.str();
    std::ofstream ofs(out_name.c_str(), std::ios::out | std::ios::binary | std::ios::trunc);
    if (!ofs.good())
    {
        throw std::runtime_error("Failed to open " + out_name);
    }
    const std::int32_t marker = RpaLriDetail::LIBRPA_COULOMB_V1_MARKER;
    const std::int32_t iq = q_result.iq;
    const std::int32_t naux_i32 = RpaLriDetail::checked_i32_from_size(naux, "Direct mixed-Fourier Coulomb naux");
    const std::int32_t value_flag = RpaLriDetail::LIBRPA_COULOMB_V1_COMPLEX_FLAG;
    const std::int32_t natom = RpaLriDetail::checked_i32_from_size(atom_naux.size(), "Direct mixed-Fourier Coulomb natom");
    const std::int32_t nblock_i32 = RpaLriDetail::checked_i32_from_size(blocks.size(), "Direct mixed-Fourier Coulomb nblocks");
    RpaLriDetail::write_scalar(ofs, marker, out_name);
    RpaLriDetail::write_scalar(ofs, iq, out_name);
    RpaLriDetail::write_scalar(ofs, naux_i32, out_name);
    RpaLriDetail::write_scalar(ofs, value_flag, out_name);
    RpaLriDetail::write_scalar(ofs, natom, out_name);
    RpaLriDetail::write_scalar(ofs, nblock_i32, out_name);
    for (const int count : atom_naux)
    {
        const std::int32_t count_i32 = count;
        RpaLriDetail::write_scalar(ofs, count_i32, out_name);
    }
    for (const DirectBlock& block : blocks)
    {
        RpaLriDetail::write_scalar(ofs, block.pair_index, out_name);
        RpaLriDetail::write_scalar(ofs, block.offset, out_name);
    }
    for (const DirectBlock& block : blocks)
    {
        const std::size_t row_begin = begins[static_cast<std::size_t>(block.I)];
        const std::size_t column_begin = begins[static_cast<std::size_t>(block.J)];
        const std::size_t nrows = static_cast<std::size_t>(atom_naux[static_cast<std::size_t>(block.I)]);
        const std::size_t ncolumns = static_cast<std::size_t>(atom_naux[static_cast<std::size_t>(block.J)]);
        std::vector<std::complex<double>> payload(nrows * ncolumns);
        for (std::size_t row = 0; row < nrows; ++row)
        {
            for (std::size_t column = 0; column < ncolumns; ++column)
            {
                payload[row * ncolumns + column] = matrix(row_begin + row, column_begin + column);
            }
        }
        RpaLriDetail::checked_write(ofs, payload.data(), payload.size() * sizeof(std::complex<double>), out_name);
    }
    ofs.close();
    if (!ofs.good())
    {
        throw std::runtime_error("Failed to write " + out_name);
    }
    log << "Written " << out_name << std::endl;
}

void write_direct_method(const Direct2dCoulomb::MethodMetadata& metadata,
                         const std::string& outdir,
                         std::ofstream& log)
{
    const std::string text = Direct2dCoulomb::format_method_metadata(metadata);
    const std::string filename = outdir + "librpa_2d_coulomb_method.txt";
    std::ofstream ofs(filename.c_str(), std::ios::out | std::ios::trunc);
    if (!ofs.good())
    {
        throw std::runtime_error("Failed to open " + filename);
    }
    ofs << text;
    ofs.close();
    if (!ofs.good())
    {
        throw std::runtime_error("Failed to write " + filename);
    }
    log << "Written " << filename << std::endl;
}
} // namespace

template <typename T, typename Tdata>
void RPA_LRI<T, Tdata>::output_direct_2d_coulomb_v1(const UnitCell& ucell,
                                                    const K_Vectors& kv,
                                                    const LCAO_Orbitals& orb)
{
    ModuleBase::TITLE("RPA_LRI", "output_direct_2d_coulomb_v1");
    ModuleBase::timer::start("RPA_LRI", "output_direct_2d_coulomb_v1");

    Exx_Info_RI local_info = this->info;
    local_info.ccp_rmesh_times = this->ccp_rmesh_times_ewald;
    if (!exx_full_coulomb)
    {
        Exx_LRI<double>* new_exx = new Exx_LRI<double>(local_info);
        exx_full_coulomb.reset(new_exx);
    }
    if (this->info.shrink_abfs_pca_thr >= 0.0)
        exx_full_coulomb->init(mpi_comm, ucell, kv, orb, this->abfs_shrink);
    else
        exx_full_coulomb->init(mpi_comm, ucell, kv, orb, this->abfs);

    // cal_ewald_coulomb sums Vs over every Coulomb method, and ri_util.cpp
    // routes Erfc kernels of mixed functionals to Center2. The direct
    // evaluation only reconstructs the Ewald Fock term, so reject a kernel
    // whose full matrix would contain an additional Center2 contribution.
    const Exx_LRI<double>::CoulombSettings& settings = exx_full_coulomb->coulomb_settings;
    if (settings.size() != 1
        || settings.begin()->first != Conv_Coulomb_Pot_K::Coulomb_Method::Ewald)
    {
        ModuleBase::WARNING_QUIT("RPA_LRI::output_direct_2d_coulomb_v1",
                                 "out_librpa_2d_coulomb_method=direct_mixed_fourier rejects mixed "
                                 "Coulomb kernels; use a pure Ewald Fock kernel");
    }
    const std::map<Conv_Coulomb_Pot_K::Coulomb_Type,
                   std::vector<std::map<std::string, std::string>>>& kernel_types
        = settings.begin()->second.second;
    const std::map<Conv_Coulomb_Pot_K::Coulomb_Type,
                   std::vector<std::map<std::string, std::string>>>::const_iterator fock
        = kernel_types.find(Conv_Coulomb_Pot_K::Coulomb_Type::Fock);
    if (kernel_types.size() != 1 || fock == kernel_types.end() || fock->second.size() != 1)
    {
        ModuleBase::WARNING_QUIT("RPA_LRI::output_direct_2d_coulomb_v1",
                                 "out_librpa_2d_coulomb_method=direct_mixed_fourier requires "
                                 "a single Ewald Fock kernel");
    }

    const bool use_shrink = this->info.shrink_abfs_pca_thr >= 0.0;
    const std::string aux_filename = use_shrink ? "aux_basis_s.txt" : "aux_basis.txt";
    const std::string legacy_filename = use_shrink ? "" : "basis_map.txt";
    this->out_librpa_basis_v1(ucell, exx_full_coulomb.get(), aux_filename, legacy_filename, !use_shrink);

    const std::map<Conv_Coulomb_Pot_K::Coulomb_Method, Exx_Obj<double>>::iterator ewald_object
        = exx_full_coulomb->exx_objs.find(Conv_Coulomb_Pot_K::Coulomb_Method::Ewald);
    if (ewald_object == exx_full_coulomb->exx_objs.end())
    {
        throw std::runtime_error("Direct mixed-Fourier Coulomb could not find the Ewald auxiliary object.");
    }
    const int nq = this->runtime.input.nspin == 2 ? static_cast<int>(p_kv->get_nks()) / 2
                                                  : p_kv->get_nks();
    const std::string outdir = this->runtime.input.rpa_outdir;
    const int rank = this->runtime.rank;
    const int nproc = this->runtime.nproc;
    const Direct2dCoulomb::MethodMetadata metadata = ewald_object->second.evq.output_direct_2d_coulomb(
        ucell,
        this->runtime.input.out_librpa_2d_direct_ecut,
        this->runtime.input.out_librpa_2d_direct_kz_order,
        8,
        nq,
        [&outdir, rank, nproc, this](const Direct2dCoulomb::QResult& q_result) {
            write_direct_v1(q_result, outdir, rank, nproc, this->runtime.log);
            if (rank == 0)
            {
                std::cout << "Direct mixed-Fourier Coulomb: iq=" << q_result.iq
                          << " naux=" << q_result.result.matrix.dimension
                          << " ecut_ry=" << this->runtime.input.out_librpa_2d_direct_ecut
                          << " kz_order=" << this->runtime.input.out_librpa_2d_direct_kz_order
                          << " hermitian_residual=" << q_result.result.hermitian_residual
                          << std::endl;
            }
        });
    if (rank == 0)
    {
        write_direct_method(metadata, outdir, this->runtime.log);
        const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& abfs_used
            = use_shrink ? this->abfs_shrink : this->abfs;
        RpaLriDetail::write_head_2d(ucell, Exx_Abfs::Construct_Orbs::get_multipole(abfs_used), outdir);
        this->runtime.log << "Written " << outdir << "librpa_2d_coulomb_head.txt" << std::endl;
    }

    exx_full_coulomb.reset();
    RpaLriDetail::trim_malloc_cache();
    ModuleBase::timer::end("RPA_LRI", "output_direct_2d_coulomb_v1");
}

template void RPA_LRI<double, double>::output_direct_2d_coulomb_v1(const UnitCell& ucell,
                                                                  const K_Vectors& kv,
                                                                  const LCAO_Orbitals& orb);
template void RPA_LRI<std::complex<double>, double>::output_direct_2d_coulomb_v1(const UnitCell& ucell,
                                                                               const K_Vectors& kv,
                                                                               const LCAO_Orbitals& orb);
