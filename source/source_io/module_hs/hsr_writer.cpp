#include "hsr_writer.h"
#include "hs_sparse_io_detail.h"
#include "source_io/module_output/spin_tag.h"
#include "source_io/module_output/write_notice.h"

#include "source_base/module_out/sparse_matrix.h"
#include "source_base/tool_quit.h"
#include "source_cell/unitcell.h"
#include "source_base/global_variable.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_estate/fp_energy.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "source_hamilt/module_hcontainer/output_hcontainer.h"

#include <algorithm>
#include <cassert>
#include <complex>
#include <fstream>
#include <limits>
#include <tuple>
#include <vector>

std::string ModuleIO::hsr_gen_fname(const std::string& prefix,
                                     const int ispin,
                                     const bool numbered,
                                     const int istep)
{
    return hsr_gen_fname(prefix, ispin, numbered, istep, 1);
}

std::string ModuleIO::hsr_gen_fname(const std::string& prefix,
                                     const int ispin,
                                     const bool numbered,
                                     const int istep,
                                     const int out_type)
{
    const std::string extension = out_type == 2 ? ".dat" : ".csr";
    const std::string spin_suffix = std::to_string(ispin + 1);
    return detail::make_sparse_R_filename(prefix, spin_suffix, numbered, istep, extension);
}

std::string ModuleIO::sr_gen_fname(const bool numbered, const int istep)
{
    return sr_gen_fname(numbered, istep, 1);
}

std::string ModuleIO::sr_gen_fname(const bool numbered, const int istep, const int out_type)
{
    const std::string extension = out_type == 2 ? ".dat" : ".csr";
    return detail::make_sparse_R_filename("sr", "", numbered, istep, extension);
}

std::string ModuleIO::dhr_gen_fname(const std::string& prefix,
                                     const int ispin,
                                     const bool numbered,
                                     const int istep)
{
    const std::string spin_suffix = "s" + std::to_string(ispin + 1);
    return detail::make_sparse_R_filename(prefix + "r", spin_suffix, numbered, istep, ".csr");
}

std::string ModuleIO::dhk_gen_fname(const std::string& prefix,
                                     const int ispin,
                                     const int nspin,
                                     const bool numbered,
                                     const int istep)
{
    std::string spin_suffix;
    if (nspin == 2)
    {
        spin_suffix = "s" + std::to_string(ispin + 1);
    }
    return detail::make_sparse_R_filename(prefix, spin_suffix, numbered, istep, ".txt");
}

template <typename TR>
bool ModuleIO::write_hcontainer_csr(const std::string& fname,
                                     const UnitCell* ucell,
                                     const int precision,
                                     hamilt::HContainer<TR>* mat_serial,
                                     const int istep,
                                     const bool append,
                                     const int ispin,
                                     const int nspin,
                                     const std::string& label,
                                     const std::string& representation_note,
                                     const double efermi_eV,
                                     const bool has_efermi,
                                     const bool write_empty,
                                     const double value_scale,
                                     const double sparse_threshold)
{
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
    ModuleIO::detail::check_output_file_open(ofs, fname, "ModuleIO::write_hcontainer_csr");

    hamilt::Output_HContainer<TR> writer(mat_serial, ofs, value_scale, sparse_threshold, precision);
    const std::size_t count = writer.get_written_R_count(write_empty);
    if (count > static_cast<std::size_t>(std::numeric_limits<int>::max()))
    {
        ModuleBase::WARNING_QUIT("ModuleIO::write_hcontainer_csr", "CSR R-block count exceeds integer range.");
    }
    const std::string description = " # print " + label + " matrix in real space " + label + "(R)";
    const int nbasis = mat_serial->get_nbasis();
    const int number_of_R = static_cast<int>(count);
    const ModuleIO::detail::CsrTextHeader header = {
        istep + 1, description, nspin, ispin + 1, nbasis, number_of_R, ucell,
        representation_note, has_efermi, efermi_eV, false, ""};
    ModuleIO::detail::write_csr_text_header(ofs, header);
    writer.write(write_empty);
    // close() flushes the buffer; checking good() afterwards lets the caller
    // detect a disk-full or quota failure that the destructor would swallow.
    ofs.close();
    return ofs.good();
}

namespace
{
// Magic value ('H', 'S', 'R', 'B') that starts every versioned native binary
// CSR record. Unversioned records written before this magic was introduced
// start with a small ionic-step index instead, so the two layouts can be told
// apart from the first int alone.
const int hsr_binary_magic = 0x48535242;
// Version of the native binary CSR record layout. Version 2 stores the
// one-based ionic step after the magic and version fields; the unversioned
// layout that shipped in v3.11.0-beta9/beta10 had no magic and stored a
// zero-based step.
const int hsr_binary_format_version = 2;

template <typename T>
void write_native_value(std::ofstream& ofs, const T& value)
{
    ofs.write(reinterpret_cast<const char*>(&value), sizeof(T));
}

void write_native_value(std::ofstream& ofs, const std::complex<double>& value)
{
    const double real = value.real();
    const double imag = value.imag();
    write_native_value(ofs, real);
    write_native_value(ofs, imag);
}

template <typename TR>
ModuleIO::SparseMatrix<TR> make_sparse_R_block(hamilt::HContainer<TR>* mat_serial,
                                               const int rx,
                                               const int ry,
                                               const int rz,
                                               const double sparse_threshold)
{
    const int nbasis = mat_serial->get_nbasis();
    ModuleIO::SparseMatrix<TR> sparse_matrix(nbasis, nbasis);
    sparse_matrix.setSparseThreshold(sparse_threshold);
    mat_serial->fix_R(rx, ry, rz);

    for (int iap = 0; iap < mat_serial->size_atom_pairs(); ++iap)
    {
        const hamilt::AtomPair<TR> atom_pair = mat_serial->get_atom_pair(iap);
        const int r_index = atom_pair.find_R(rx, ry, rz);
        if (r_index < 0)
        {
            continue;
        }
        const std::tuple<std::vector<int>, TR*> matrix_info = atom_pair.get_matrix_values(r_index);
        const int* index = std::get<0>(matrix_info).data();
        TR* data = std::get<1>(matrix_info);
        for (int irow = index[0]; irow < index[0] + index[1]; ++irow)
        {
            for (int icol = index[2]; icol < index[2] + index[3]; ++icol)
            {
                sparse_matrix.insert(irow, icol, *data);
                ++data;
            }
        }
    }

    mat_serial->unfix_R();
    return sparse_matrix;
}
} // namespace

template <typename TR>
void ModuleIO::write_hcontainer_csr_binary(const std::string& fname,
                                            hamilt::HContainer<TR>* mat_serial,
                                            const int istep,
                                            const bool append)
{
    std::ios_base::openmode mode = std::ios::out | std::ios::binary;
    if (append && istep > 0)
    {
        mode |= std::ios::app;
    }
    std::ofstream ofs(fname.c_str(), mode);
    if (!ofs.is_open())
    {
        ModuleBase::WARNING_QUIT("ModuleIO::write_hcontainer_csr_binary",
                                 "Cannot open HContainer binary CSR file: " + fname);
    }

    const size_t nR_size = mat_serial->size_R_loop();
    if (nR_size > static_cast<size_t>(std::numeric_limits<int>::max()))
    {
        ModuleBase::WARNING_QUIT("ModuleIO::write_hcontainer_csr_binary",
                                 "Too many R blocks for native binary CSR output: " + fname);
    }

    std::vector<std::tuple<int, int, int>> R_coordinates;
    R_coordinates.reserve(nR_size);
    for (size_t iR = 0; iR < nR_size; ++iR)
    {
        int rx = 0;
        int ry = 0;
        int rz = 0;
        mat_serial->loop_R(iR, rx, ry, rz);
        R_coordinates.push_back(std::make_tuple(rx, ry, rz));
    }
    std::sort(R_coordinates.begin(), R_coordinates.end());

    // ionic step written one-based per governance rule 22
    const int step = std::max(istep, 0) + 1;
    const int nbasis = mat_serial->get_nbasis();
    const int nR = static_cast<int>(R_coordinates.size());
    write_native_value(ofs, hsr_binary_magic);
    write_native_value(ofs, hsr_binary_format_version);
    write_native_value(ofs, step);
    write_native_value(ofs, nbasis);
    write_native_value(ofs, nR);

    const double sparse_threshold = 1e-10;
    for (const std::tuple<int, int, int>& R_coordinate: R_coordinates)
    {
        const int rx = std::get<0>(R_coordinate);
        const int ry = std::get<1>(R_coordinate);
        const int rz = std::get<2>(R_coordinate);
        const SparseMatrix<TR> sparse_matrix
            = make_sparse_R_block(mat_serial, rx, ry, rz, sparse_threshold);
        const std::map<std::pair<int, int>, TR>& elements = sparse_matrix.getElements();
        if (elements.size() > static_cast<size_t>(std::numeric_limits<int>::max()))
        {
            ModuleBase::WARNING_QUIT("ModuleIO::write_hcontainer_csr_binary",
                                     "Too many nonzero values for native binary CSR output: " + fname);
        }
        const int nnz = static_cast<int>(elements.size());

        write_native_value(ofs, rx);
        write_native_value(ofs, ry);
        write_native_value(ofs, rz);
        write_native_value(ofs, nnz);

        for (const std::pair<const std::pair<int, int>, TR>& element: elements)
        {
            write_native_value(ofs, element.second);
        }

        std::vector<long long> row_ptr(nbasis + 1, 0);
        for (const std::pair<const std::pair<int, int>, TR>& element: elements)
        {
            write_native_value(ofs, element.first.second);
            ++row_ptr[element.first.first + 1];
        }
        for (int irow = 1; irow <= nbasis; ++irow)
        {
            row_ptr[irow] += row_ptr[irow - 1];
        }
        for (const long long pointer: row_ptr)
        {
            write_native_value(ofs, pointer);
        }
    }

    ofs.close();
    if (!ofs)
    {
        ModuleBase::WARNING_QUIT("ModuleIO::write_hcontainer_csr_binary",
                                 "Failed to write HContainer binary CSR file: " + fname);
    }
}

template <typename TR>
void ModuleIO::write_hsr(const std::vector<hamilt::HContainer<TR>*>& hr_vec,
                          const hamilt::HContainer<TR>* sr,
                          const UnitCell* ucell,
                          const int out_type,
                          const int precision,
                          const Parallel_Blkcyclic& paraV,
                          const int out_app_flag,
                          const bool gamma_only,
                          const int* iat2iwt,
                          const int nat,
                          const int istep,
                          const std::string& global_out_dir,
                          const elecstate::Efermi& eferm,
                          std::ofstream& ofs_running)
{
    const double unit_conversion = 1.0;
    const double sparse_threshold = 1e-10;
    if (out_type != 1 && out_type != 2)
    {
        ModuleBase::WARNING_QUIT("ModuleIO::write_hsr", "out_type must be 1 or 2");
    }
    const int nspin = hr_vec.size();
    assert(nspin > 0);
    // Mode 1 appends to the fixed file; only mode 2 embeds the step in the name.
    const bool append = (out_app_flag == 1);
    const bool numbered = (out_app_flag == 2);
    const std::string representation_note
        = gamma_only
              ? "gamma-only folded matrix; stored R-space contributions are summed into R = (0, 0, 0)"
              : "";

    // Output HR (one file per spin)
    for (int ispin = 0; ispin < nspin; ispin++)
    {
        const int nbasis = hr_vec[ispin]->get_nbasis();

#ifdef __MPI
        Parallel_Orbitals serialV;
        serialV.para_2d().set_serial(nbasis, nbasis);
        serialV.set_atomic_trace(iat2iwt, nat, nbasis);
        hamilt::HContainer<TR> hr_serial(&serialV);
        hamilt::gatherParallels(*hr_vec[ispin], &hr_serial, 0);
#else
        // Copy-construct only inherits geometry; values are left zeroed.
        hamilt::HContainer<TR> hr_serial(*hr_vec[ispin]);
        hr_serial.add_value_intersection(*hr_vec[ispin]);
#endif

        if (GlobalV::MY_RANK == 0)
        {
            std::string fname = global_out_dir
                                + hsr_gen_fname("hrs", ispin, numbered, istep, out_type);
            if (out_type == 2)
            {
                write_hcontainer_csr_binary(fname, &hr_serial, istep, append);
            }
            else
            {
                const double efermi_eV = eferm.get_efval(ispin) * ModuleBase::Ry_to_eV;
                const bool h_written = write_hcontainer_csr(
                    fname, ucell, precision, &hr_serial, istep, append, ispin, nspin, "H", representation_note, efermi_eV, true,
                    false, unit_conversion, sparse_threshold);
                if (!h_written)
                {
                    const std::string h_write_failed_msg
                        = "Failed to write the H(R) CSR file: " + fname;
                    ModuleBase::WARNING_QUIT("ModuleIO::write_hsr", h_write_failed_msg);
                }
            }
            ModuleIO::write_matrix_notice(ofs_running, "H(R)", ispin, nspin, fname);
        }
    }

    // Output SR (single file)
    {
        const int nbasis = sr->get_nbasis();

#ifdef __MPI
        Parallel_Orbitals serialV;
        serialV.para_2d().set_serial(nbasis, nbasis);
        serialV.set_atomic_trace(iat2iwt, nat, nbasis);
        hamilt::HContainer<TR> sr_serial(&serialV);
        hamilt::gatherParallels(*sr, &sr_serial, 0);
#else
        // Copy-construct only inherits geometry; values are left zeroed.
        hamilt::HContainer<TR> sr_serial(*sr);
        sr_serial.add_value_intersection(*sr);
#endif

        if (GlobalV::MY_RANK == 0)
        {
            std::string fname = global_out_dir
                                + sr_gen_fname(numbered, istep, out_type);
            if (out_type == 2)
            {
                write_hcontainer_csr_binary(fname, &sr_serial, istep, append);
            }
            else
            {
                const bool s_written = write_hcontainer_csr(
                    fname, ucell, precision, &sr_serial, istep, append, 0, 1, "S", representation_note, 0.0, false,
                    false, unit_conversion, sparse_threshold);
                if (!s_written)
                {
                    const std::string s_write_failed_msg
                        = "Failed to write the S(R) CSR file: " + fname;
                    ModuleBase::WARNING_QUIT("ModuleIO::write_hsr", s_write_failed_msg);
                }
            }
            ModuleIO::write_matrix_notice(ofs_running, "S(R)", fname);
        }
    }
}

namespace
{
/// Build a compact H(R) on the sparse pattern of S(R): for every (atom_i,
/// atom_j, R) present in sr_serial, copy the corresponding block from
/// hr_serial. Blocks of sr_serial missing in hr_serial are left as zeros
/// (they correspond to atom pairs where the Hamiltonian has no contribution
/// within the overlap cutoff) and a warning is issued.
template <typename TR>
void build_compact_hr(const hamilt::HContainer<TR>& sr_serial,
                      const hamilt::HContainer<TR>& hr_serial,
                      hamilt::HContainer<TR>& hr_compact)
{
    int n_missing = 0;
    for (size_t iap = 0; iap < sr_serial.size_atom_pairs(); ++iap)
    {
        const hamilt::AtomPair<TR>& sr_pair = sr_serial.get_atom_pair(iap);
        const int iat1 = sr_pair.get_atom_i();
        const int iat2 = sr_pair.get_atom_j();
        for (size_t iR = 0; iR < sr_pair.get_R_size(); ++iR)
        {
            const ModuleBase::Vector3<int> R_index = sr_pair.get_R_index(iR);
            hr_compact.insert_pair(iat1, iat2, R_index);
        }
    }
    hr_compact.allocate(nullptr, true);

    for (size_t iap = 0; iap < hr_compact.size_atom_pairs(); ++iap)
    {
        hamilt::AtomPair<TR>& compact_pair = hr_compact.get_atom_pair(iap);
        const int iat1 = compact_pair.get_atom_i();
        const int iat2 = compact_pair.get_atom_j();
        const hamilt::AtomPair<TR>* hr_pair = hr_serial.find_pair(iat1, iat2);
        for (size_t iR = 0; iR < compact_pair.get_R_size(); ++iR)
        {
            const ModuleBase::Vector3<int> R_index = compact_pair.get_R_index(iR);
            TR* dst = compact_pair.get_pointer(iR);
            const TR* src = nullptr;
            int block_size = 0;
            if (hr_pair != nullptr)
            {
                const int hr_ir = hr_pair->find_R(R_index);
                if (hr_ir >= 0)
                {
                    const std::tuple<std::vector<int>, TR*> info
                        = hr_pair->get_matrix_values(hr_ir);
                    const std::vector<int>& idx = std::get<0>(info);
                    block_size = idx[1] * idx[3];
                    src = std::get<1>(info);
                }
            }
            if (src == nullptr)
            {
                // Block exists in S(R) but not in H(R): leave zeros.
                ++n_missing;
                continue;
            }
            for (int i = 0; i < block_size; ++i)
            {
                dst[i] = src[i];
            }
        }
    }
    if (n_missing > 0)
    {
        // AGENTS rule 14: pass a named local instead of a computed argument.
        const std::string missing_msg = std::to_string(n_missing)
                                        + " (atom-pair, R) block(s) present in S(R) were not found in H(R); "
                                          "they are written as zeros in the compact output.";
        ModuleBase::WARNING("ModuleIO::write_hsr_compact", missing_msg);
    }
}
} // namespace

template <typename TR>
void ModuleIO::write_hsr_compact(const std::vector<hamilt::HContainer<TR>*>& hr_vec,
                                  const hamilt::HContainer<TR>* sr,
                                  const UnitCell* ucell,
                                  const int precision,
                                  const Parallel_Blkcyclic& paraV,
                                  const int writer_rank,
                                  const int out_app_flag,
                                  const bool gamma_only,
                                  const int* iat2iwt,
                                  const int nat,
                                  const int istep,
                                  const std::string& global_out_dir,
                                  const elecstate::Efermi& eferm,
                                  std::ofstream& ofs_running)
{
    const int nspin = hr_vec.size();
    assert(nspin > 0);
    // For nspin = 4 (SOC), getHR_vector() returns a single HContainer<complex>
    // whose basis is the 2N x 2N spinor super-matrix; each (atom_i, atom_j)
    // block is (2*nw_i) x (2*nw_j) in the ABACUS orbital-interleaved layout
    // ([(orb,up),(orb,dn),...]). The regrouping into DeepH's spinful
    // [[A_uu,A_ud],[A_du,A_dd]] ordering is performed later by csr2deeph.py.
    // We therefore fall through the same single-file path as nspin = 1.
    // Mode 1 appends to the fixed file; only mode 2 embeds the step in the name.
    const bool append = (out_app_flag == 1);
    const bool numbered = (out_app_flag == 2);
    const std::string representation_note
        = gamma_only
              ? "gamma-only folded matrix; stored R-space contributions are summed into R = (0, 0, 0)"
              : "";

    // Gather S(R) to rank 0 once; its sparse pattern defines the compact output.
    const int nbasis = sr->get_nbasis();
#ifdef __MPI
    Parallel_Orbitals serialV;
    serialV.para_2d().set_serial(nbasis, nbasis);
    serialV.set_atomic_trace(iat2iwt, nat, nbasis);
    hamilt::HContainer<TR> sr_serial(&serialV);
    hamilt::gatherParallels(*sr, &sr_serial, 0);
#else
    // Copy-construct only inherits geometry; values are left zeroed.
    // Accumulate the source values over the identical shared sparsity.
    hamilt::HContainer<TR> sr_serial(*sr);
    sr_serial.add_value_intersection(*sr);
#endif

    for (int ispin = 0; ispin < nspin; ispin++)
    {
#ifdef __MPI
        hamilt::HContainer<TR> hr_serial(&serialV);
        hamilt::gatherParallels(*hr_vec[ispin], &hr_serial, 0);
#else
        // Copy-construct only inherits geometry; values are left zeroed.
        hamilt::HContainer<TR> hr_serial(*hr_vec[ispin]);
        hr_serial.add_value_intersection(*hr_vec[ispin]);
#endif

        if (writer_rank == 0)
        {
            // Build the compact container on the serial layout so the sparse
            // pattern matches sr_serial exactly. With MPI, reuse serialV;
            // without MPI, copy-construct from sr_serial to inherit the layout.
#ifdef __MPI
            hamilt::HContainer<TR> hr_compact(&serialV);
#else
            hamilt::HContainer<TR> hr_compact(sr_serial);
#endif
            build_compact_hr(sr_serial, hr_serial, hr_compact);

            // hrs{ispin+1}_comp_nao.csr, with an optional g{step} suffix in mode 2.
            std::string fname = "hrs" + std::to_string(ispin + 1);
            if (numbered && istep >= 0)
            {
                fname += "g" + std::to_string(istep + 1);
            }
            fname += "_comp_nao.csr";
            fname = global_out_dir + fname;
            const double efermi_eV = eferm.get_efval(ispin) * ModuleBase::Ry_to_eV;
            // write_hcontainer_csr() closes the stream and reports ofs.good()
            // so a late disk/quota failure is detectable; abort with the file
            // name instead of leaving a truncated dataset, and announce the
            // file only after the write returned true.
            const bool h_written = write_hcontainer_csr(
                fname, ucell, precision, &hr_compact, istep, append, ispin, nspin, "H", representation_note, efermi_eV, true,
                false, 1.0, 1e-10);
            if (!h_written)
            {
                const std::string h_write_failed_msg
                    = "Failed to write the compact H(R) CSR file: " + fname;
                ModuleBase::WARNING_QUIT("ModuleIO::write_hsr_compact", h_write_failed_msg);
            }
            ModuleIO::write_matrix_notice(ofs_running, "H(R) compact", ispin, nspin, fname);
        }
    }

    // Output the overlap matrix alongside H(R) compact; its sparse pattern is
    // exactly the one H(R) was restricted to, so the DeepH converter can use
    // the same atom_pairs array for both files. S(R) is complete overlap data,
    // so it keeps the standard sr_nao.csr name.
    if (writer_rank == 0)
    {
        const std::string s_fname = global_out_dir + sr_gen_fname(numbered, istep, 1);
        // Propagate the write result: abort on a late failure and announce the
        // S(R) file only on success.
        const bool s_written = write_hcontainer_csr(
            s_fname, ucell, precision, &sr_serial, istep, append, 0, 1, "S", representation_note, 0.0, false,
            false, 1.0, 1e-10);
        if (!s_written)
        {
            const std::string s_write_failed_msg
                = "Failed to write the S(R) CSR file: " + s_fname;
            ModuleBase::WARNING_QUIT("ModuleIO::write_hsr_compact", s_write_failed_msg);
        }
        ModuleIO::write_matrix_notice(ofs_running, "S(R)", s_fname);
    }
}

// Explicit instantiations
template bool ModuleIO::write_hcontainer_csr<double>(
    const std::string&, const UnitCell*, const int,
    hamilt::HContainer<double>*, const int, const bool, const int, const int, const std::string&, const std::string&, const double, const bool, const bool, const double, const double);
template bool ModuleIO::write_hcontainer_csr<std::complex<double>>(
    const std::string&, const UnitCell*, const int,
    hamilt::HContainer<std::complex<double>>*, const int, const bool, const int, const int, const std::string&, const std::string&, const double, const bool, const bool, const double, const double);

template void ModuleIO::write_hcontainer_csr_binary<double>(
    const std::string&, hamilt::HContainer<double>*, const int, const bool);
template void ModuleIO::write_hcontainer_csr_binary<std::complex<double>>(
    const std::string&, hamilt::HContainer<std::complex<double>>*, const int, const bool);

template void ModuleIO::write_hsr<double>(
    const std::vector<hamilt::HContainer<double>*>&,
    const hamilt::HContainer<double>*,
    const UnitCell*, const int, const int, const Parallel_Blkcyclic&,
    const int, const bool, const int*, const int, const int,
    const std::string&, const elecstate::Efermi&, std::ofstream&);
template void ModuleIO::write_hsr<std::complex<double>>(
    const std::vector<hamilt::HContainer<std::complex<double>>*>&,
    const hamilt::HContainer<std::complex<double>>*,
    const UnitCell*, const int, const int, const Parallel_Blkcyclic&,
    const int, const bool, const int*, const int, const int,
    const std::string&, const elecstate::Efermi&, std::ofstream&);

template void ModuleIO::write_hsr_compact<double>(
    const std::vector<hamilt::HContainer<double>*>&,
    const hamilt::HContainer<double>*,
    const UnitCell*, const int, const Parallel_Blkcyclic&,
    const int, const int, const bool, const int*, const int, const int,
    const std::string&, const elecstate::Efermi&, std::ofstream&);
template void ModuleIO::write_hsr_compact<std::complex<double>>(
    const std::vector<hamilt::HContainer<std::complex<double>>*>&,
    const hamilt::HContainer<std::complex<double>>*,
    const UnitCell*, const int, const Parallel_Blkcyclic&,
    const int, const int, const bool, const int*, const int, const int,
    const std::string&, const elecstate::Efermi&, std::ofstream&);
