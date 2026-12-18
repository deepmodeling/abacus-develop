#ifdef __MLALGO

#include "lcao_deepks_io.h"
#include "npy.hpp"
#include "source_base/fs_compat.h"
#include "source_base/tool_quit.h"

#include <mpi.h>

#include <fstream>
#include <iomanip>
#include <sstream>
#include <unordered_map>

namespace
{
// Helper function to map file_type to true names
std::string true_file_type(const std::string &file_type)
{
    static const std::unordered_map<std::string, std::string> file_type_map = {
        {"etot", "energy"}, {"ftot", "force"}, {"stot", "stress"}, {"otot", "orbital"}, {"htot", "hamiltonian"}};

    std::unordered_map<std::string, std::string>::const_iterator it = file_type_map.find(file_type);
    return it != file_type_map.end() ? it->second : file_type;
}

} // namespace

bool LCAO_deepks_io::is_sample_due(
    const int electronic_step,
    const int exx_outer_step,
    const bool inner_converged,
    const int frequency_elec,
    const int frequency_exx)
{
    const bool electronic_due = frequency_elec > 0 && (electronic_step == 1 || electronic_step % frequency_elec == 0);
    const bool exx_due =
        frequency_exx > 0 && exx_outer_step >= 0 && inner_converged && (exx_outer_step + 1) % frequency_exx == 0;
    return electronic_due || exx_due;
}

std::string LCAO_deepks_io::get_filename(
    const std::string &file_type,
    const std::string &directory,
    const int label_type,
    const int iter,
    const bool unfinished,
    const int exx_outer_step)
{
    std::ostringstream file_name;
    file_name << directory;
    file_name << "deepks_";
    file_name << (label_type == 2 ? true_file_type(file_type) : file_type);
    if (iter != -1)
    {
        file_name << "_e" << iter;
        if (exx_outer_step >= 0)
        {
            file_name << "_exx" << exx_outer_step;
        }
    }
    else if (unfinished)
    {
        file_name << "_efinal";
    }
    return file_name.str();
}

template <typename TK>
void LCAO_deepks_io::print_dm(const int nks, const int nlocal, const int nrow, const std::vector<std::vector<TK>>& dm)
{
    std::stringstream ss;
    for (int ik = 0; ik < nks; ik++)
    {
        ss.str("");
        ss << "dm_" << ik;
        std::ofstream ofs(ss.str().c_str());
        ofs << std::setprecision(15);

        for (int mu = 0; mu < nlocal; mu++)
        {
            for (int nu = 0; nu < nlocal; nu++)
            {
                ofs << dm[ik][mu * nrow + nu] << " ";
            }
            ofs << std::endl;
        }
    }
}

void LCAO_deepks_io::load_npy_gedm(const int nat,
                                   const int des_per_atom,
                                   double** gedm,
                                   double& e_delta,
                                   const int rank)
{
    ModuleBase::TITLE("LCAO_deepks_io", "load_npy_gedm");

    if (rank == 0)
    {
        // load gedm.npy
        std::vector<double> npy_gedm;
        std::vector<unsigned long> dshape = {static_cast<unsigned long>(nat), static_cast<unsigned long>(des_per_atom)};

        std::string gedm_file = "gedm.npy";

        npy::LoadArrayFromNumpy(gedm_file, dshape, npy_gedm);

        for (int iat = 0; iat < nat; iat++)
        {
            for (int ides = 0; ides < des_per_atom; ides++)
            {
                gedm[iat][ides] = npy_gedm[iat * des_per_atom + ides] * 2.0; // Ha to Ry
            }
        }

        // load ec.npy
        std::vector<double> npy_ec;
        std::vector<unsigned long> eshape = {1ul};
        std::string ec_file = "ec.npy";
        npy::LoadArrayFromNumpy(ec_file, eshape, npy_ec);
        e_delta = npy_ec[0] * 2.0; // Ha to Ry
    }

#ifdef __MPI
    for (int iat = 0; iat < nat; iat++)
    {
        MPI_Bcast(gedm[iat], des_per_atom, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    }
    MPI_Bcast(&e_delta, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif
}

// saves descriptor into dm_eig.npy
void LCAO_deepks_io::save_npy_d(
    const int nat,
    const bool deepks_equiv,
    const DeePKS_Param &deepks_param,
    const std::string &dm_eig_file,
    const int rank,
    std::ostream &ofs_running,
    const std::vector<torch::Tensor> &descriptor,
    const std::vector<torch::Tensor> &descriptor_mag)
{
    ModuleBase::TITLE("LCAO_deepks_io", "save_npy_d");

    if (rank != 0)
    {
        return;
    }
    const std::string filename = dm_eig_file + ".npy";

    // save descriptor in .npy format
    //  deepks_equiv was PARAM.inp.deepks_equiv
    if (!deepks_equiv)
    {
        std::vector<double> npy_des;
        for (int inl = 0; inl < deepks_param.inlmax; ++inl)
        {
            auto accessor = descriptor[inl].accessor<double, 1>();
            int nm = 2 * deepks_param.inl2l[inl] + 1;
            for (int im = 0; im < nm; im++)
            {
                npy_des.push_back(accessor[im]);
            }
        }
        if (descriptor_mag.empty())
        {
            const long unsigned dshape[]
                = {static_cast<unsigned long>(nat), static_cast<unsigned long>(deepks_param.des_per_atom)};
            npy::SaveArrayAsNumpy(filename, false, 2, dshape, npy_des);
        }
        else
        {
            // nspin=2: store charge and magnetization channels -> (nat, 2, des)
            std::vector<double> npy_mag;
            for (int inl = 0; inl < deepks_param.inlmax; ++inl)
            {
                auto accessor = descriptor_mag[inl].accessor<double, 1>();
                int nm = 2 * deepks_param.inl2l[inl] + 1;
                for (int im = 0; im < nm; im++)
                {
                    npy_mag.push_back(accessor[im]);
                }
            }
            const int des = deepks_param.des_per_atom;
            std::vector<double> npy_both;
            npy_both.reserve(2 * nat * des);
            for (int iat = 0; iat < nat; ++iat)
            {
                for (int i = 0; i < des; ++i)
                {
                    npy_both.push_back(npy_des[iat * des + i]);
                }
                for (int i = 0; i < des; ++i)
                {
                    npy_both.push_back(npy_mag[iat * des + i]);
                }
            }
            const long unsigned dshape[] = {static_cast<unsigned long>(nat), 2ul, static_cast<unsigned long>(des)};
            npy::SaveArrayAsNumpy(filename, false, 3, dshape, npy_both);
        }
    }
    else
    {
        // a rather unnecessary way of writing this, but I'll do it for now
        std::vector<double> npy_des;
        for (int iat = 0; iat < nat; iat++)
        {
            auto accessor = descriptor[iat].accessor<double, 1>();
            for (int i = 0; i < deepks_param.des_per_atom; i++)
            {
                npy_des.push_back(accessor[i]);
            }
        }
        const long unsigned dshape[]
            = {static_cast<unsigned long>(nat), static_cast<unsigned long>(deepks_param.des_per_atom)};
        if (rank == 0)
        {
            npy::SaveArrayAsNumpy(filename, false, 2, dshape, npy_des);
        }
    }
    ofs_running << "Write file: " << ModuleBase::absolute_path_for_log(filename) << '\n';
    return;
}

// saves energy in numpy format
void LCAO_deepks_io::save_npy_e(
    const double &e,
    const std::string &e_file,
    const int rank,
    std::ostream &ofs_running,
    const double unit_scale)
{
    ModuleBase::TITLE("LCAO_deepks_io", "save_npy_e");
    if (rank != 0)
    {
        return;
    }
    const std::string filename = e_file + ".npy";

    // save energy in .npy format
    const long unsigned eshape[] = {1};
    double e_hartree = e * unit_scale;
    npy::SaveArrayAsNumpy(filename, false, 1, eshape, &e_hartree);
    ofs_running << "Write file: " << ModuleBase::absolute_path_for_log(filename) << '\n';
    return;
}

template <typename TK, typename TH>
void LCAO_deepks_io::save_npy_h(
    const std::vector<TH> &hamilt,
    const std::string &h_file,
    const int nlocal,
    const int nks,
    const int rank,
    std::ostream &ofs_running,
    const double unit_scale)
{
    ModuleBase::TITLE("LCAO_deepks_io", "save_npy_h");
    if (rank != 0)
    {
        return;
    }
    const std::string filename = h_file + ".npy";

    const long unsigned hshape[]
        = {static_cast<unsigned long>(nks), static_cast<unsigned long>(nlocal), static_cast<unsigned long>(nlocal)};

    std::vector<TK> npy_h;
    for (int k = 0; k < nks; k++)
    {
        for (int i = 0; i < nlocal; i++)
        {
            for (int j = 0; j < nlocal; j++)
            {
                npy_h.push_back(hamilt[k](i, j) * unit_scale);
            }
        }
    }

    npy::SaveArrayAsNumpy(filename, false, 3, hshape, npy_h);
    ofs_running << "Write file: " << ModuleBase::absolute_path_for_log(filename) << '\n';
    return;
}

void LCAO_deepks_io::save_matrix2npy(
    const std::string &file_name,
    const ModuleBase::matrix &matrix,
    const int rank,
    std::ostream &ofs_running,
    const double &scale,
    const char mode,
    const double unit_scale)
{
    ModuleBase::TITLE("LCAO_deepks_io", "save_matrix2npy");

    if (rank != 0)
    {
        return;
    }
    const std::string filename = file_name + ".npy";
    const int nr = matrix.nr;
    const int nc = matrix.nc;
    int size = 0;
    std::vector<long unsigned> shape;

    if (mode == 'U' || mode == 'L') // upper or lower triangular
    {
        if (nr != nc)
        {
            const std::string message = "Triangular NPY output requires a square matrix, got " + std::to_string(nr) +
                                        " x " + std::to_string(nc) + " for " + filename;
            ModuleBase::WARNING_QUIT("save_matrix2npy", message);
        }
        size = nr * (nr + 1) / 2;
        shape.resize(1);
        shape[0] = size;
    }
    else if (mode == 'N') // normal
    {
        size = nr * nc;
        shape.resize(2);
        shape[0] = nr;
        shape[1] = nc;
    }
    else if (mode == 'F') // flat
    {
        size = nr * nc;
        shape.resize(1);
        shape[0] = size;
    }
    else
    {
        ModuleBase::WARNING_QUIT("save_matrix2npy", "Invalid mode! Support only 'U', 'L', 'N'.");
    }

    std::vector<double> scaled_data(size);
    if (mode == 'U') // upper triangular
    {
        int index = 0;
        for (int i = 0; i < nr; ++i)
        {
            for (int j = i; j < nc; ++j)
            {
                scaled_data[index] = (matrix(i, j) * scale) * unit_scale;
                index++;
            }
        }
    }
    else if (mode == 'L') // lower triangular
    {
        int index = 0;
        for (int i = 0; i < nr; ++i)
        {
            for (int j = 0; j <= i; ++j)
            {
                scaled_data[index] = (matrix(i, j) * scale) * unit_scale;
                index++;
            }
        }
    }
    else // normal or flat
    {
        for (int i = 0; i < nr; ++i)
        {
            for (int j = 0; j < nc; ++j)
            {
                scaled_data[i * nc + j] = (matrix(i, j) * scale) * unit_scale;
            }
        }
    }

    npy::SaveArrayAsNumpy(filename, false, shape.size(), shape.data(), scaled_data);
    ofs_running << "Write file: " << ModuleBase::absolute_path_for_log(filename) << '\n';
    return;
}

template <typename T>
void LCAO_deepks_io::save_tensor2npy(
    const std::string &file_name,
    const torch::Tensor &tensor,
    const int rank,
    std::ostream &ofs_running)
{
    ModuleBase::TITLE("LCAO_deepks_io", "save_tensor2npy");
    if (rank != 0)
    {
        return;
    }
    const std::string filename = file_name + ".npy";
    using T_tensor =
        typename std::conditional<std::is_same<T, std::complex<double>>::value, c10::complex<double>, T>::type;
    const int dim = tensor.dim();
    std::vector<long unsigned> shape(dim);
    for (int i = 0; i < dim; i++)
    {
        shape[i] = tensor.size(i);
    }

    std::vector<T> data(tensor.numel());

    const torch::Tensor values = tensor.contiguous();
    const T_tensor *data_ptr_tensor = values.data_ptr<T_tensor>();
    const T *data_ptr = reinterpret_cast<const T *>(data_ptr_tensor);
    for (size_t i = 0; i < tensor.numel(); ++i)
    {
        data[i] = data_ptr[i];
    }

    npy::SaveArrayAsNumpy(filename, false, shape.size(), shape.data(), data);
    ofs_running << "Write file: " << ModuleBase::absolute_path_for_log(filename) << '\n';
}

template void LCAO_deepks_io::print_dm<double>(const int nks,
                                               const int nlocal,
                                               const int nrow,
                                               const std::vector<std::vector<double>>& dm);

template void LCAO_deepks_io::print_dm<std::complex<double>>(const int nks,
                                                             const int nlocal,
                                                             const int nrow,
                                                             const std::vector<std::vector<std::complex<double>>>& dm);

template void LCAO_deepks_io::save_npy_h<double>(
    const std::vector<ModuleBase::matrix> &hamilt,
    const std::string &h_file,
    const int nlocal,
    const int nks,
    const int rank,
    std::ostream &ofs_running,
    const double unit_scale);

template void LCAO_deepks_io::save_npy_h<std::complex<double>>(
    const std::vector<ModuleBase::ComplexMatrix> &hamilt,
    const std::string &h_file,
    const int nlocal,
    const int nks,
    const int rank,
    std::ostream &ofs_running,
    const double unit_scale);

template void LCAO_deepks_io::save_tensor2npy<int>(
    const std::string &file_name,
    const torch::Tensor &tensor,
    const int rank,
    std::ostream &ofs_running);

template void LCAO_deepks_io::save_tensor2npy<double>(
    const std::string &file_name,
    const torch::Tensor &tensor,
    const int rank,
    std::ostream &ofs_running);

template void LCAO_deepks_io::save_tensor2npy<std::complex<double>>(
    const std::string &file_name,
    const torch::Tensor &tensor,
    const int rank,
    std::ostream &ofs_running);
#endif
