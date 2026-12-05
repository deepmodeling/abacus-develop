#ifndef ABACUS_SOURCE_LCAO_MODULE_LR_UTILS_LR_UTIL_PRINT_H
#define ABACUS_SOURCE_LCAO_MODULE_LR_UTILS_LR_UTIL_PRINT_H

#include "source_base/constants.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/tool_quit.h"
#include "source_psi/psi.h"

#include <ATen/tensor.h>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <vector>
#ifdef __EXX
#include <RI/global/Tensor.h>
#endif
namespace LR_Util
{
    constexpr int lr_excitation_energy_digits = std::numeric_limits<double>::max_digits10;

    /// Report selected excitation energies without evaluating optical matrix elements.
    inline void print_excitation_energies(std::ostream& log, const double* energies,
                                         const int nstates, const std::string& channel,
                                         const int energy_precision)
    {
        const std::ios_base::fmtflags flags = log.flags();
        const std::streamsize precision = log.precision();
        log << " LR excitation energies: " << channel << '\n';
        log << " State   Excitation Energy (Ry, eV)\n";
        const int digits = energy_precision > 0 ? energy_precision : 6;
        log << std::defaultfloat << std::setprecision(digits);
        for (int state = 0; state < nstates; ++state)
        {
            log << state << ' ' << energies[state] << ' '
                << energies[state] * ModuleBase::Ry_to_eV << '\n';
        }
        log << " End LR excitation energies\n";
        log.flags(flags);
        log.precision(precision);
    }

    template<typename T>
    constexpr T filter(const T& v, const double& threshold = 1e-10)
    {
        return (std::abs(v) > threshold ? v : 0);
    }

    template <typename T>
    int read_value(std::ifstream &ifs, T *ptr, const int &size)
    {
        for (int i = 0; i < size; ++i)
        {
            if (!(ifs >> ptr[i]))
            {
                return -1;
            }
        }
        return ifs ? size : -1;
    }
    template<typename T, typename... Args>
    int read_value(std::ifstream& ifs, T* ptr, const int& size, Args&&... args)
    {
        int size_now = 0;
        for (int i = 0; i < size; ++i)
        {
            const int count = read_value(ifs, ptr + size_now, args...);
            if (count < 0)
            {
                return count;
            }
            size_now += count;
        }
        return ifs ? size_now : -1;
    }
    template<typename T, typename... Args>
    int read_value(const std::string& file, T* ptr, const int& size, Args&&... args)
    {
        std::ifstream ifs(file);
        if (!ifs.is_open()){
            std::cerr << "Error: Cannot open file " << file << std::endl;
            return -1;
        }
        const int res = read_value(ifs, ptr, size, args...);
        ifs.close();
        return ifs ? res : -1;
    }

    template<typename T>
    int write_value(std::ofstream& ofs, const T* ptr, const int& size)
    {
        for (int i = 0;i < size;++i) { ofs << filter(ptr[i]) << " "; }
        ofs << std::endl;
        return ofs ? size : -1;
    }
    template<typename T, typename... Args>
    int write_value(std::ofstream& ofs, const T* ptr, const int& size, Args&&... args)
    {
        int size_now = 0;
        for (int i = 0; i < size; ++i)
        {
            const int count = write_value(ofs, ptr + size_now, args...);
            if (count < 0)
            {
                return count;
            }
            size_now += count;
        }
        ofs << std::endl;
        return ofs ? size_now : -1;
    }
    template<typename T, typename... Args>
    int write_value(const std::string& file, const int& prec, const T* ptr, const int& size, Args&&... args)
    {
        std::ofstream ofs(file);
        if (!ofs.is_open()){
            std::cerr << "Error: Cannot open file " << file << std::endl;
            return -1;
        }
        ofs << std::setprecision(prec) << std::scientific;
        const int res = write_value(ofs, ptr, size, args...);
        ofs.close();
        return ofs ? res : -1;
    }
    inline bool write_excitation_energy_file(const std::string& file, const double* energies,
                                             const int nstates)
    {
        std::ofstream ofs(file);
        const int decimals = lr_excitation_energy_digits - 1;
        ofs << std::scientific << std::setprecision(decimals);
        for (int state = 0; state < nstates; ++state)
        {
            ofs << energies[state] << ' ';
        }
        ofs << '\n';
        ofs.close();
        return static_cast<bool>(ofs);
    }

    template<typename T>
    int print_value(const T* ptr, const int& size)
    {
        for (int i = 0;i < size;++i) { std::cout << filter(ptr[i]) << " "; }
        std::cout << std::endl;
        return size;
    }
    template<typename T, typename... Args>
    int print_value(const T* ptr, const int& size, Args&&... args)
    {
        int size_now = 0;
        for (int i = 0;i < size;++i) { size_now += print_value(ptr + size_now, args...); }
        std::cout << std::endl;
        return size_now;
    }

    template<typename T>
    void print_psi_bandfirst(const psi::Psi<T>& psi, const std::string& label, const int& ib, const double& threshold = 1e-10)
    {
        assert(psi.get_k_first() == 0);
        std::cout << label << ": band " << ib << "\n";
        for (int ik = 0;ik < psi.get_nk();++ik)
        {
            std::cout << "iks=" << ik << "\n";
            for (int i = 0;i < psi.get_nbasis();++i)
            {
                std::cout << filter(psi(ib, ik, i)) << " ";
            }
            std::cout << "\n";
        }
    }
    template<typename T>
    void write_psi_bandfirst(const T* psi, const int& nband, const int& nk, const int& nbasis,
        const std::string& filename, const int& rank, const double& threshold = 1e-10, const int& precision = 8)
    {
        const std::string path = filename + "_" + std::to_string(rank) + ".dat";
        std::ofstream ofs(path);
        ofs << std::setprecision(precision) << std::scientific;
        ofs << nband << " " << nk << " " << nbasis << "\n";
        const int count = write_value(ofs, psi, nband, nk, nbasis);
        ofs.close();
        if (!ofs || count != nband * nk * nbasis)
        {
            const std::string message = "Failed to write band-first wavefunctions to " + path;
            ModuleBase::WARNING_QUIT("write_psi_bandfirst", message);
        }
    }
    template <typename T>
    void write_psi_bandfirst(
        const psi::Psi<T> &psi,
        const std::string &filename,
        const int &rank,
        const double &threshold = 1e-10,
        const int &precision = 8)
    {
        if (psi.get_k_first())
        {
            ModuleBase::WARNING_QUIT("write_psi_bandfirst", "Expected band-first wavefunctions.");
        }
        const T *coefficients = psi.size() == 0 ? nullptr : &psi(0, 0, 0);
        const int nbands = psi.get_nbands();
        const int nk = psi.get_nk();
        const int nbasis = psi.get_nbasis();
        write_psi_bandfirst(coefficients, nbands, nk, nbasis, filename, rank, threshold, precision);
    }
    template<typename T>
    psi::Psi<T> read_psi_bandfirst(const std::string& filename, const int& rank)
    {
        const std::string path = filename + "_" + std::to_string(rank) + ".dat";
        std::ifstream ifs(path);
        int nbands = 0;
        int nks = 0;
        int nbasis = 0;
        if (!(ifs >> nbands >> nks >> nbasis) || nbands < 0 || nks < 0 || nbasis < 0)
        {
            const std::string message = "Failed to read band-first wavefunction dimensions from " + path;
            ModuleBase::WARNING_QUIT("read_psi_bandfirst", message);
        }
        const std::vector<int> ngk;
        psi::Psi<T> psi(nks, nbands, nbasis, ngk, false);
        T *coefficients = psi.get_pointer();
        const int count = read_value(ifs, coefficients, nbands, nks, nbasis);
        if (count < 0 || static_cast<std::size_t>(count) != psi.size())
        {
            const std::string message = "Failed to read band-first wavefunctions from " + path;
            ModuleBase::WARNING_QUIT("read_psi_bandfirst", message);
        }
        return psi;
    }
    template<typename T >
    void print_psi_kfirst(const psi::Psi<T>& psi, const std::string& label, const double& threshold = 1e-10)
    {
        assert(psi.get_k_first() == 1);
        for (int ik = 0;ik < psi.get_nk();++ik)
        {
            std::cout << label << ": k " << ik << "\n";
            for (int ib = 0;ib < psi.get_nbands();++ib)
            {
                std::cout << "ib=" << ib << ": ";
                for (int i = 0;i < psi.get_nbasis();++i)
                {
                    std::cout << filter(psi(ik, ib, i)) << " ";
                }
                std::cout << "\n";
            }
        }
    }
    template<typename T>
    void print_tensor(const container::Tensor& t, const std::string& label, const Parallel_Blkcyclic* pmat, const double& threshold = 1e-10)
    {
        std::cout << label << "\n";
        for (int j = 0; j < pmat->ncloc(); ++j)
        {
            for (int i = 0; i < pmat->nrloc(); ++i)
            {
                std::cout << filter(t.data<T>()[j * pmat->nrloc() + i]) << " ";
            }
            std::cout << std::endl;
        }
        std::cout << "\n";
    }
    template<typename T>
    void print_grid_nonzero(T* rho, const int& nrxx, const int& nnz, const std::string& label, const double& threshold = 1e-5)
    {
        std::cout << "first " << nnz << " non-zero elements of " << label << "\n";
        int inz = 0;int i = 0;
        while (inz < nnz && i < nrxx) { if (rho[++i] - 0.0 > threshold) { std::cout << rho[i] << " ";++inz; } };
    }


    using TC = std::array<int, 3>;
    using TAC = std::pair<int, TC>;
    template<typename T>
    using TLRIX = std::map<int, std::map<TAC, std::vector<T>>>;

    template<typename T>
    void print_CsX(const TLRIX<T>& CsX, const int nvirt, const std::string& label, const double& threshold = 1e-10)
    {
        std::cout << label << "\n";
        for (const auto& tmp1 : CsX)
        {
            const int& iat1 = tmp1.first;
            for (const auto& tmp2 : tmp1.second)
            {
                const int& iat2 = tmp2.first.first;
                const auto& R = tmp2.first.second;
                auto& t = tmp2.second;
                const int nocc = t.size() / nvirt;
                std::cout << "iat1=" << iat1 << " iat2=" << iat2 << " R=(" << R[0] << " " << R[1] << " " << R[2] << ")\n";
                for (int io = 0;io < nocc;++io)
                {
                    for (int iv = 0;iv < nvirt;++iv) { std::cout << filter(t[io * nvirt + iv]) << " "; }
                    std::cout << "\n";
                }
                std::cout << "\n";
            }
        }
    }

#ifdef __EXX
    template <typename T>
    using TLRI = std::map<int, std::map<TAC, RI::Tensor<T>>>;
    template<typename T>
    void print_CV(const TLRI<T>& Cs, const std::string& label, const double& threshold = 1e-10)
    {
        std::cout << label << "\n";
        for (const auto& tmp1 : Cs)
        {
            const int& iat1 = tmp1.first;
            for (const auto& tmp2 : tmp1.second)
            {
                const int& iat2 = tmp2.first.first;
                const auto& R = tmp2.first.second;
                auto& t = tmp2.second;
                if (R != TC({ 0, 0, 0 })) {continue;}   // for test
                std::cout << "iat1=" << iat1 << " iat2=" << iat2 << " R=(" << R[0] << " " << R[1] << " " << R[2] << ")\n";
                if (t.shape.size() == 2)
                {
                    for (int iabf1 = 0;iabf1 < t.shape[0];++iabf1)
                    {
                        for (int iabf2 = 0;iabf2 < t.shape[1];++iabf2)
                        {
                            std::cout << filter(t(iabf1, iabf2)) << " ";
                        }
                        std::cout << "\n";
                    }
                }
                else if (t.shape.size() == 3)
                {
                    const int nabf = t.shape[0];
                    const int nw1 = t.shape[1];
                    const int nw2 = t.shape[2];
                    std::cout << "size: " << nabf << " " << nw1 << " " << nw2 << "\n";
                    for (int iabf = 0;iabf < nabf;++iabf)
                    {
                        for (int iw1 = 0;iw1 < nw1;++iw1)
                        {
                            for (int iw2 = 0;iw2 < nw2;++iw2)
                            {
                                std::cout << filter(t(iabf, iw1, iw2)) << " ";
                            }
                            std::cout << "\n";
                        }
                        std::cout << "\n";
                    }
                }
            }
        }
    }
#endif
}

#endif // ABACUS_SOURCE_LCAO_MODULE_LR_UTILS_LR_UTIL_PRINT_H
