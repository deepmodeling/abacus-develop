#ifndef HSOLVER_UNITTESTS_DIAGO_PREPARE_H
#define HSOLVER_UNITTESTS_DIAGO_PREPARE_H

#include "source_base/matrix_block.h"
#include "source_psi/psi.h"

#include <cmath>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

/// Minimal H(k)/S(k) supplier. The LCAO eigensolvers take the matrix blocks
/// directly, so this test no longer needs a hamilt::Hamilt subclass.
template <typename T> class HamiltTEST
{
  public:
    int desc[9];
    int nrow;
    int ncol;
    std::vector<T> h_local;
    std::vector<T> s_local;

    void matrix(ModuleBase::MatrixBlock<T> &hk_in, ModuleBase::MatrixBlock<T> &sk_in)
    {
        hk_in = ModuleBase::MatrixBlock<T>{this->h_local.data(), static_cast<std::size_t>(nrow),
                                          static_cast<std::size_t>(ncol), desc};
        sk_in = ModuleBase::MatrixBlock<T>{this->s_local.data(), static_cast<std::size_t>(nrow),
                                          static_cast<std::size_t>(ncol), desc};
    }
};

template <class T> class DiagoPrepare
{
  public:
    DiagoPrepare(
        int nlocal,
        int nbands,
        int nb2d,
        int sparsity,
        std::string ks_solver,
        std::string hfname,
        std::string sfname);

    int dsize;
    int myrank;
    int nlocal;
    int nbands;
    int nb2d;
    int sparsity;
    double hsolver_time = 0.0;
    double lapack_time = 0.0;
    std::string ks_solver;
    std::string hfname;
    std::string sfname;
    HamiltTEST<T> hmtest;
    std::vector<T> h;
    std::vector<T> s;
    std::vector<T> h_local;
    std::vector<T> s_local;
    psi::Psi<T> psi;
    std::vector<double> e_solver;
    std::vector<double> e_lapack;
    int icontxt;

    bool read_HS();
    bool produce_HS()
    {
        bool ok = this->read_HS();

        e_solver.resize(nlocal, 0.0);
        e_lapack.resize(nlocal, 1.0);

        return ok;
    }
#ifdef __ELPA
    void diago_native_with_poisoned_lower(bool use_gpu);
#endif
    void print_hs();
    void pb2d();
    void distribute_data();
    void diago();
    void diago_lapack();

    bool compare_eigen(std::stringstream &out_info)
    {
        const double tolerance = 1e-10;
        double maxerror = 0.0;
        int iindex = 0;
        bool pass = true;
        for (int i = 0; i < nbands; i++)
        {
            const double error = std::abs(e_lapack[i] - e_solver[i]);
            if (!std::isfinite(error))
            {
                out_info << "Non-finite eigenvalue difference at index " << i;
                return false;
            }
            if (error > maxerror)
            {
                maxerror = error;
                iindex = i;
            }
            if (error > tolerance)
            {
                pass = false;
            }
        }

        std::cout << "H/S matrix are read from " << hfname << ", " << sfname << std::endl;
        std::cout << "solver=" << ks_solver << ", NLOCAL=" << nlocal << ", nbands=" << nbands << ", nb2d=" << nb2d;
        std::cout << std::endl;
        out_info << "solver time: " << hsolver_time << "s, LAPACK time(1 core):" << lapack_time << "s" << std::endl;
        out_info << "Maximum difference between ks_hsolver and LAPACK is " << maxerror << " (" << iindex
                 << "-th eigenvalue), the pass threshold is " << tolerance << std::endl;

        return pass;
    }
};

#endif
