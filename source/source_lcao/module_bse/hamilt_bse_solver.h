#ifndef ABACUS_SOURCE_LCAO_MODULE_BSE_HAMILT_BSE_SOLVER_H
#define ABACUS_SOURCE_LCAO_MODULE_BSE_HAMILT_BSE_SOLVER_H


#include <complex>
#include <string>
#include <vector>

#include "source_base/parallel_blkcyc.h"

namespace ModuleBase
{
class DdlaContext;
}

namespace BSE
{
template <typename T>
void printM(const std::vector<T>& A, int m, int n, std::string file, std::string name);

/// @brief result={{A,B},{-A*,-B*}}
void arrayFlatten1(const std::vector<std::complex<double>>& A,
                   const std::vector<std::complex<double>>& B,
                   std::vector<std::complex<double>>& result,
                   const Parallel_Blkcyclic& pA,
                   const Parallel_Blkcyclic& pM);

/// @brief result={{Re(A+B), Im(A-B)},{-Im(A+B), Re(A-B)}}
void arrayFlatten2(const std::vector<std::complex<double>>& A,
                   const std::vector<std::complex<double>>& B,
                   std::vector<double>& result,
                   const Parallel_Blkcyclic& pA,
                   const Parallel_Blkcyclic& pM);

/// @brief solve full BSE through matrix M = {{Re(A+B), Im(A-B)},{-Im(A+B), Re(A-B)}}
/// @attention A_part and B_part will be destroyed (swapped with empty vectors)
///          after constructing M. Pass copies if the caller needs them afterwards.
/// @param ddla LibDDLA handle bound to the grid of pA/pM for the matrix products, or null for ScaLAPACK
void solve_full(const ModuleBase::DdlaContext* ddla,
                const int my_rank,
                std::vector<std::complex<double>>& A_part,
                std::vector<std::complex<double>>& B_part,
                const Parallel_Blkcyclic& pA,
                const Parallel_Blkcyclic& pM,
                std::vector<double>& ev,
                std::vector<std::complex<double>>& global_v);
/// @brief template solve TDA BSE, implemented in hamilt_bse_solver.hpp
template <typename T>
void solve_tda(const std::vector<T>& A,
               const Parallel_Blkcyclic& pA,
               std::vector<double>& ev,
               std::vector<T>& v);
}

#include "hamilt_bse_solver.hpp"

#endif // ABACUS_SOURCE_LCAO_MODULE_BSE_HAMILT_BSE_SOLVER_H
