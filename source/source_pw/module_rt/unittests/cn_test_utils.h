#ifndef PW_RT_CN_TEST_UTILS_H
#define PW_RT_CN_TEST_UTILS_H

#include "source_base/vector3.h"
#include "source_basis/module_pw/pw_basis_k.h"
#include "source_hsolver/diag_comm_info.h"
#include "source_hsolver/hs_operator.h"
#include "source_hsolver/module_linalg/unittests/linear_test_utils.h"

#include <algorithm>
#include <gtest/gtest.h>
#include <vector>

namespace cn_test
{
//! Each process owns the full dense matrix and all orbital coefficients.
inline hsolver::diag_comm_info self_comm()
{
#ifdef __MPI
    return hsolver::diag_comm_info(MPI_COMM_SELF, 0, 1);
#else
    return hsolver::diag_comm_info(0, 1);
#endif
}

//! Apply a dense Hermitian matrix to each orbital, respecting spinor padding.
template <typename T>
class DenseHamiltonian final : public hsolver::HSOperator<T>
{
  public:
    std::vector<std::vector<T>> matrices;
    std::vector<int> dimensions;
    bool spinor = false;

    explicit DenseHamiltonian(const std::vector<int> &sizes) : dimensions(sizes)
    {
        for (const int n : sizes)
        {
            matrices.push_back(linear_test::hermitian<T>(n));
        }
    }
    void update_k(const int ik) override { current_k_ = ik; }
    void hpsi(
        const T *x,
        T *y,
        const int ld,
        const int nvec) const override
    {
        const int n = dimensions.at(current_k_);
        const std::vector<T> &h = matrices.at(current_k_);
        for (int band = 0; band < nvec; ++band)
        {
            std::fill_n(y + band * ld, ld, T(0));
            for (int i = 0; i < n; ++i)
            {
                const int row = spinor ? (i / (n / 2)) * (ld / 2) + i % (n / 2) : i;
                for (int j = 0; j < n; ++j)
                {
                    const int col = spinor ? (j / (n / 2)) * (ld / 2) + j % (n / 2) : j;
                    y[band * ld + row] += h[j * n + i] * x[band * ld + col];
                }
            }
        }
    }
    void spsi(
        const T *x,
        T *y,
        const int ld,
        const int nvec) const override
    {
        FAIL() << "PW propagation must not request an overlap operator";
    }

  private:
    int current_k_ = -1;
};

//! Set up the plane-wave momenta used by the kinetic preconditioner.
static void initialize_basis(const std::vector<int> &sizes, ModulePW::PW_Basis_K *basis)
{
    basis->nks = sizes.size();
    basis->npwk_max = *std::max_element(sizes.begin(), sizes.end());
    basis->tpiba = 0.8;
    basis->tpiba2 = 0.64;
    // These arrays are owned and released by PW_Basis/PW_Basis_K.
    basis->npwk = new int[basis->nks];
    basis->kvec_c = new ModuleBase::Vector3<double>[basis->nks];
    const int size = basis->nks * basis->npwk_max;
    basis->gcar = new ModuleBase::Vector3<double>[size];
    basis->gk2 = new double[size]();
    for (int ik = 0; ik < basis->nks; ++ik)
    {
        basis->npwk[ik] = sizes[ik];
        basis->kvec_c[ik] = ModuleBase::Vector3<double>(0.1 * ik, 0.07, -0.03);
        for (int i = 0; i < sizes[ik]; ++i)
        {
            const int index = ik * basis->npwk_max + i;
            basis->gcar[index] = ModuleBase::Vector3<double>(0.2 * i, 0.1 * (i % 3), -0.15);
            const ModuleBase::Vector3<double> q = basis->gcar[index] + basis->kvec_c[ik];
            basis->gk2[index] = q.norm2();
        }
    }
}
} // namespace cn_test

#endif
