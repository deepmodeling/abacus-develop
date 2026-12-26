#include "abfs_construct_pca.h"

#include "source_base/module_external/lapack_connector.h"
#include "source_base/global_function.h"
#include "source_basis/module_ao/elem_basis_idx_orb.h"
#include "source_base/matrix.h"
#include "source_lcao/center2orb_orb21.h"
#include "source_lcao/module_ri/exx_abfs_ctor_orbs.h"

#include <algorithm>
#include <cassert>
#include <limits>

namespace ABFs_Construct
{
namespace PCA
{
template <>
void tensor_syev<double>(char jobz, char uplo, RI::Tensor<double>& a, double* w, int& info)
    {
        assert(a.shape.size() == 2);
        assert(a.shape[0] == a.shape[1]);

    const int n = a.shape[0];
    const int lda = a.shape[1];

    double work_query = 0.0;
        constexpr int minus_one = -1;

    dsyev_(&jobz, &uplo, &n, a.ptr(), &lda, w, &work_query, &minus_one, &info);

    const int lwork = static_cast<int>(work_query);
        std::vector<double> work(std::max(1, lwork));

    dsyev_(&jobz, &uplo, &n, a.ptr(), &lda, w, work.data(), &lwork, &info);
}

template <>
void tensor_syev<float>(char jobz, char uplo, RI::Tensor<float>& a, float* w, int& info)
{
    assert(a.shape.size() == 2);
    assert(a.shape[0] == a.shape[1]);

    const int n = a.shape[0];
    const int lda = a.shape[1];

    float work_query = 0.0f;
    constexpr int minus_one = -1;

    ssyev_(&jobz, &uplo, &n, a.ptr(), &lda, w, &work_query, &minus_one, &info);

    const int lwork = static_cast<int>(work_query);
    std::vector<float> work(std::max(1, lwork));

    ssyev_(&jobz, &uplo, &n, a.ptr(), &lda, w, work.data(), &lwork, &info);
    }

template <>
void tensor_syev<std::complex<double>>(char jobz, char uplo, RI::Tensor<std::complex<double>>& a, double* w, int& info)
{
    assert(a.shape.size() == 2);
    assert(a.shape[0] == a.shape[1]);

    const int n = a.shape[0];
    const int lda = a.shape[1];

    std::complex<double> work_query;
    constexpr int minus_one = -1;

    zheev_(&jobz, &uplo, &n, a.ptr(), &lda, w, &work_query, &minus_one, nullptr, &info);

    const int lwork = static_cast<int>(work_query.real());
    std::vector<std::complex<double>> work(std::max(1, lwork));
    std::vector<double> rwork(std::max(1, 3 * n - 2));

    zheev_(&jobz, &uplo, &n, a.ptr(), &lda, w, work.data(), &lwork, rwork.data(), &info);
}

template <>
void tensor_syev<std::complex<float>>(char jobz, char uplo, RI::Tensor<std::complex<float>>& a, float* w, int& info)
{
    assert(a.shape.size() == 2);
    assert(a.shape[0] == a.shape[1]);

    const int n = a.shape[0];
    const int lda = a.shape[1];

    std::complex<float> work_query;
    constexpr int minus_one = -1;

    cheev_(&jobz, &uplo, &n, a.ptr(), &lda, w, &work_query, &minus_one, nullptr, &info);

    const int lwork = static_cast<int>(work_query.real());
    std::vector<std::complex<float>> work(std::max(1, lwork));
    std::vector<float> rwork(std::max(1, 3 * n - 2));

    cheev_(&jobz, &uplo, &n, a.ptr(), &lda, w, work.data(), &lwork, rwork.data(), &info);
}
// void tensor_dsyev(const char jobz, const char uplo, RI::Tensor<double> & a, double*const w, int & info)
// {
// 	// reference: dsyev in lapack_connector.h (for ModuleBase::matrix)
// 	assert(a.shape.size() == 2);
// 	assert(a.shape[0] == a.shape[1]);
// 	const int nr = a.shape[0];
// 	const int nc = a.shape[1];

// 	double work_tmp=0.0;
// 	constexpr int minus_one = -1;
// 	dsyev_(&jobz, &uplo, &nr, a.ptr(), &nc, w, &work_tmp, &minus_one, &info);		// get best lwork

// 	const int lwork = work_tmp;
// 	std::vector<double> work(std::max(1, lwork));
// 	dsyev_(&jobz, &uplo, &nr, a.ptr(), &nc, w, work.data(), &lwork, &info);
// }

namespace
{
using Shells = std::vector<std::vector<Numerical_Orbital_Lm>>;

RI::Tensor<double> origin_block(const Shells& basis,
                                const Shells::value_type& auxiliary,
                                const ModuleBase::Element_Basis_Index::IndexLNM& index,
                                const size_t type,
                                const ORB_gaunt_table& gaunt)
{
    const size_t size = index[type].count_size;
    RI::Tensor<double> block({size * size, auxiliary.size()});
    for (size_t n = 0; n < auxiliary.size(); ++n)
    {
        for (size_t l = 0; l < basis.size(); ++l)
        {
            for (size_t i = 0; i < basis[l].size(); ++i)
            {
                std::vector<Center2_Orb::Orb21> pairs;
                for (const Shells::value_type& shell : basis)
                {
                    for (const Numerical_Orbital_Lm& right : shell)
                    {
                        pairs.emplace_back(auxiliary[n], basis[l][i], right, nullptr, gaunt);
                    }
                }
                std::vector<Center2_Orb::Orb21*> batch;
                for (Center2_Orb::Orb21& pair : pairs)
                {
                    batch.push_back(&pair);
                }
                Center2_Orb::Orb21::prepare_origin(batch);
                size_t k = 0;
                for (size_t r = 0; r < basis.size(); ++r)
                {
                    for (size_t j = 0; j < basis[r].size(); ++j)
                    {
                        const std::vector<double> values = pairs[k++].overlap_at_origin();
                        // PCA uses only the first magnetic component of the auxiliary shell.
                        for (size_t a = 0; a <= 2 * l; ++a)
                        {
                            const size_t row = index[type][l][i][a] * size;
                            for (size_t b = 0; b <= 2 * r; ++b)
                            {
                                block(row + index[type][r][j][b], n) = values[a * (2 * r + 1) + b];
                            }
                        }
                    }
                }
            }
        }
    }
    return block;
}
} // namespace

RI::Tensor<double> get_column_mean0_matrix(const RI::Tensor<double>& m)
    {
        ModuleBase::TITLE("ABFs_Construct::PCA::get_column_mean0_matrix");
    RI::Tensor<double> m_new(m.shape);
    for (std::size_t ic = 0; ic != m.shape[1]; ++ic)
        {
        double sum = 0;
        for (std::size_t ir = 0; ir != m.shape[0]; ++ir)
        {
            sum += m(ir, ic);
}
        const double mean = sum / m.shape[0];
        for (std::size_t ir = 0; ir != m.shape[0]; ++ir)
        {
            m_new(ir, ic) = m(ir, ic) - mean;
}
        }
        return m_new;
    }

    std::vector<std::vector<std::pair<std::vector<double>, RI::Tensor<double>>>> cal_PCA(
    const UnitCell& ucell,
        const LCAO_Orbitals& orb,
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& lcaos,
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& abfs,
    const double kmesh_times)
    {
        ModuleBase::TITLE("ABFs_Construct::PCA::cal_PCA");
        
    const ModuleBase::Element_Basis_Index::Range range_lcaos = ModuleBase::Element_Basis_Index::construct_range(lcaos);
    const ModuleBase::Element_Basis_Index::IndexLNM index_lcaos
        = ModuleBase::Element_Basis_Index::construct_index(range_lcaos);

    ORB_gaunt_table gaunt;
    const int abf_lmax = Exx_Abfs::Construct_Orbs::get_Lmax(abfs);
    const int lcao_lmax = Exx_Abfs::Construct_Orbs::get_Lmax(lcaos);
    const int lmax = std::max(abf_lmax, lcao_lmax);
    gaunt.init_Gaunt_CH(lmax);
    gaunt.init_Gaunt(lmax);
    std::vector<std::vector<std::pair<std::vector<double>, RI::Tensor<double>>>> eig(abfs.size());
    for (std::size_t T = 0; T != abfs.size(); ++T)
    {
        eig[T].resize(abfs[T].size());
        for (std::size_t L = 0; L != abfs[T].size(); ++L)
        {
            const RI::Tensor<double> A_sub = origin_block(lcaos[T], abfs[T][L], index_lcaos, T, gaunt);
                RI::Tensor<double> mm = A_sub.transpose() * A_sub;
                std::vector<double> eig_value(mm.shape[0]);
                
            int info = 1;

            tensor_syev<double>('V', 'L', mm, eig_value.data(), info);

            if (info)
                {
                    std::cout << std::endl << "info_dsyev = " << info << std::endl;
                auto tensor_print = [](RI::Tensor<double>& m, std::ostream& os, const double threshold) {
                        for (int ir = 0; ir != m.shape[0]; ++ir)
                        {
                            for (int ic = 0; ic != m.shape[1]; ++ic)
                            {
                            if (std::abs(m(ir, ic)) > threshold)
                            {
                                    os << m(ir, ic) << "\t";
                            }
                            else
                            {
                                    os << 0 << "\t";
}
                            }
                            os << std::endl;
                        }
                        os << std::endl;
                    };
                    tensor_print(mm, GlobalV::ofs_warning, 0.0);
                std::cout << "in file " << __FILE__ << " line " << __LINE__ << std::endl;
                    ModuleBase::QUIT();
                }
            eig[T][L] = std::make_pair(eig_value, mm);
            }
        }
        
        return eig;
    }

} // namespace PCA
} // namespace ABFs_Construct
