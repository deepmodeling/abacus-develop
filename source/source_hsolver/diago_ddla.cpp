#include "diago_ddla.h"

#ifdef __DDLA
#include "source_base/module_external/ddla_context.h"
#include "source_base/module_external/ddla_device.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"

#include <ddla/ddla.h>

#include <algorithm>
#include <complex>
#include <cstddef>
#include <exception>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace hsolver
{

namespace
{
template <typename T>
using ResidentMatrix = ModuleBase::ddla_linalg::ResidentMatrix<T>;

// Whether a kept matrix lives on the handle of ddla with the layout desc.
template <typename T>
bool same_layout(const ResidentMatrix<T>& matrix, const ModuleBase::DdlaContext* ddla, const int* desc)
{
    return matrix.context() == ddla && std::equal(desc, desc + 9, matrix.desc());
}
} // namespace

template <typename T>
void DiagoDdla<T>::diag(ModuleBase::MatrixBlock<T>& h_mat,
                        ModuleBase::MatrixBlock<T>& s_mat,
                        psi::Psi<T>& psi,
                        Real* eigenvalue_in)
{
    ModuleBase::TITLE("DiagoDdla", "diag");
    ModuleBase::timer::start("DiagoDdla", "diag");

    const ddla::DdlaHandle_t& handle = this->ddla.handle();
    const int* desc = h_mat.desc;
    // psi holds the leading nbands columns of the layout of H.
    int desc_psi[9];
    std::copy(desc, desc + 9, desc_psi);
    desc_psi[3] = this->nbands;

    const char jobz = 'V';
    const char uplo = 'U';
    std::vector<Real> eigen(this->nlocal, 0.0);
    int info = 0;
    try
    {
        // phegvd destroys A and overwrites B with its Cholesky factor, so it works
        // on copies of H and S in the handle's memory (device memory for a GPU
        // handle). The eigenvectors overwrite the copy of H; their leading nbands
        // columns are copied to psi.
        ddla::vector<T> h_work = ModuleBase::ddla_device::to_device(handle, h_mat.p, desc);
        ddla::vector<T> s_work = ModuleBase::ddla_device::to_device(handle, s_mat.p, desc);
        ddla::phegvd(handle,
                     jobz,
                     uplo,
                     this->nlocal,
                     this->nbands,
                     h_work.data(),
                     desc,
                     s_work.data(),
                     desc,
                     eigen.data(),
                     h_work.data(),
                     desc,
                     info);
        if (info == 0)
        {
            ModuleBase::ddla_device::to_host(handle, psi.get_pointer(), h_work, desc_psi);
        }
    }
    catch (const std::exception& e)
    {
        const std::string message = std::string("LibDDLA phegvd failed: ") + e.what();
        ModuleBase::WARNING_QUIT("DiagoDdla::diag", message);
    }
    if (info != 0)
    {
        std::string message = "LibDDLA phegvd returned info = " + std::to_string(info);
        if (info > this->nlocal)
        {
            message += ", the overlap matrix is not positive definite";
        }
        ModuleBase::WARNING_QUIT("DiagoDdla::diag", message);
    }
    std::copy(eigen.begin(), eigen.begin() + this->nbands, eigenvalue_in);

    ModuleBase::timer::end("DiagoDdla", "diag");
}

template <typename T>
void DiagoDdla<T>::diag(ModuleBase::MatrixBlock<T>& h_mat,
                        ModuleBase::MatrixBlock<T>& s_mat,
                        const int ik,
                        DdlaResidency<T>& resident,
                        psi::Psi<T>& psi,
                        Real* eigenvalue_in)
{
    ModuleBase::TITLE("DiagoDdla", "diag_resident");
    ModuleBase::timer::start("DiagoDdla", "diag_resident");

    const ddla::DdlaHandle_t& handle = this->ddla.handle();
    const int* desc = h_mat.desc;
    // psi holds the leading nbands columns of the layout of H.
    int desc_psi[9];
    std::copy(desc, desc + 9, desc_psi);
    desc_psi[3] = this->nbands;

    const char jobz = 'V';
    const char uplo = 'U';
    std::vector<Real> eigen(this->nlocal, 0.0);
    int factor_info = 0;
    int info = 0;
    try
    {
        const std::size_t k = static_cast<std::size_t>(ik);
        if (resident.factors_.size() <= k)
        {
            resident.factors_.resize(k + 1);
        }
        std::unique_ptr<ResidentMatrix<T>>& factor = resident.factors_[k];
        if (factor == nullptr)
        {
            // S(k) = U^H U; U stays in the handle's memory until the owner
            // releases resident.
            ModuleBase::timer::start("DiagoDdla", "factor_overlap");
            factor.reset(new ResidentMatrix<T>(&this->ddla, desc));
            factor->refresh(s_mat.p);
            ddla::ppotrf(handle, uplo, this->nlocal, factor->data(), 1, 1, desc, factor_info);
            ModuleBase::timer::end("DiagoDdla", "factor_overlap");
        }
        else if (!same_layout(*factor, &this->ddla, desc))
        {
            throw std::logic_error("the kept factor of S(k) has another layout or handle");
        }
        while (resident.eigenvectors_.size() <= k)
        {
            resident.eigenvectors_.emplace_back(&this->ddla, desc_psi);
        }
        ResidentMatrix<T>& vectors = resident.eigenvectors_[k];
        if (!same_layout(vectors, &this->ddla, desc_psi))
        {
            throw std::logic_error("the kept eigenvectors have another layout or handle");
        }
        if (factor_info == 0)
        {
            // U^-H H U^-1 overwrites a copy of H in the handle's memory, its
            // eigenvectors Y go to the kept matrix and C = U^-1 Y are the
            // S-orthonormal eigenvectors of H, as phegvd computes them.
            ddla::vector<T> h_work = ModuleBase::ddla_device::to_device(handle, h_mat.p, desc);
            ddla::phegst(handle, uplo, this->nlocal, h_work.data(), desc, factor->data(), desc);
            ddla::pheevd(handle,
                         jobz,
                         uplo,
                         this->nlocal,
                         this->nbands,
                         h_work.data(),
                         desc,
                         eigen.data(),
                         vectors.data(),
                         vectors.desc(),
                         info);
            if (info == 0)
            {
                const char left = 'L';
                const char no_trans = 'N';
                const char non_unit = 'N';
                ddla::ptrtrs(handle,
                             left,
                             uplo,
                             no_trans,
                             non_unit,
                             this->nlocal,
                             this->nbands,
                             factor->data(),
                             desc,
                             vectors.data(),
                             vectors.desc());
                vectors.copy_to_host(psi.get_pointer());
            }
        }
    }
    catch (const std::exception& e)
    {
        const std::string message = std::string("LibDDLA generalized eigensolver failed: ") + e.what();
        ModuleBase::WARNING_QUIT("DiagoDdla::diag", message);
    }
    if (factor_info != 0)
    {
        const std::string message = "LibDDLA ppotrf returned info = " + std::to_string(factor_info)
                                    + ", the overlap matrix is not positive definite";
        ModuleBase::WARNING_QUIT("DiagoDdla::diag", message);
    }
    if (info != 0)
    {
        const std::string message = "LibDDLA pheevd returned info = " + std::to_string(info);
        ModuleBase::WARNING_QUIT("DiagoDdla::diag", message);
    }
    std::copy(eigen.begin(), eigen.begin() + this->nbands, eigenvalue_in);

    ModuleBase::timer::end("DiagoDdla", "diag_resident");
}

template class DiagoDdla<double>;
template class DiagoDdla<std::complex<double>>;

} // namespace hsolver

#endif // __DDLA
