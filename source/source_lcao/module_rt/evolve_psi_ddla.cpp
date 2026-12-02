#include "evolve_psi_ddla.h"

#include "norm_psi.h"
#include "propagator.h"
#include "source_base/constants.h"
#include "source_base/module_external/ddla_linalg.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"

#ifdef __DDLA
#include "source_base/module_external/ddla_context.h"
#include "source_base/module_external/ddla_device.h"

#include <ddla/ddla.h>
#endif

#include <algorithm>
#include <cstring>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace module_rt
{
#ifdef __MPI
namespace
{
using Complex = std::complex<double>;
using Matrix = ModuleBase::ddla_linalg::ResidentMatrix<Complex>;

// Bitwise equality of two local blocks of count elements.
bool same_bytes(const Complex* a, const Complex* b, const std::size_t count)
{
    return count == 0 || a == b || std::memcmp(a, b, count * sizeof(Complex)) == 0;
}
} // namespace

#endif // __MPI

struct ResidentPropagation::Impl
{
#ifdef __MPI
    // One matrix of one k-point in the memory of the GPU handle. last equals
    // the host last-step matrix while last_valid; current holds the newest
    // H(t+dt), S(t+dt) or psi(t+dt), equal to current_host while current_valid.
    struct Slot
    {
        std::unique_ptr<Matrix> last;
        std::unique_ptr<Matrix> current;
        std::vector<Complex> current_host;
        std::size_t count = 0;
        bool last_valid = false;
        bool current_valid = false;
    };

    struct KPoint
    {
        Slot slots[3];
    };

    const ModuleBase::DdlaContext* context = nullptr;
    int ictxt = -1;
    std::vector<KPoint> kpoints;
    std::size_t uploads = 0;
    std::size_t downloads = 0;

    static Slot& slot(KPoint& point, const LaststepMatrix which)
    {
        return point.slots[static_cast<int>(which)];
    }

#ifdef __DDLA
    KPoint& kpoint(const int ik, const ModuleBase::DdlaContext& ddla)
    {
        if (context == nullptr)
        {
            context = &ddla;
            ictxt = ddla.ictxt();
        }
        else if (context != &ddla || ictxt != ddla.ictxt())
        {
            throw std::logic_error("resident propagation matrices belong to another LibDDLA context or grid");
        }
        if (kpoints.size() <= static_cast<std::size_t>(ik))
        {
            kpoints.resize(ik + 1);
        }
        return kpoints[ik];
    }

    void upload(Matrix& matrix, const Complex* host, const std::size_t count)
    {
        matrix.refresh(host);
        if (count > 0)
        {
            ++uploads;
        }
    }

    void download(const Matrix& matrix, Complex* host, const std::size_t count)
    {
        matrix.copy_to_host(host);
        if (count > 0)
        {
            ++downloads;
        }
    }

    // The copy of the host last-step matrix host_last.
    const Matrix& last(Slot& slot, const Complex* host_last, const int* desc)
    {
        slot.count = ModuleBase::ddla_device::local_size(desc);
        if (!slot.last)
        {
            slot.last.reset(new Matrix(context, desc));
        }
        if (!slot.last_valid)
        {
            upload(*slot.last, host_last, slot.count);
            slot.last_valid = true;
        }
        return *slot.last;
    }

    // A copy of host: the last-step copy or the newest one when host equals
    // them, otherwise host uploaded into the newest copy.
    const Matrix& now(Slot& slot, const Complex* host, const Complex* host_last, const int* desc)
    {
        slot.count = ModuleBase::ddla_device::local_size(desc);
        if (slot.last_valid && same_bytes(host, host_last, slot.count))
        {
            return *slot.last;
        }
        if (slot.current_valid && same_bytes(host, slot.current_host.data(), slot.count))
        {
            return *slot.current;
        }
        if (!slot.current)
        {
            slot.current.reset(new Matrix(context, desc));
        }
        slot.current_valid = false;
        upload(*slot.current, host, slot.count);
        slot.current_host.assign(host, host + slot.count);
        slot.current_valid = true;
        return *slot.current;
    }

    // The newest copy, to be overwritten by a result.
    Matrix& output(Slot& slot, const int* desc)
    {
        slot.count = ModuleBase::ddla_device::local_size(desc);
        if (!slot.current)
        {
            slot.current.reset(new Matrix(context, desc));
        }
        slot.current_valid = false;
        return *slot.current;
    }
#endif // __DDLA
#endif // __MPI
};

#if defined(__MPI) && defined(__DDLA)
namespace
{
// c = alpha * a + beta * b on whole matrices of c's layout (c may alias an input).
void add(const ModuleBase::DdlaContext& ddla,
         const Complex& alpha,
         const Matrix& a,
         const Complex& beta,
         const Matrix& b,
         Matrix& c)
{
    const int* desc = c.desc();
    const char no_trans = 'N';
    ddla::pgeadd(ddla.handle(),
                 no_trans,
                 no_trans,
                 desc[2],
                 desc[3],
                 alpha,
                 a.data(),
                 1,
                 1,
                 a.desc(),
                 beta,
                 b.data(),
                 1,
                 1,
                 b.desc(),
                 c.data(),
                 1,
                 1,
                 desc);
}

// psi(t+dt) before normalization, with the operations of the host path of
// evolve_psi: half_Hmatrix, Propagator::compute_propagator_ddla and upsi for
// propagators 0, 1 and 2, solve_propagation for propagator 3.
void propagate(const int propagator,
               const Parallel_Blkcyclic& matrix_layout,
                                 const Parallel_Blkcyclic& wfc_layout,
                                 const Parallel_Blkcyclic& mo_repr_layout,
               const ModuleBase::DdlaContext& ddla,
               const int nband,
               const int nlocal,
               const double td_dt,
               const Matrix& h_now,
               const Matrix& s_now,
               const Matrix& h_last,
               const Matrix* s_last,
               const Matrix& psi_last,
               const Matrix* gauge,
               Matrix& psi)
{
    const ModuleBase::DdlaContext* context = &ddla;
    const int* desc = matrix_layout.desc();
    const Complex one(1.0, 0.0);
    const Complex zero(0.0, 0.0);
    const Complex half(0.5, 0.0);
    const Propagator prop(propagator, matrix_layout, td_dt);
    if (propagator == 2)
    {
        // ETRS uses H(t+dt), H(t) and S(t+dt) directly.
        Matrix u(context, desc);
        prop.compute_propagator_resident(s_now, h_now, &h_last, u);
        ModuleBase::ddla_linalg::gemm('N', 'N', nlocal, nband, nlocal, one, u, psi_last, zero, psi);
        return;
    }

    // (1) H(t+dt/2) = 0.5 * H(t) + 0.5 * H(t+dt), the same for S
    Matrix h_mid(context, desc);
    Matrix s_mid(context, desc);
    add(ddla, half, h_last, half, h_now, h_mid);
    add(ddla, half, *s_last, half, s_now, s_mid);

    if (propagator != 3)
    {
        // (2) U and (3) psi = U * psi(t)
        Matrix u(context, desc);
        prop.compute_propagator_resident(s_mid, h_mid, &h_last, u);
        ModuleBase::ddla_linalg::gemm('N', 'N', nlocal, nband, nlocal, one, u, psi_last, zero, psi);
        return;
    }

    // (2-3) solve (S + i*dt/4*H) psi = (S - i*dt/4*H) psi(t); the moving
    // gauge adds P_k to H(t+dt/2).
    if (gauge != nullptr)
    {
        add(ddla, one, h_mid, one, *gauge, h_mid);
    }
    const double dt_au = td_dt / ModuleBase::AU_to_FS;
    const Complex plus_coef(0.0, 0.25 * dt_au);
    const Complex minus_coef(0.0, -0.25 * dt_au);
    Matrix operator_a(context, desc);
    Matrix operator_b(context, desc);
    add(ddla, one, s_mid, plus_coef, h_mid, operator_a);
    add(ddla, one, s_mid, minus_coef, h_mid, operator_b);
    ModuleBase::ddla_linalg::gemm('N', 'N', nlocal, nband, nlocal, one, operator_b, psi_last, zero, psi);
    const ModuleBase::ddla_linalg::ResidentLU<Complex> operator_lu(operator_a);
    if (operator_lu.info() != 0)
    {
        throw std::runtime_error("singular propagation matrix, info = " + std::to_string(operator_lu.info()));
    }
    operator_lu.solve('L', nband, psi);
}
} // namespace
#endif // __MPI && __DDLA

ResidentPropagation::ResidentPropagation() : impl_(new Impl)
{
}

ResidentPropagation::~ResidentPropagation() = default;

void ResidentPropagation::evolve(const int ik,
                                 const int propagator,
                                 const int nband,
                                 const int nlocal,
                                 const Parallel_Blkcyclic& matrix_layout,
                                 const Parallel_Blkcyclic& wfc_layout,
                                 const Parallel_Blkcyclic& mo_repr_layout,
                                 const ModuleBase::DdlaContext& ddla,
                                 const double td_dt,
                                 const std::complex<double>* h_mat,
                                 const std::complex<double>* s_mat,
                                 const std::complex<double>* psi_k_laststep,
                                 const std::complex<double>* H_laststep,
                                 const std::complex<double>* S_laststep,
                                 const std::complex<double>* P_k,
                                 std::complex<double>* psi_k,
                                 double* ekb,
                                 std::ofstream& ofs_running,
                                 const EijOutputInfo& output_info)
{
#if defined(__MPI) && defined(__DDLA)
    ModuleBase::timer::start("module_rt", "evolve_psi_resident");

    const int* desc = matrix_layout.desc();
    const int* desc_wfc = wfc_layout.desc();
    const int* desc_eij = mo_repr_layout.desc();
    const Complex one(1.0, 0.0);
    const Complex zero(0.0, 0.0);
    const ModuleBase::DdlaContext* context = &ddla;

    // Host copy of the nband x nband matrices (normalization factors, Eij).
    const std::size_t len_eij = std::max<std::size_t>(mo_repr_layout.size(), 1);
    std::vector<Complex> eij_host(len_eij, zero);
    const std::size_t count_eij = ModuleBase::ddla_device::local_size(desc_eij);
    const std::size_t count_psi = ModuleBase::ddla_device::local_size(desc_wfc);

    try
    {
        if (propagator < 0 || propagator > 3)
        {
            throw std::invalid_argument("Method of RT-TDDFT propagator is wrong: " + std::to_string(propagator));
        }
        // S(t) enters only through S(t+dt/2), which ETRS does not use.
        const bool need_s_last = propagator != 2;
        const Matrix* h_now = nullptr;
        const Matrix* s_now = nullptr;
        const Matrix* h_last = nullptr;
        const Matrix* s_last = nullptr;
        const Matrix* psi_last = nullptr;
        Matrix* psi_out = nullptr;
        Impl::KPoint* point = nullptr;
        // A CPU handle works on host memory: borrow the host matrices.
        std::vector<std::unique_ptr<Matrix>> borrowed;
        if (ddla.on_gpu())
        {
            point = &impl_->kpoint(ik, ddla);
            Impl::Slot& h_slot = Impl::slot(*point, LaststepMatrix::hamiltonian);
            Impl::Slot& s_slot = Impl::slot(*point, LaststepMatrix::overlap);
            Impl::Slot& psi_slot = Impl::slot(*point, LaststepMatrix::wavefunction);
            h_last = &impl_->last(h_slot, H_laststep, desc);
            if (need_s_last)
            {
                s_last = &impl_->last(s_slot, S_laststep, desc);
            }
            psi_last = &impl_->last(psi_slot, psi_k_laststep, desc_wfc);
            h_now = &impl_->now(h_slot, h_mat, H_laststep, desc);
            s_now = &impl_->now(s_slot, s_mat, S_laststep, desc);
            psi_out = &impl_->output(psi_slot, desc_wfc);
        }
        else
        {
            borrowed.emplace_back(new Matrix(context, h_mat, desc));
            h_now = borrowed.back().get();
            borrowed.emplace_back(new Matrix(context, s_mat, desc));
            s_now = borrowed.back().get();
            borrowed.emplace_back(new Matrix(context, H_laststep, desc));
            h_last = borrowed.back().get();
            if (need_s_last)
            {
                borrowed.emplace_back(new Matrix(context, S_laststep, desc));
                s_last = borrowed.back().get();
            }
            borrowed.emplace_back(new Matrix(context, psi_k_laststep, desc_wfc));
            psi_last = borrowed.back().get();
            const bool copy_in = false;
            borrowed.emplace_back(new Matrix(context, psi_k, desc_wfc, copy_in));
            psi_out = borrowed.back().get();
        }
        std::unique_ptr<Matrix> gauge;
        if (propagator == 3 && P_k != nullptr)
        {
            gauge.reset(new Matrix(context, P_k, desc));
            if (ddla.on_gpu() && matrix_layout.size() > 0)
            {
                ++impl_->uploads;
            }
        }

        // (1)-(3) psi(t+dt) before normalization
        Matrix psi(context, desc_wfc);
        propagate(propagator, matrix_layout, wfc_layout, mo_repr_layout, ddla, nband, nlocal, td_dt, *h_now, *s_now, *h_last, s_last, *psi_last, gauge.get(), psi);

        // (4) normalize in the endpoint metric: psi <- psi * diag(1 / sqrt(psi^H S(t+dt) psi))
        Matrix work(context, desc_wfc);
        Matrix eij(context, desc_eij);
        ModuleBase::ddla_linalg::gemm('N', 'N', nlocal, nband, nlocal, one, *s_now, psi, zero, work);
        ModuleBase::ddla_linalg::gemm('C', 'N', nband, nband, nlocal, one, psi, work, zero, eij);
        if (ddla.on_gpu())
        {
            impl_->download(eij, eij_host.data(), count_eij);
            norm_psi_scaling(mo_repr_layout, nband, eij_host.data());
            impl_->upload(eij, eij_host.data(), count_eij);
        }
        else
        {
            eij.copy_to_host(eij_host.data());
            norm_psi_scaling(mo_repr_layout, nband, eij_host.data());
            eij.refresh(eij_host.data());
        }
        ModuleBase::ddla_linalg::gemm('N', 'N', nlocal, nband, nband, one, psi, eij, zero, *psi_out);

        // (5) Eij = psi^H H(t+dt) psi
        ModuleBase::ddla_linalg::gemm('N', 'N', nlocal, nband, nlocal, one, *h_now, *psi_out, zero, work);
        ModuleBase::ddla_linalg::gemm('C', 'N', nband, nband, nlocal, one, *psi_out, work, zero, eij);
        if (ddla.on_gpu())
        {
            impl_->download(eij, eij_host.data(), count_eij);
            impl_->download(*psi_out, psi_k, count_psi);
            Impl::Slot& psi_slot = Impl::slot(*point, LaststepMatrix::wavefunction);
            psi_slot.current_host.assign(psi_k, psi_k + count_psi);
            psi_slot.current_valid = true;
        }
        else
        {
            eij.copy_to_host(eij_host.data());
            psi_out->copy_to_host(psi_k);
        }
    }
    catch (const std::exception& e)
    {
        const std::string message = std::string("LibDDLA propagation failed: ") + e.what();
        ModuleBase::WARNING_QUIT("module_rt::ResidentPropagation::evolve", message);
    }

    ekb_from_eij(mo_repr_layout, nband, eij_host.data(), ekb, ofs_running, output_info);

    ModuleBase::timer::end("module_rt", "evolve_psi_resident");
#else
    (void)ik;
    (void)propagator;
    (void)nband;
    (void)nlocal;
    (void)matrix_layout;
    (void)wfc_layout;
    (void)mo_repr_layout;
    (void)ddla;
    (void)td_dt;
    (void)h_mat;
    (void)s_mat;
    (void)psi_k_laststep;
    (void)H_laststep;
    (void)S_laststep;
    (void)P_k;
    (void)psi_k;
    (void)ekb;
    (void)ofs_running;
    (void)output_info;
    ModuleBase::WARNING_QUIT("module_rt::ResidentPropagation::evolve", "ABACUS is built without LibDDLA support!");
#endif
}

void ResidentPropagation::commit(const int ik,
                                 const LaststepMatrix which,
                                 const std::complex<double>* value,
                                 const std::complex<double>* old_value)
{
#ifdef __MPI
    if (ik < 0 || static_cast<std::size_t>(ik) >= impl_->kpoints.size())
    {
        return;
    }
    Impl::Slot& slot = Impl::slot(impl_->kpoints[ik], which);
    if (slot.last_valid && same_bytes(value, old_value, slot.count))
    {
        return;
    }
    if (slot.current_valid && same_bytes(value, slot.current_host.data(), slot.count))
    {
        // The newest copy becomes the last-step copy; the old one is reused
        // as storage for the next newest matrix.
        std::swap(slot.last, slot.current);
        slot.last_valid = true;
        slot.current_valid = false;
        return;
    }
    slot.last_valid = false;
#else
    (void)ik;
    (void)which;
    (void)value;
    (void)old_value;
#endif
}

void ResidentPropagation::invalidate_laststep()
{
#ifdef __MPI
    for (Impl::KPoint& point: impl_->kpoints)
    {
        for (Impl::Slot& slot: point.slots)
        {
            slot.last_valid = false;
        }
    }
#endif
}

const std::complex<double>* ResidentPropagation::wavefunction(const int ik,
                                                              const std::complex<double>* host_psi) const
{
#ifdef __MPI
    if (ik < 0 || static_cast<std::size_t>(ik) >= impl_->kpoints.size())
    {
        return nullptr;
    }
    const Impl::Slot& slot = impl_->kpoints[ik].slots[static_cast<int>(LaststepMatrix::wavefunction)];
    if (!slot.current || !slot.current_valid)
    {
        return nullptr;
    }
    if (!same_bytes(host_psi, slot.current_host.data(), slot.count))
    {
        return nullptr;
    }
    return slot.current->data();
#else
    (void)ik;
    (void)host_psi;
    return nullptr;
#endif
}

void ResidentPropagation::release()
{
#ifdef __MPI
    impl_->kpoints.clear();
    impl_->context = nullptr;
    impl_->ictxt = -1;
#endif
}

std::size_t ResidentPropagation::uploads() const
{
#ifdef __MPI
    return impl_->uploads;
#else
    return 0;
#endif
}

std::size_t ResidentPropagation::downloads() const
{
#ifdef __MPI
    return impl_->downloads;
#else
    return 0;
#endif
}
} // namespace module_rt
