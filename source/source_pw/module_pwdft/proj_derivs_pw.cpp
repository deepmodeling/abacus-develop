#include "source_pw/module_pwdft/proj_derivs_pw.h"
#include "source_base/module_container/ATen/core/tensor_reserve.h"

#include "source_base/timer.h"
#include "source_pw/module_pwdft/kernels/projector_gradient_op.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace hamilt
{
template <typename Real, typename Device>
void ProjectorDerivs<Real, Device>::cal_deriv_phase(
    pseudopot_cell_vnl *pp,
    const UnitCell &cell,
    const ModulePW::PW_Basis_K &basis,
    const int &ik,
    const ModuleBase::Vector3<double> &a,
    const std::vector<ModuleBase::Vector3<double>> &ion_vel,
    const int &order,
    const Complex *sk,
    Complex *output)
{
    ModuleBase::timer::start("ProjectorDerivs", "cal_deriv_phase");
    if (pp->nkb == 0)
    {
        ModuleBase::timer::end("ProjectorDerivs", "cal_deriv_phase");
        return;
    }

    pp->ensure_grad_table(cell);
    const double dq = pp->table_dq();
    if (version_ != pp->table_version())
    {
        ct::reserve_buffer<Real, Device>(&radial_, pp->tab.getSize());
        ct::reserve_buffer<Real, Device>(&derivative_, pp->tab_dq.getSize());
        ct::reserve_buffer<Real, Device>(&moments_, pp->rad_mom.getSize());
        base_device::memory::cast_memory_op<Real, double, Device, base_device::DEVICE_CPU>()(
            moments_.template data<Real>(), pp->rad_mom.ptr, pp->rad_mom.getSize());
        base_device::memory::cast_memory_op<Real, double, Device, base_device::DEVICE_CPU>()(
            radial_.template data<Real>(), pp->tab.ptr, pp->tab.getSize());
        base_device::memory::cast_memory_op<Real, double, Device, base_device::DEVICE_CPU>()(
            derivative_.template data<Real>(), pp->tab_dq.ptr, pp->tab_dq.getSize());
        host_metadata_.clear();
        int atom = 0;
        for (int type = 0; type < cell.ntype; ++type)
        {
            for (int ia = 0; ia < cell.atoms[type].na; ++ia, ++atom)
            {
                for (int p = 0; p < cell.atoms[type].ncpp.nh; ++p)
                {
                    host_metadata_.push_back(type);
                    host_metadata_.push_back(static_cast<int>(pp->indv(type, p)));
                    host_metadata_.push_back(static_cast<int>(pp->nhtol(type, p)));
                    host_metadata_.push_back(static_cast<int>(pp->nhtolm(type, p)));
                    host_metadata_.push_back(atom);
                }
            }
        }
        ct::reserve_buffer<int, Device>(&metadata_, host_metadata_.size());
        base_device::memory::synchronize_memory_op<int, Device, base_device::DEVICE_CPU>()(
            metadata_.template data<int>(), host_metadata_.data(), host_metadata_.size());
        version_ = pp->table_version();
    }

    // Second derivatives are needed only by RT-TDDFT nuclear inertia, so ordinary velocity calls keep first-order
    // storage.
    const Real *second = nullptr;
    const Real *moments = moments_.template data<Real>();
    if (order == 2)
    {
        pp->ensure_hess(cell);
        if (hess_ver_ != pp->table_version())
        {
            ct::reserve_buffer<Real, Device>(&second_, pp->tab_d2.getSize());
            base_device::memory::cast_memory_op<Real, double, Device, base_device::DEVICE_CPU>()(
                second_.template data<Real>(), pp->tab_d2.ptr, pp->tab_d2.getSize());
            hess_ver_ = pp->table_version();
        }
        second = second_.template data<Real>();
    }

    const int npw = basis.npwk[ik];
    if (npw == 0)
    {
        ModuleBase::timer::end("ProjectorDerivs", "cal_deriv_phase");
        return;
    }

    const std::int64_t momentum_elements = 3 * static_cast<std::int64_t>(npw);
    hamilt::ProjectorRange<Real> range;
    double vmax = 0.0;
    for (const ModuleBase::Vector3<double> &vel : ion_vel)
    {
        vmax = std::max(vmax, vel.norm());
        range.velocity(static_cast<Real>(vel.x));
        range.velocity(static_cast<Real>(vel.y));
        range.velocity(static_cast<Real>(vel.z));
    }

    // A null velocity pointer selects the ordinary momentum gradient used by ground-state velocity operators.
    Real *vel = nullptr;
    if (!ion_vel.empty())
    {
        const std::int64_t size = 3 * static_cast<std::int64_t>(ion_vel.size());
        ct::reserve_buffer<Real, Device>(&vel_, size);
        vel = vel_.template data<Real>();
        base_device::memory::cast_memory_op<Real, double, Device, base_device::DEVICE_CPU>()(
            vel, reinterpret_cast<const double *>(ion_vel.data()), size);
    }

    const Real grid_dq = static_cast<Real>(dq);
    const Real tpiba = static_cast<Real>(cell.tpiba);
    const Real speed = static_cast<Real>(vmax);
    Real max_q2 = 0;
    host_q_.resize(momentum_elements);
    for (int ig = 0; ig < npw; ++ig)
    {
        const ModuleBase::Vector3<double> q = basis.getgpluskcar(ik, ig) + a / cell.tpiba;
        for (int d = 0; d < 3; ++d)
        {
            host_q_[3 * static_cast<std::int64_t>(ig) + d] = static_cast<Real>(q[d]);
        }
        const Real *v = host_q_.data() + 3 * static_cast<std::int64_t>(ig);
        range.include(v[0], v[1], v[2]);
        const Real q2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        if (!std::isfinite(q2))
        {
            pp->check_vnl_index(q2, true);
        }
        max_q2 = std::max(max_q2, q2);
    }
    // The largest squared norm determines the last interpolation interval.
    const Real position = (std::sqrt(max_q2) * tpiba + speed) / grid_dq;
    const double upper = static_cast<double>(position) * (1.0 + 8.0 * std::numeric_limits<Real>::epsilon());
    pp->check_vnl_index(upper, true);
    ct::reserve_buffer<Real, Device>(&momentum_, momentum_elements);
    base_device::memory::synchronize_memory_op<Real, Device, base_device::DEVICE_CPU>()(
        momentum_.template data<Real>(), host_q_.data(), momentum_elements);

    // Select a compiled derivative order before launching the shared CPU/GPU evaluator.
    const bool extended = range.extended(pp->lmaxkb, tpiba, speed);
    const int *meta = metadata_.template data<int>();
    const Real *q = momentum_.template data<Real>();
    const Real *radial = radial_.template data<Real>();
    const Real *first = derivative_.template data<Real>();
    if (order == 1)
    {
        proj_eval_op<Real, Device, 1>()(
            npw, basis.npwk_max, pp->nkb, pp->tab.getBound2(), pp->tab.getBound3(), grid_dq, tpiba, meta, q, vel,
            radial, first, second, moments, sk, output, extended);
    }
    else
    {
        proj_eval_op<Real, Device, 2>()(
            npw, basis.npwk_max, pp->nkb, pp->tab.getBound2(), pp->tab.getBound3(), grid_dq, tpiba, meta, q, vel,
            radial, first, second, moments, sk, output, extended);
    }
    ModuleBase::timer::end("ProjectorDerivs", "cal_deriv_phase");
}

template <typename Real, typename Device>
void ProjectorDerivs<Real, Device>::cal_proj_derivs(
    pseudopot_cell_vnl *pp,
    const UnitCell &cell,
    const ModulePW::PW_Basis_K &basis,
    const int &ik,
    const ModuleBase::Vector3<double> &a,
    const std::vector<ModuleBase::Vector3<double>> &vel,
    const int &order,
    Complex *output)
{
    const int64_t size = static_cast<int64_t>(cell.nat) * basis.npwk[ik];
    ct::reserve_buffer<Complex, Device>(&structure_, size);
    Complex *sk = structure_.template data<Complex>();
    if (basis.npwk[ik] > 0 && pp->nkb > 0)
    {
        pp->psf->get_sk(static_cast<Device *>(nullptr), ik, &basis, sk);
    }
    cal_deriv_phase(pp, cell, basis, ik, a, vel, order, sk, output);
}

template class ProjectorDerivs<float, base_device::DEVICE_CPU>;
template class ProjectorDerivs<double, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class ProjectorDerivs<float, base_device::DEVICE_GPU>;
template class ProjectorDerivs<double, base_device::DEVICE_GPU>;
#endif
} // namespace hamilt
