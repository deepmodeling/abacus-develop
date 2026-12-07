#include "sto_hamilt_pw.h"
#include "source_base/parallel_reduce.h"
#include <limits>
#include "kernels/hpsi_norm_op.h"
#include "source_base/timer.h"

#include <functional>

template <typename T, typename Device>
StoHamiltPW<T, Device>::StoHamiltPW(
    elecstate::Potential *pot_in,
    ModulePW::PW_Basis_K *wfc_basis,
    K_Vectors *p_kv,
    pseudopot_cell_vnl *nlpp,
    const UnitCell *ucell,
    const int &npol,
    Real *emin_in,
    Real *emax_in)
    // nonlocal_field is only used by RT-TDDFT velocity gauge.
    : hamilt::HamiltPW<T, Device>(pot_in, wfc_basis, p_kv, nlpp, nullptr, ucell, nullptr, true), ngk(p_kv->ngk)
{
    potential_context = pot_in;
    basis_context = wfc_basis;
    this->classname = "StoHamiltPW";
    this->npwk_max = wfc_basis->npwk_max;
    this->npol = npol;
    this->emin = emin_in;
    this->emax = emax_in;
}

template <typename T, typename Device>
void StoHamiltPW<T, Device>::hPsi(const T *psi_in, T *hpsi, const int &nbands)
{
    std::function<void(const hamilt::Operator<T, Device> *, const bool &)> call_act =
        [&, this](const hamilt::Operator<T, Device> *op, const bool &is_first_node) -> void
    { op->act(nbands, this->npwk_max, this->npol, psi_in, hpsi, this->ngk[op->get_ik()], is_first_node); };

    ModuleBase::timer::start("StoHamiltPW", "hPsi");
    call_act(this->ops, true); // first node
    hamilt::Operator<T, Device> *node((hamilt::Operator<T, Device> *)this->ops->next_op);
    while (node != nullptr)
    {
        call_act(node, false); // other nodes
        node = (hamilt::Operator<T, Device> *)(node->next_op);
    }
    ModuleBase::timer::end("StoHamiltPW", "hPsi");

    return;
}

template <typename T, typename Device>
void StoHamiltPW<T, Device>::hPsi_norm(const T *psi_in, T *hpsi_norm, const int &nbands)
{
    ModuleBase::timer::start("StoHamiltPW", "hPsi_norm");

    this->hPsi(psi_in, hpsi_norm, nbands);

    const int ik = this->ops->get_ik();
    const int npwk_max = this->npwk_max;
    const int npwk = this->ngk[ik];
    const Real emin = *this->emin;
    const Real emax = *this->emax;
    const Real Ebar = (emin + emax) / 2;
    const Real DeltaE = (emax - emin) / 2;

    hamilt::hpsi_norm_op<Real, Device>()(this->ctx, nbands, npwk_max, npwk, Ebar, DeltaE, hpsi_norm, psi_in);
    ModuleBase::timer::end("StoHamiltPW", "hPsi_norm");
}


template <typename T, typename Device>
ModuleIO::NonlocalBounds StoHamiltPW<T, Device>::nonlocal_bounds(const int ik) const
{
    ModuleIO::NonlocalBounds out;
    const pseudopot_cell_vnl* pp = this->ppcell;
    if (pp == nullptr || this->ucell == nullptr || this->npwk_max <= 0)
    {
        return out;
    }
    if (pp->nkb == 0)
    {
        out.ok = true;
        return out;
    }
    const int nkb = pp->nkb;
    const int lda = this->npwk_max;
    // Projectors of this k.  The same convention as the nonlocal operator itself is
    // used here (matching Device and ctx, device buffer), so nothing is recomputed on
    // the host for a GPU build; only the m x m bound itself is a host calculation, and
    // it runs only on the fallback path.
    // getvnl is templated on the *real* type, and writes std::complex<Real>
    using cplx = std::complex<Real>;
    using resmem_op = base_device::memory::resize_memory_op<cplx, Device>;
    using delmem_op = base_device::memory::delete_memory_op<cplx, Device>;
    using syncmem_d2h_op = base_device::memory::synchronize_memory_op<cplx, base_device::DEVICE_CPU, Device>;
    cplx* vkb_dev = nullptr;
    const size_t vkb_size = static_cast<size_t>(nkb) * lda;
    resmem_op()(vkb_dev, vkb_size);
    const ModuleBase::Vector3<double> vec_pot(0.0, 0.0, 0.0);
    const std::vector<ModuleBase::Vector3<double>> ion_vel;
    pp->template getvnl<Real, Device>(this->ctx, *this->ucell, ik, vec_pot, ion_vel, vkb_dev, lda);
    std::vector<cplx> vkb_native(vkb_size, cplx(0.0, 0.0));
    syncmem_d2h_op()(vkb_native.data(), vkb_dev, vkb_size);
    delmem_op()(vkb_dev);
    // the bound itself is a small host calculation (m x m) and runs on the fallback path
    std::vector<std::complex<double>> vkb_host(vkb_size, std::complex<double>(0.0, 0.0));
    for (size_t i = 0; i < vkb_size; ++i)
    {
        vkb_host[i] = std::complex<double>(static_cast<double>(vkb_native[i].real()),
                                           static_cast<double>(vkb_native[i].imag()));
    }

    const UnitCell& cell = *this->ucell;
    std::vector<int> na(cell.ntype, 0);
    std::vector<int> nh(cell.ntype, 0);
    for (int it = 0; it < cell.ntype; ++it)
    {
        na[it] = cell.atoms[it].na;
        nh[it] = cell.atoms[it].ncpp.nh;
    }
    out = ModuleIO::nonlocal_operator_bounds(vkb_host.data(),
                                             lda,
                                             this->ngk[ik],
                                             nkb,
                                             pp->deeq.ptr,
                                             pp->deeq.getBound2(),
                                             pp->deeq.getBound3(),
                                             pp->deeq.getBound4(),
                                             pp->deeq.getBound1(), // nspin: the bracket is the union
                                             cell.ntype,
                                             na.data(),
                                             nh.data());
    return out;
}

template <typename T, typename Device>
ModuleIO::NonlocalBounds StoHamiltPW<T, Device>::spectral_bounds(const int ik) const
{
    ModuleIO::NonlocalBounds bounds = nonlocal_bounds(ik);
    if (!bounds.ok) { return bounds; }
    const auto& potential = potential_context->get_eff_v();
    double lo = std::numeric_limits<double>::max();
    double hi = -std::numeric_limits<double>::max();
    for (int i = 0; i < potential.nr * potential.nc; ++i)
    {
        lo = std::min(lo, potential.c[i]);
        hi = std::max(hi, potential.c[i]);
    }
    double kinetic_max = 0.0;
    for (int ig = 0; ig < ngk[ik]; ++ig)
    {
        const double kinetic = basis_context->getgk2(ik, ig) * basis_context->tpiba2;
        kinetic_max = std::max(kinetic_max, kinetic);
    }
    Parallel_Reduce::reduce_min_pool(basis_context->poolnproc, lo);
    Parallel_Reduce::reduce_max_pool(basis_context->poolnproc, hi);
    Parallel_Reduce::reduce_max_pool(basis_context->poolnproc, kinetic_max);
    bounds.lo += lo;
    bounds.hi += hi + kinetic_max;
    return bounds;
}

// Instantiate only after all member definitions, including the spectral bracket.
template class StoHamiltPW<std::complex<float>, base_device::DEVICE_CPU>;
template class StoHamiltPW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class StoHamiltPW<std::complex<float>, base_device::DEVICE_GPU>;
template class StoHamiltPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif
