#include "elecstate_pw.h"

#include "source_estate/module_charge/chg_parallel.h"

namespace elecstate {

template<typename T, typename Device>
void ElecStatePW<T, Device>::cal_tau(const psi::Psi<T, Device>& psi)
{
    ModuleBase::TITLE("ElecStatePW", "cal_tau");
    for(int is=0; is<PARAM.inp.nspin; is++)
    {
        setmem_var_op()(this->kin_r[is], 0,  this->charge->nrxx);
    }

    for (int ik = 0; ik < psi.get_nk(); ++ik)
    {
        psi.fix_k(ik);
        int npw = psi.get_current_ngk();
        int current_spin = 0;
        if (PARAM.inp.nspin == 2)
        {
            current_spin = this->klist->isk[ik];
        }
        int nbands = psi.get_nbands();
        for (int ibnd = 0; ibnd < nbands; ibnd++)
        {
            this->basis->recip_to_real(this->ctx, &psi(ibnd,0), this->wfcr, ik);

            const Real w1 = static_cast<Real>(this->wg(ik, ibnd) / ucell->omega);

            // kinetic energy density
            for (int j = 0; j < 3; j++)
            {
                // Taoni fix 20261205: Clear wfcr using its allocated size.
                // charge->nrxx can exceed this size on a double grid.
                setmem_complex_op()(this->wfcr, 0, this->basis->nmaxgr);

                meta_op()(this->ctx,
                            ik,
                            j,
                            npw,
                            this->basis->npwk_max,
                            static_cast<Real>(ucell->tpiba),
                            this->basis->template get_gcar_data<Real>(),
                            this->basis->template get_kvec_c_data<Real>(),
                            &psi(ibnd, 0),
                            this->wfcr);

                this->basis->recip_to_real(this->ctx, this->wfcr, this->wfcr, ik);

                // Derivatives use the smooth grid; kin_r retains the dense-grid spin stride.
                elecstate_pw_op()(this->ctx, current_spin, this->basis->nrxx, this->charge->nrxx, w1, this->kin_r, this->wfcr);
            }
        }
    }
    if (PARAM.inp.device == "gpu" || PARAM.inp.precision == "single") {
        for (int ii = 0; ii < PARAM.inp.nspin; ii++) {
            castmem_var_d2h_op()(this->charge->kin_r[ii], this->kin_r[ii], this->charge->nrxx);
        }
    }
    this->tau_to_dense();
#ifdef __MPI
    module_charge::kin_r_mpi(*this->charge,
                             PARAM.inp.kpar,
                             PARAM.globalv.all_ks_run,
                             PARAM.inp.bndpar,
                             PARAM.inp.nspin);
#endif
    ModuleBase::TITLE("ElecStatePW", "cal_tau");
}

// Taoni add 20261204: Fix meta-GGA double grid
template <typename T, typename Device>
void ElecStatePW<T, Device>::tau_to_dense()
{
    if (this->rhopw_smooth == this->charge->rhopw)
    {
        return;
    }

    // Dense reciprocal coefficients start with the smooth basis in the same local order.
    std::vector<std::complex<double>> tau_g(this->charge->rhopw->npw, std::complex<double>(0.0, 0.0));
    for (int is = 0; is < this->charge->nspin; ++is)
    {
        this->rhopw_smooth->real2recip(this->charge->kin_r[is], tau_g.data());
        this->charge->rhopw->recip2real(tau_g.data(), this->charge->kin_r[is]);
    }
}

template class ElecStatePW<std::complex<float>, base_device::DEVICE_CPU>;
template class ElecStatePW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class ElecStatePW<std::complex<float>, base_device::DEVICE_GPU>;
template class ElecStatePW<std::complex<double>, base_device::DEVICE_GPU>;
#endif 
} // namespace elecstate
