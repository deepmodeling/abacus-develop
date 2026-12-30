#include "hamilt_pw.h"

#include "op_pw_ekin.h"
#include "op_pw_exx.h"
#include "op_pw_meta.h"
#include "op_pw_nl.h"
#include "op_pw_proj.h"
#include "op_pw_veff.h"
#include "source_base/global_function.h"
#include "source_base/global_variable.h"
#include "source_base/parallel_reduce.h"
#include "source_estate/module_pot/pot_pcc.h"
#include "source_hamilt/module_xc/general_exx_info.h" // for General_Exx_Info type
#include "source_io/module_parameter/parameter.h"
#include "source_pw/module_rt/op_pw_ekin_td.h"
#include "source_pw/module_rt/op_pw_nl_td.h"

namespace hamilt
{

template <typename T, typename Device>
HamiltPW<T, Device>::HamiltPW(
    elecstate::Potential *pot_in,
    ModulePW::PW_Basis_K *wfc_basis,
    K_Vectors *pkv,
    pseudopot_cell_vnl *nlpp,
    Plus_U_Base *p_dftu,
    const UnitCell *ucell,
    const General_Exx_Info *exx_info)
    : ucell(ucell)
{
    this->classname = "HamiltPW";
    this->ppcell = nlpp;
    this->qq_nt = this->ppcell->template get_qq_nt_data<Real>();
    this->qq_so = this->ppcell->template get_qq_so_data<Real>();
    this->vkb = this->ppcell->template get_vkb_data<Real>();
    const Real tpiba2 = static_cast<Real>(ucell->tpiba2);
    const Real tpiba = static_cast<Real>(ucell->tpiba);
    const int *isk = pkv->isk.data();
    const Real *gk2 = wfc_basis->get_gk2_data<Real>();
    const Input_para &input = PARAM.inp;
    const bool is_tddft = input.esolver_type == "tddft";
    const bool velocity_gauge = is_tddft && input.td_stype == 1;
    Veff<OperatorPW<T, Device>> *veff = nullptr;
    TDEkineticPW<T, Device> *td_ekinetic = nullptr;
    TDNonlocalPW<T, Device> *td_nonlocal = nullptr;

    if (PARAM.inp.t_in_h)
    {
        // Operator<double>* ekinetic = new Ekinetic<OperatorLCAO<double>>
        Operator<T, Device> *ekinetic =
            new Ekinetic<OperatorPW<T, Device>>(tpiba2, gk2, wfc_basis->nks, wfc_basis->npwk_max);
        if (this->ops == nullptr)
        {
            this->ops = ekinetic;
        }
        else
        {
            this->ops->add(ekinetic);
        }

        // Add the velocity-gauge kinetic correction 2*A*p + A^2.
        if (velocity_gauge)
        {
            td_ekinetic = new TDEkineticPW<T, Device>(wfc_basis);

            if (this->ops == nullptr)
            {
                this->ops = td_ekinetic;
            }
            else
            {
                this->ops->add(td_ekinetic);
            }
        }
    }
    if (input.vl_in_h)
    {
        std::vector<std::string> pot_register_in;
        if (input.vion_in_h)
        {
            pot_register_in.push_back("local");
        }
        if (input.vh_in_h)
        {
            pot_register_in.push_back("hartree");
        }
        // no variable can choose xc, maybe it is necessary
        pot_register_in.push_back("xc");
        if (input.imp_sol == 1)
        {
            pot_register_in.push_back("surchem");
        }
        if (input.imp_sol == 2)
        {
            pot_register_in.push_back("sccs");
        }
        if (input.assume_isolated == "pcc_0d")
        {
            pot_register_in.push_back("pcc");
        }
        if (input.assume_isolated == "pcc_2d")
        {
            const int count = pkv->get_nks();
            elecstate::PotPcc::validate_kpoints(pkv->kvec_d, count, input.pcc_2d_axis);
            pot_register_in.push_back("pcc_2d");
        }
        if (input.efield_flag)
        {
            pot_register_in.push_back("efield");
        }
        if (input.gate_flag)
        {
            pot_register_in.push_back("gatefield");
        }
        if (is_tddft)
        {
            pot_register_in.push_back("tddft");
        }
        if (PARAM.inp.ml_exx) // sunliang
        {
            pot_register_in.push_back("ml_exx");
        }
        // DFT-1/2
        if (PARAM.inp.dfthalf_type == 1)
        {
            pot_register_in.push_back("dfthalf");
        }
        // only Potential is not empty, Veff and Meta are available
        if (pot_register_in.size() > 0)
        {
            // register Potential by gathered operator
            pot_in->pot_register(pot_register_in, input);
            veff = new Veff<OperatorPW<T, Device>>(
                isk, pot_in->get_veff_smooth_data<Real>(), pot_in->get_veff_smooth().nr, pot_in->get_veff_smooth().nc,
                wfc_basis);
            if (this->ops == nullptr)
            {
                this->ops = veff;
            }
            else
            {
                this->ops->add(veff);
            }
            Operator<T, Device> *meta = new Meta<OperatorPW<T, Device>>(
                tpiba, isk, pot_in->get_vofk_smooth_data<Real>(), pot_in->get_vofk_smooth().nr,
                pot_in->get_vofk_smooth().nc, wfc_basis);
            this->ops->add(meta);
        }
    }
    if (PARAM.inp.vnl_in_h)
    {
        Operator<T, Device> *nonlocal = nullptr;

        // Both gauges require atomic velocity phases in the RT nonlocal operator.
        if (is_tddft)
        {
            td_nonlocal = new TDNonlocalPW<T, Device>(isk, this->ppcell, ucell, wfc_basis);
            nonlocal = td_nonlocal;
        }
        else
        {
            // Ground-state calculations use the standard nonlocal operator.
            nonlocal = new Nonlocal<OperatorPW<T, Device>>(isk, this->ppcell, ucell, wfc_basis);
        }

        if (this->ops == nullptr)
        {
            this->ops = nonlocal;
        }
        else
        {
            this->ops->add(nonlocal);
        }
    }
    const bool cal_delta_spin = PARAM.inp.sc_mag_switch;
    const int dft_plus_u = PARAM.inp.dft_plus_u;
    if (cal_delta_spin || dft_plus_u)
    {
        const int nspin = PARAM.inp.nspin;
        const bool cal_dftu = dft_plus_u > 0;
        Operator<T, Device> *onsite_proj =
            new OnsiteProj<OperatorPW<T, Device>>(isk, ucell, p_dftu, nspin, cal_delta_spin, cal_dftu);
        this->ops->add(onsite_proj);
    }
    if (exx_info && exx_info->cal_exx)
    {
        op_exx_ = new OperatorEXXPW<T, Device>(
            isk, wfc_basis, pot_in->get_rho_basis(), pkv, ucell, *exx_info, PARAM.inp.nspin, GlobalV::MY_RANK);
        if (this->ops == nullptr)
        {
            this->ops = op_exx_;
        }
        else
        {
            this->ops->add(op_exx_);
        }
    }
    if (is_tddft)
    {
        td_op_.reset(new pw::TDHamiltPW<T, Device>(this, *wfc_basis, input, veff, td_ekinetic, td_nonlocal));
    }
}

template <typename T, typename Device>
HamiltPW<T, Device>::~HamiltPW()
{
    td_op_.reset();
    if (this->ops != nullptr)
    {
        delete this->ops;
    }
}

template <typename T, typename Device>
void HamiltPW<T, Device>::updateHk(const int ik)
{
    ModuleBase::TITLE("HamiltPW", "updateHk");
    this->ops->init(ik);
    ModuleBase::TITLE("HamiltPW", "updateHk");
}

// This routine applies the S matrix to m wavefunctions psi and puts
// the results in spsi.
// Requires the products of psi with all beta functions in array
// becp(nkb,m) (maybe calculated in hPsi).
template <typename T, typename Device>
void HamiltPW<T, Device>::sPsi(
    const T *psi_in, // psi
    T *spsi,         // spsi
    const int nrow,  // dimension of spsi: nbands * nrow
    const int npw,   // number of plane waves
    const int nbands // number of bands
) const
{
    ModuleBase::TITLE("HamiltPW", "sPsi");

    const T one{1, 0};
    const T zero{0, 0};

    syncmem_op()(spsi, psi_in, static_cast<size_t>(nbands * nrow));
    if (PARAM.globalv.use_uspp)
    {
        T *becp = nullptr;
        T *ps = nullptr;
        // psi updated, thus update <beta|psi>
        if (this->ppcell->nkb > 0)
        {
            resmem_complex_op()(becp, nbands * this->ppcell->nkb, "Hamilt<PW>::becp");
            char transa = 'C';
            char transb = 'N';
            if (nbands == 1)
            {
                int inc = 1;
                gemv_op()(
                    transa, npw, this->ppcell->nkb, &one, this->vkb, this->ppcell->vkbnc, psi_in, inc, &zero, becp,
                    inc);
            }
            else
            {
                gemm_op()(
                    transa, transb, this->ppcell->nkb, nbands, npw, &one, this->vkb, this->ppcell->vkbnc, psi_in, nrow,
                    &zero, becp, this->ppcell->nkb);
            }

            Parallel_Reduce::reduce_pool(becp, this->ppcell->nkb * nbands);
        }

        resmem_complex_op()(ps, this->ppcell->nkb * nbands, "Hamilt<PW>::ps");
        setmem_complex_op()(ps, 0, this->ppcell->nkb * nbands);

        // spsi = psi + sum qq <beta|psi> |beta>
        // qq <beta|psi>
        char transa = 'N';
        char transb = 'N';
        for (int it = 0; it < ucell->ntype; it++)
        {
            Atom *atoms = &ucell->atoms[it];
            if (atoms->ncpp.tvanp)
            {
                const int nh = atoms->ncpp.nh;
                T *qqc = nullptr;
                resmem_complex_op()(qqc, nh * nh, "Hamilt<PW>::qqc");
                std::vector<T> qqc_host(nh * nh);
                const double *qq_now_host = &this->ppcell->qq_nt.ptr[it * this->ppcell->nhm * this->ppcell->nhm];

                for (int i = 0; i < nh; i++)
                {
                    for (int j = 0; j < nh; j++)
                    {
                        const int source_index = i * this->ppcell->nhm + j;
                        const int target_index = i * nh + j;

                        qqc_host[target_index] = static_cast<Real>(qq_now_host[source_index]) * one;
                    }
                }

                syncmem_complex_h2d_op()(qqc, qqc_host.data(), qqc_host.size());

                for (int ia = 0; ia < atoms->na; ia++)
                {
                    const int iat = ucell->itia2iat(it, ia);
                    gemm_op()(
                        transa, transb, nh, nbands, nh, &one, qqc, nh, &becp[this->ppcell->indv_ijkb0[iat]],
                        this->ppcell->nkb, &zero, &ps[this->ppcell->indv_ijkb0[iat]], this->ppcell->nkb);
                }
                delmem_complex_op()(qqc);
            }
        }

        if (nbands == 1)
        {
            const int inc = 1;
            gemv_op()(transa, npw, this->ppcell->nkb, &one, this->vkb, this->ppcell->vkbnc, ps, inc, &one, spsi, inc);
        }
        else
        {
            gemm_op()(
                transa, transb, npw, nbands, this->ppcell->nkb, &one, this->vkb, this->ppcell->vkbnc, ps,
                this->ppcell->nkb, &one, spsi, nrow);
        }
        delmem_complex_op()(ps);
        delmem_complex_op()(becp);
    }
}

template class HamiltPW<std::complex<float>, base_device::DEVICE_CPU>;
template class HamiltPW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class HamiltPW<std::complex<float>, base_device::DEVICE_GPU>;
template class HamiltPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif

} // namespace hamilt
