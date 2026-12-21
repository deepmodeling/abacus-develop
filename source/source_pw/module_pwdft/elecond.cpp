#include "elecond.h"

#include "source_base/global_function.h"
#include "source_base/global_variable.h"
#include "source_base/kernels/math_kernel_op.h"
#include "source_base/module_device/types.h"
#include "source_base/module_out/binstream.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_device.h"
#include "source_base/parallel_reduce.h"
#include "source_estate/module_pot/potential_new.h"
#include "source_estate/occupy.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_parameter/parameter.h"

#include <memory>
#include <vector>

//------------------------------------------------------------------
// hbar = 6.62607015e-34/2pi
// e    = 1.6021766208e-19
// a    = 5.2917721067e-11
// m    = 9.1093897e-31
// 1 ha   = hbar^2/m/a^2/e  = 27.21136857564 eV
// 1 ry   = hbar^2/2m/a^2/e = 13.60568428782 eV = 2.17987092759e-18 J
// 1 t(ry^-1) = hbar/ry/e    = 4.837771834548454e-17 s
// factor = hbar*e^2/a^5/m^2*t^2  = 1.839939223835727e+07  (1 a.u. = 1.84e7 Sm^-1)
// 1 a.u. = factor*(2.17987092759e-18)^2/e^2 = 3.40599696130e+09 Wm^-1
// k = 1.380649e-23
// e/k = 11604.518026 , 1 eV = 11604.5 K
//------------------------------------------------------------------
#define TWOSQRT2LN2 2.354820045030949 // FWHM = 2sqrt(2ln2) * \sigma
#define FACTOR 1.839939223835727e7

template <typename FPTYPE, typename Device>
EleCond<FPTYPE, Device>::EleCond(
    UnitCell *p_ucell_in,
    K_Vectors *p_kv_in,
    elecstate::ElecState *p_elec_in,
    ModulePW::PW_Basis_K *p_wfcpw_in,
    psi::Psi<std::complex<FPTYPE>, Device> *p_psi_in,
    pseudopot_cell_vnl *p_ppcell_in)
{
    this->p_ppcell = p_ppcell_in;
    this->p_ucell = p_ucell_in;
    this->p_wfcpw = p_wfcpw_in;
    this->p_kv = p_kv_in;
    this->p_elec = p_elec_in;
    this->p_psi = p_psi_in;
}

template <typename FPTYPE, typename Device>
void EleCond<FPTYPE, Device>::KG(
    const int &smear_type,
    const double &fwhmin,
    const double &wcut,
    const double &dw_in,
    const double &dt_in,
    const bool &nonlocal,
    const bool &mgga_vel,
    ModuleBase::matrix &wg,
    const hamilt::OperatorEXXPW<std::complex<FPTYPE>, Device> *exx_op)
{
    //-----------------------------------------------------------
    //               KS conductivity
    //-----------------------------------------------------------
    std::cout << "Calculating conductivity..." << std::endl;
    int nw = ceil(wcut / dw_in);
    double dw = dw_in / ModuleBase::Ry_to_eV; // converge unit in eV to Ry
    double sigma = fwhmin / TWOSQRT2LN2 / ModuleBase::Ry_to_eV;
    const double gamma = fwhmin / 2.0 / ModuleBase::Ry_to_eV;
    double dt = dt_in;           // unit in a.u., 1 a.u. = 4.837771834548454e-17 s
    const double expfactor = 23; // exp(-23) = 1e-10
    int nt = 0;                  // set nt empirically
    if (smear_type == 1)
    {
        nt = ceil(sqrt(2 * expfactor) / sigma / dt);
    }
    else if (smear_type == 2)
    {
        nt = ceil(expfactor / gamma / dt);
    }
    else
    {
        ModuleBase::WARNING_QUIT("ESolver_KS_PW::calcondw", "smear_type should be 0 or 1");
    }
    std::cout << "nw: " << nw << " ; dw: " << dw * ModuleBase::Ry_to_eV << " eV" << std::endl;
    std::cout << "nt: " << nt << " ; dt: " << dt << " a.u.(ry^-1)" << std::endl;
    assert(nw >= 1);
    assert(nt >= 1);
    const int nk = this->p_kv->get_nks();

    std::vector<double> ct11(nt, 0);
    std::vector<double> ct12(nt, 0);
    std::vector<double> ct22(nt, 0);

    using Real = typename GetTypeReal<FPTYPE>::type;
    const Real *vtau_ptr = (mgga_vel && this->p_elec != nullptr && this->p_elec->pot != nullptr)
                               ? this->p_elec->pot->template get_vofk_smooth_data<Real>()
                               : nullptr;
    const int vtau_col = (mgga_vel && this->p_elec != nullptr && this->p_elec->pot != nullptr)
                             ? this->p_elec->pot->get_vofk_smooth().nc
                             : 0;
    const int vtau_row = (mgga_vel && this->p_elec != nullptr && this->p_elec->pot != nullptr)
                             ? this->p_elec->pot->get_vofk_smooth().nr
                             : 0;
    if (mgga_vel && XC_Functional::get_ked_flag() && (vtau_ptr == nullptr || vtau_col <= 0 || vtau_row <= 0))
    {
        ModuleBase::WARNING_QUIT(
            "EleCond::KG", "meta-GGA velocity correction is requested, but v_tau data is unavailable");
    }
    hamilt::Velocity<FPTYPE, Device> velop(
        this->p_wfcpw, this->p_kv->isk.data(), this->p_ppcell, this->p_ucell, nonlocal, vtau_ptr, vtau_col, vtau_row);
    double decut = (wcut + fwhmin) / ModuleBase::Ry_to_eV;
    std::cout << "Recommended dt: " << 0.25 * M_PI / decut << " a.u." << std::endl;
    const bool multi_pool = exx_op != nullptr && this->p_kv->para_k.kpar > 1;
    if (multi_pool)
    {
        const int nbands = wg.nc;
        const int npol = this->p_psi->get_npol();
        const int n_npwx = nbands * npol;
        const int npwk_max = this->p_wfcpw->npwk_max;
        const int nbasis = npol * npwk_max;
        const int spins = this->p_kv->get_spin_mult();
        const int nks_local = this->p_kv->para_k.nks_np;
        const int rounds = this->p_kv->para_k.get_max_nks_pool();
        ModuleBase::matrix weights;
        std::vector<std::vector<int>> bands;
        for (int spin = 0; spin < spins; ++spin)
        {
            if (!exx_op->gather_velocity_bands(spin, wg, &weights, &bands))
            {
                for (int round = 0; round < rounds; ++round)
                {
                    if (round < nks_local)
                    {
                        const int ik = spin * nks_local + round;
                        velop.init(ik);
                        jjresponse_ks(ik, nt, dt, decut, wg, velop, nullptr, ct11.data(), ct12.data(), ct22.data());
                    }
                }
                continue;
            }
            for (int round = 0; round < rounds; ++round)
            {
                const bool has_k = round < nks_local;
                const int ik = has_k ? spin * nks_local + round : -1;
                const bool active = has_k && nbands > 0 && (wg(ik, 0) - wg(ik, nbands - 1) >= 1e-8);
                if (active)
                {
                    const int npw = this->p_kv->ngk[ik];
                    std::complex<FPTYPE> *levc = &(this->p_psi[0](ik, 0, 0));
                    psi::Psi<std::complex<FPTYPE>, Device> v_psi(1, 3 * n_npwx, npwk_max, npw, true);
                    velop.init(ik);
                    velop.act(this->p_psi, n_npwx, levc, v_psi.get_pointer());
                    exx_op->act_velocity_kpar(
                        ik, spin, true, nbands, nbasis, npol, levc, v_psi.get_pointer(), npwk_max, weights, bands);
                    accumulate_jjresponse(ik, nt, dt, decut, wg, v_psi, ct11.data(), ct12.data(), ct22.data());
                }
                else
                {
                    exx_op->act_velocity_kpar(
                        -1, spin, false, nbands, nbasis, npol, nullptr, nullptr, npwk_max, weights, bands);
                }
            }
        }
    }
    else
    {
        for (int ik = 0; ik < nk; ++ik)
        {
            velop.init(ik);
            jjresponse_ks(ik, nt, dt, decut, wg, velop, exx_op, ct11.data(), ct12.data(), ct22.data());
        }
    }
#ifdef __MPI
    Parallel_Reduce::reduce_all(ct11.data(), nt);
    Parallel_Reduce::reduce_all(ct12.data(), nt);
    Parallel_Reduce::reduce_all(ct22.data(), nt);
#endif
    //------------------------------------------------------------------
    //                    Output
    //------------------------------------------------------------------
    if (GlobalV::MY_RANK == 0)
    {
        calcondw(nt, dt, smear_type, fwhmin, wcut, dw_in, ct11.data(), ct12.data(), ct22.data());
    }
}

template <typename FPTYPE, typename Device>
void EleCond<FPTYPE, Device>::jjresponse_ks(
    const int ik,
    const int nt,
    const double dt,
    const double decut,
    ModuleBase::matrix &wg,
    hamilt::Velocity<FPTYPE, Device> &velop,
    const hamilt::OperatorEXXPW<std::complex<FPTYPE>, Device> *exx_op,
    double *ct11,
    double *ct12,
    double *ct22)
{
    const int nbands = PARAM.inp.nbands;
    if (wg(ik, 0) - wg(ik, nbands - 1) < 1e-8 || nbands == 0)
    {
        return;
    }
    const int ndim = 3;
    const int npol = this->p_psi->get_npol();
    const int n_npwx = nbands * npol;
    const int npwk_max = this->p_wfcpw->npwk_max;
    const int nbasis = npol * npwk_max;
    const int npw = this->p_kv->ngk[ik];
    std::complex<FPTYPE> *levc = &(this->p_psi[0](ik, 0, 0));
    psi::Psi<std::complex<FPTYPE>, Device> v_psi(1, ndim * n_npwx, npwk_max, npw, true);
    // px|right>
    velop.act(this->p_psi, n_npwx, levc, v_psi.get_pointer());
    if (exx_op != nullptr)
    {
        exx_op->act_velocity(ik, nbands, nbasis, npol, levc, v_psi.get_pointer(), npwk_max);
    }
    accumulate_jjresponse(ik, nt, dt, decut, wg, v_psi, ct11, ct12, ct22);
}

template <typename FPTYPE, typename Device>
void EleCond<FPTYPE, Device>::accumulate_jjresponse(
    const int ik,
    const int nt,
    const double dt,
    const double decut,
    ModuleBase::matrix &wg,
    const psi::Psi<std::complex<FPTYPE>, Device> &v_psi,
    double *ct11,
    double *ct12,
    double *ct22)
{
    const int nbands = wg.nc;
    const int ndim = 3;
    const int npwk_max = this->p_wfcpw->npwk_max;
    const int npol = this->p_psi->get_npol();
    const int n_npwx = nbands * npol;
    const double ef = this->p_elec->eferm.ef;
    const int npw = this->p_kv->ngk[ik];
    const int reducenb2 = (nbands - 1) * nbands / 2;
    const bool gamma_only = false; // ABACUS do not support gamma_only yet.
    const std::complex<FPTYPE> *levc = &(this->p_psi[0](ik, 0, 0));
    std::complex<FPTYPE> *pij_d = nullptr;
    resmem_complex_op()(pij_d, nbands * nbands);

    std::vector<double> pij2(reducenb2, 0);
    std::complex<FPTYPE> one = 1.0;
    std::complex<FPTYPE> zero = 0.0;
    const std::size_t dir_stride = static_cast<std::size_t>(npwk_max) * n_npwx;
    for (int id = 0; id < ndim; ++id)
    {
        ModuleBase::gemm_op<std::complex<FPTYPE>, Device>()(
            'C', 'N', nbands, nbands, npw, &one, levc, npwk_max, v_psi.get_pointer() + id * dir_stride, npwk_max,
            &zero, pij_d, nbands);

        std::complex<FPTYPE> *pij_c = nullptr;
        std::vector<std::complex<FPTYPE>> pij_h_;
        if (std::is_same<Device, base_device::DEVICE_CPU>::value)
        {
            pij_c = pij_d;
        }
        else
        {
            pij_h_.resize(nbands * nbands);
            syncmem_complex_d2h_op()(pij_h_.data(), pij_d, nbands * nbands);
            pij_c = pij_h_.data();
        }

#ifdef __MPI
        Parallel_Common::reduce_data(pij_c, nbands * nbands, POOL_WORLD);
#endif
        if (!gamma_only)
        {
            for (int ib = 0, ijb = 0; ib < nbands; ++ib)
            {
                for (int jb = ib + 1; jb < nbands; ++jb, ++ijb)
                {
                    pij2[ijb] += static_cast<double>(std::norm(pij_c[ib * nbands + jb]));
                }
            }
        }
    }

    if (GlobalV::RANK_IN_POOL == 0)
    {
        int nkstot = this->p_kv->get_nkstot();
        int ikglobal = p_kv->ik2iktot[ik];
        std::stringstream ss;
        ss << PARAM.globalv.global_out_dir << "vmatrix" << ikglobal + 1 << ".dat";
        Binstream binpij(ss.str(), "w");
        binpij << 8 * reducenb2;
        binpij.write(pij2.data(), reducenb2);
        binpij << 8 * reducenb2;
    }

    int ntper = nt / GlobalV::NPROC_IN_POOL;
    int itstart = ntper * GlobalV::RANK_IN_POOL;
    if (nt % GlobalV::NPROC_IN_POOL > GlobalV::RANK_IN_POOL)
    {
        ntper++;
        itstart += GlobalV::RANK_IN_POOL;
    }
    else
    {
        itstart += nt % GlobalV::NPROC_IN_POOL;
    }

    for (int it = itstart; it < itstart + ntper; ++it)
    {
        double tmct11 = 0;
        double tmct12 = 0;
        double tmct22 = 0;
        double *enb = &(this->p_elec->ekb(ik, 0));
        for (int ib = 0, ijb = 0; ib < nbands; ++ib)
        {
            double ei = enb[ib];
            double fi = wg(ik, ib);
            for (int jb = ib + 1; jb < nbands; ++jb, ++ijb)
            {
                double ej = enb[jb];
                if (ej - ei > decut)
                {
                    continue;
                }
                double fj = wg(ik, jb);
                double tmct = sin((ej - ei) * (it)*dt) * (fi - fj) * pij2[ijb];
                tmct11 += tmct;
                tmct12 += -tmct * ((ei + ej) / 2 - ef);
                tmct22 += tmct * pow((ei + ej) / 2 - ef, 2);
            }
        }
        ct11[it] += tmct11 / 2.0;
        ct12[it] += tmct12 / 2.0;
        ct22[it] += tmct22 / 2.0;
    }
    delmem_complex_op()(pij_d);
    return;
}

template <typename FPTYPE, typename Device>
void EleCond<FPTYPE, Device>::calcondw(
    const int nt,
    const double dt,
    const int &smear_type,
    const double fwhmin,
    const double wcut,
    const double dw_in,
    double *ct11,
    double *ct12,
    double *ct22)
{
    double factor = FACTOR;
    const int ndim = 3;
    int nw = ceil(wcut / dw_in);
    double dw = dw_in / ModuleBase::Ry_to_eV; // converge unit in eV to Ry
    const double sigma = fwhmin / TWOSQRT2LN2 / ModuleBase::Ry_to_eV;
    const double gamma = fwhmin / 2.0 / ModuleBase::Ry_to_eV;
    std::vector<double> winfunc(nt);
    // 1: Gaussian, 2: Lorentzian
    if (smear_type == 1)
    {
        for (int it = 0; it < nt; ++it)
        {
            winfunc[it] = exp(-double(1) / 2 * sigma * sigma * pow((it)*dt, 2));
        }
    }
    else if (smear_type == 2)
    {
        for (int it = 0; it < nt; ++it)
        {
            winfunc[it] = exp(-gamma * (it)*dt);
        }
    }

    std::stringstream ss;
    ss << PARAM.globalv.global_out_dir << "je-je.txt";

    std::ofstream ofscond(ss.str());
    ofscond << std::setw(8) << "#t(a.u.)" << std::setw(15) << "c11(t)" << std::setw(15) << "c12(t)" << std::setw(15)
            << "c22(t)" << std::setw(15) << "decay" << std::endl;
    for (int it = 0; it < nt; ++it)
    {
        ofscond << std::setw(8) << (it)*dt << std::setw(15) << -2 * ct11[it] << std::setw(15) << -2 * ct12[it]
                << std::setw(15) << -2 * ct22[it] << std::setw(15) << winfunc[it] << std::endl;
    }
    ofscond.close();
    std::vector<double> cw11(nw, 0);
    std::vector<double> cw12(nw, 0);
    std::vector<double> cw22(nw, 0);
    std::vector<double> kappa(nw);
    for (int iw = 0; iw < nw; ++iw)
    {
        for (int it = 0; it < nt; ++it)
        {
            cw11[iw] += -2 * ct11[it] * sin(-(iw + 0.5) * dw * it * dt) * winfunc[it] / (iw + 0.5) / dw * dt;
            cw12[iw] += -2 * ct12[it] * sin(-(iw + 0.5) * dw * it * dt) * winfunc[it] / (iw + 0.5) / dw * dt;
            cw22[iw] += -2 * ct22[it] * sin(-(iw + 0.5) * dw * it * dt) * winfunc[it] / (iw + 0.5) / dw * dt;
        }
    }

    std::stringstream sso;
    sso << PARAM.globalv.global_out_dir << "Onsager.txt";

    ofscond.open(sso.str());
    ofscond << std::setw(8) << "## w(eV) " << std::setw(20) << "sigma(Sm^-1)" << std::setw(20) << "kappa(W(mK)^-1)"
            << std::setw(20) << "L12/e(Am^-1)" << std::setw(20) << "L22/e^2(Wm^-1)" << std::endl;
    for (int iw = 0; iw < nw; ++iw)
    {
        cw11[iw] *= double(2) / ndim / this->p_ucell->omega * factor; // unit in Sm^-1
        cw12[iw] *=
            double(2) / ndim / this->p_ucell->omega * factor * 2.17987092759e-18 / 1.6021766208e-19; // unit in Am^-1
        cw22[iw] *= double(2) / ndim / this->p_ucell->omega * factor *
                    pow(2.17987092759e-18 / 1.6021766208e-19, 2); // unit in Wm^-1
        kappa[iw] =
            (cw22[iw] - pow(cw12[iw], 2) / cw11[iw]) / Occupy::gaussian_parameter / ModuleBase::Ry_to_eV / 11604.518026;
        ofscond << std::setw(8) << (iw + 0.5) * dw * ModuleBase::Ry_to_eV << std::setw(20) << cw11[iw] << std::setw(20)
                << kappa[iw] << std::setw(20) << cw12[iw] << std::setw(20) << cw22[iw] << std::endl;
    }
    double sigma0 = cw11[0] - (cw11[1] - cw11[0]) * 0.5;
    double kappa0 = kappa[0] - (kappa[1] - kappa[0]) * 0.5;
    double Lorent0 = kappa0 / sigma0 / Occupy::gaussian_parameter / ModuleBase::Ry_to_eV / 11604.518026 *
                     pow(1.6021766208e-19 / 1.3806505e-23, 2);
    std::cout << std::setprecision(6) << "DC electrical conductivity: " << sigma0 << " Sm^-1" << std::endl;
    std::cout << std::setprecision(6) << "Thermal conductivity: " << kappa0 << " W(mK)^-1" << std::endl;
    std::cout << std::setprecision(6) << "Lorenz number: " << Lorent0 << " k_B^2/e^2" << std::endl;
    ofscond.close();
}

template class EleCond<double, base_device::DEVICE_CPU>;
template class EleCond<float, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class EleCond<double, base_device::DEVICE_GPU>;
template class EleCond<float, base_device::DEVICE_GPU>;
#endif

template <typename T, typename Device>
void run_elecond_pw(
    UnitCell &ucell,
    K_Vectors &kv,
    elecstate::ElecState *pelec,
    ModulePW::PW_Basis_K *pw_wfc,
    ModulePW::PW_Basis *pw_rho,
    psi::Psi<T, Device> *psi_in,
    pseudopot_cell_vnl *ppcell,
    const Input_para &inp)
{
    using Real = typename GetTypeReal<T>::type;
    General_Exx_Info exx_info;
    init_general_exx_info(exx_info, inp);
    std::unique_ptr<hamilt::OperatorEXXPW<std::complex<Real>, Device>> exx_op;
    if (exx_info.cal_exx && exx_info.hybrid_alpha > 0.0)
    {
        // act_velocity reads the frozen source orbitals directly; skip ACE construction.
        exx_info.exxace = false;
#ifdef __MPI
        const int my_rank = kv.para_k.get_startpro_pool(kv.para_k.my_pool) + kv.para_k.rank_in_pool;
#else
        const int my_rank = 0;
#endif
        exx_op.reset(new hamilt::OperatorEXXPW<std::complex<Real>, Device>(
            kv.isk.data(), pw_wfc, pw_rho, &kv, &ucell, exx_info, inp.nspin, my_rank));
        exx_op->update_source(*psi_in, pelec->wg, nullptr);
    }
    EleCond<Real, Device> elec_cond(&ucell, &kv, pelec, pw_wfc, psi_in, ppcell);
    elec_cond.KG(
        inp.cond_smear, inp.cond_fwhm, inp.cond_wcut, inp.cond_dw, inp.cond_dt, inp.cond_nonlocal, inp.cond_mgga_vel,
        pelec->wg, exx_op.get());
}

template void run_elecond_pw<std::complex<double>, base_device::DEVICE_CPU>(UnitCell &, K_Vectors &,
    elecstate::ElecState *, ModulePW::PW_Basis_K *, ModulePW::PW_Basis *,
    psi::Psi<std::complex<double>, base_device::DEVICE_CPU> *, pseudopot_cell_vnl *, const Input_para &);
template void run_elecond_pw<std::complex<float>, base_device::DEVICE_CPU>(UnitCell &, K_Vectors &,
    elecstate::ElecState *, ModulePW::PW_Basis_K *, ModulePW::PW_Basis *,
    psi::Psi<std::complex<float>, base_device::DEVICE_CPU> *, pseudopot_cell_vnl *, const Input_para &);
#if ((defined __CUDA) || (defined __ROCM))
template void run_elecond_pw<std::complex<double>, base_device::DEVICE_GPU>(UnitCell &, K_Vectors &,
    elecstate::ElecState *, ModulePW::PW_Basis_K *, ModulePW::PW_Basis *,
    psi::Psi<std::complex<double>, base_device::DEVICE_GPU> *, pseudopot_cell_vnl *, const Input_para &);
template void run_elecond_pw<std::complex<float>, base_device::DEVICE_GPU>(UnitCell &, K_Vectors &,
    elecstate::ElecState *, ModulePW::PW_Basis_K *, ModulePW::PW_Basis *,
    psi::Psi<std::complex<float>, base_device::DEVICE_GPU> *, pseudopot_cell_vnl *, const Input_para &);
#endif
