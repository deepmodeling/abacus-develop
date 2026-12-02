#include "source_base/global_function.h"
#include "source_base/global_variable.h"
#include "source_base/libm/libm.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include "source_base/module_external/ddla_linalg.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_threading.h"
#include "source_base/vector3.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "source_io/module_parameter/parameter.h"
#include "source_lcao/module_rt/td_folding.h"
#include "source_lcao/module_rt/td_info.h"
#include "td_current_io.h"
#include <memory>
#include <utility>
#ifdef __EXX
#include "source_lcao/module_operator_lcao/op_exx_lcao.h"
#include "source_lcao/module_ri/exx_lri.h"
#include "source_lcao/module_ri/exx_lri_interface.h"
#endif
#ifdef __LCAO
template <typename TR, typename TA>
void ModuleIO::init_from_hR(const hamilt::HContainer<TR>* hR, hamilt::HContainer<TA>* aimR)
{
    ModuleBase::TITLE("ModuleIO", "init_from_hR");
    ModuleBase::timer::start("ModuleIO", "init_from_hR");
    for (int i = 0; i < hR->size_atom_pairs(); i++)
    {
        hamilt::AtomPair<TR> atom_ij = hR->get_atom_pair(i);
        const int iat1 = atom_ij.get_atom_i();
        const int iat2 = atom_ij.get_atom_j();
        for (int iR = 0; iR < atom_ij.get_R_size(); iR++)
        {
            const ModuleBase::Vector3<int> r_index = atom_ij.get_R_index(iR);
            hamilt::AtomPair<TA> atom_ij_ta(iat1, iat2, r_index, hR->get_paraV());
            aimR->insert_pair(atom_ij_ta);
        }
    }
    aimR->allocate(nullptr, true);

    ModuleBase::timer::end("ModuleIO", "init_from_hR");
}
void ModuleIO::init_from_adj(const UnitCell& ucell,
                             const Grid_Driver& GridD,
                             const LCAO_Orbitals& orb,
                             const Parallel_Orbitals* pv,
                             std::vector<AdjacentAtomInfo>& adjs_all,
                             ModuleBase::Vector3<hamilt::HContainer<double>*>& rR)
{
    ModuleBase::TITLE("ModuleIOTD_mixing_pot", "init_from_adj");
    ModuleBase::timer::start("ModuleIO", "init_from_adj");

    std::vector<double> orb_cutoff_ = orb.cutoffs();
    adjs_all.clear();
    adjs_all.reserve(ucell.nat);

    for (int iat1 = 0; iat1 < ucell.nat; iat1++)
    {
        ModuleBase::Vector3<double> tau1 = ucell.get_tau(iat1);
        int T1, I1;
        ucell.iat2iait(iat1, &I1, &T1);
        AdjacentAtomInfo adjs;
        GridD.Find_atom(ucell, tau1, T1, I1, &adjs);
        std::vector<bool> is_adj(adjs.adj_num + 1, false);
        for (int ad1 = 0; ad1 < adjs.adj_num + 1; ++ad1)
        {
            const int T2 = adjs.ntype[ad1];
            const int I2 = adjs.natom[ad1];
            const int iat2 = ucell.itia2iat(T2, I2);
            if (pv->is_invalid_atom_pair(iat1, iat2))
            {
                continue;
            }
            const ModuleBase::Vector3<int>& R_index2 = adjs.box[ad1];
            // choose the real adjacent atoms
            // Note: the distance of atoms should less than the cutoff radius,
            // When equal, the theoretical value of matrix element is zero,
            // but the calculated value is not zero due to the numerical error, which would lead to result changes.
            if (ucell.cal_dtau(iat1, iat2, R_index2).norm() * ucell.lat0 < orb_cutoff_[T1] + orb_cutoff_[T2])
            {
                is_adj[ad1] = true;
            }
        }
        filter_adjs(is_adj, adjs);
        adjs_all.push_back(adjs);
        for (int ad = 0; ad < adjs.adj_num + 1; ++ad)
        {
            const int T2 = adjs.ntype[ad];
            const int I2 = adjs.natom[ad];
            int iat2 = ucell.itia2iat(T2, I2);
            ModuleBase::Vector3<int>& R_index = adjs.box[ad];
            hamilt::AtomPair<double> tmp(iat1, iat2, R_index, pv);
            for (size_t i_alpha = 0; i_alpha != 3; ++i_alpha)
            {
                rR[i_alpha]->insert_pair(tmp);
            }
        }
    }
    // allocate the memory of BaseMatrix in HR, and set the new values to zero
    for (size_t i_alpha = 0; i_alpha != 3; ++i_alpha)
    {
        rR[i_alpha]->allocate(nullptr, true);
    }
    ModuleBase::timer::end("ModuleIO", "init_from_adj");
}

void ModuleIO::set_rR_from_hR(const UnitCell& ucell,
                              const Grid_Driver& GridD,
                              const LCAO_Orbitals& orb,
                              const Parallel_Orbitals* pv,
                              Position_op& r_calculator,
                              const hamilt::HContainer<std::complex<double>>* hR,
                              ModuleBase::Vector3<hamilt::HContainer<double>*>& rR)
{
    ModuleBase::TITLE("ModuleIO", "set_rR_from_hR");
    ModuleBase::timer::start("ModuleIO", "set_rR_from_hR");

    // init
    std::vector<AdjacentAtomInfo> adjs_all;
    init_from_adj(ucell, GridD, orb, pv, adjs_all, rR);

    for (int iat1 = 0; iat1 < ucell.nat; iat1++)
    {
        ModuleBase::Vector3<double> tau1 = ucell.get_tau(iat1);
        int T1, I1;
        ucell.iat2iait(iat1, &I1, &T1);
        AdjacentAtomInfo& adjs = adjs_all[iat1];
        for (int ad = 0; ad < adjs.adj_num + 1; ++ad)
        {
            const int T2 = adjs.ntype[ad];
            const int I2 = adjs.natom[ad];
            const int iat2 = ucell.itia2iat(T2, I2);
            const ModuleBase::Vector3<int>& r_index = adjs.box[ad];
            ModuleBase::Vector3<double> dtau = ucell.cal_dtau(iat1, iat2, r_index);

            Atom& atom1 = ucell.atoms[T1];
            Atom& atom2 = ucell.atoms[T2];
            const int npol = ucell.get_npol();

            const int* iw2l1 = atom1.iw2l.data();
            const int* iw2n1 = atom1.iw2n.data();
            const int* iw2m1 = atom1.iw2m.data();
            const int* iw2l2 = atom2.iw2l.data();
            const int* iw2n2 = atom2.iw2n.data();
            const int* iw2m2 = atom2.iw2m.data();

            std::vector<int> row_indexes = pv->get_indexes_row(iat1);
            std::vector<int> col_indexes = pv->get_indexes_col(iat2);

            const ModuleBase::Vector3<double>& tau1 = ucell.get_tau(iat1);
            const ModuleBase::Vector3<double> tau2 = tau1 + dtau;
            for (int iw1l = 0; iw1l < row_indexes.size(); iw1l += npol)
            {
                const int iw1 = row_indexes[iw1l] / npol;
                const int L1 = iw2l1[iw1];
                const int N1 = iw2n1[iw1];
                const int m1 = iw2m1[iw1];

                for (int iw2l = 0; iw2l < col_indexes.size(); iw2l += npol)
                {
                    const int iw2 = col_indexes[iw2l] / npol;
                    const int L2 = iw2l2[iw2];
                    const int N2 = iw2n2[iw2];
                    const int m2 = iw2m2[iw2];

                    ModuleBase::Vector3<double> tmp_r
                        = r_calculator.get_psi_r_psi(tau1 * ucell.lat0, T1, L1, m1, N1, tau2 * ucell.lat0, T2, L2, m2, N2);
                    for (size_t i_alpha = 0; i_alpha != 3; ++i_alpha)
                    {
                        hamilt::BaseMatrix<double>* HlocR = rR[i_alpha]->find_matrix(iat1, iat2, r_index);
                        if (HlocR != nullptr)
                        {
                            // Taoni fix 2026-07-12: HlocR uses local block indices, while row_indexes and col_indexes identify orbitals.
                            for (int ipol = 0; ipol < npol; ++ipol)
                            {
                                HlocR->add_element(iw1l + ipol, iw2l + ipol, tmp_r[i_alpha]);
                            }
                        }
                    }
                }
            }
        }
    }
    ModuleBase::timer::end("ModuleIO", "set_rR_from_hR");
    ModuleBase::TITLE("ModuleIO", "set_rR_from_sR");
}
template <typename TR>
void ModuleIO::sum_HR(const UnitCell& ucell,
                      const Parallel_Orbitals& pv,
                      const K_Vectors& kv,
                      const hamilt::HContainer<TR>* hR,
                      hamilt::HContainer<std::complex<double>>* full_hR,
                      const Exx_NAO<std::complex<double>>& exx_nao,
                      const Exx_Info& exx_info,
                      const TD_info& td_info)
{
    ModuleBase::TITLE("ModuleIO", "sum_HR");
    ModuleBase::timer::start("ModuleIO", "sum_HR");

    // init complex full_hR
    init_from_hR(hR, full_hR);
    // The complete H(R) already contains exact exchange. Copy it once into
    // full_hR; rebuilding BvK cells and adding HexxR here would double count.
    add_HR(hR, full_hR);
    // add velocity complex hR
    if (td_info.field().gauge() == 1)
    {
        const hamilt::HContainer<std::complex<double>>* velocity_hR = td_info.get_velocity_HR_pointer();
        add_HR(velocity_hR, full_hR);
    }
    ModuleBase::timer::end("ModuleIO", "sum_HR");
}

template <typename Tadd, typename Tfull>
void ModuleIO::add_HR(const hamilt::HContainer<Tadd>* hR, hamilt::HContainer<Tfull>* full_hR)
{
    ModuleBase::TITLE("ModuleIO", "add_HR");
    ModuleBase::timer::start("ModuleIO", "add_HR");

    for (int ipair = 0; ipair < hR->size_atom_pairs(); ++ipair)
    {
        hamilt::AtomPair<Tadd> atom_ij = hR->get_atom_pair(ipair);
        const int iat1 = atom_ij.get_atom_i();
        const int iat2 = atom_ij.get_atom_j();
        // loop R-index
        for (int iR = 0; iR < atom_ij.get_R_size(); iR++)
        {
            const ModuleBase::Vector3<int> r_index = atom_ij.get_R_index(iR);
            hamilt::BaseMatrix<Tfull>* full_HlocR = full_hR->find_matrix(iat1, iat2, r_index.x, r_index.y, r_index.z);
            const hamilt::BaseMatrix<Tadd>* HlocR = hR->find_matrix(iat1, iat2, r_index.x, r_index.y, r_index.z);

            if (full_HlocR == nullptr || HlocR == nullptr)
            {
                ModuleBase::WARNING_QUIT("ModuleIO::add_HR", "HR cannot be nullptr!");
            }

            for (int i = 0; i < atom_ij.get_row_size(); ++i)
            {
                for (int j = 0; j < atom_ij.get_col_size(); ++j)
                {
                    Tadd v = HlocR->get_value(i, j);
                    full_HlocR->add_element(i, j, Tfull(v));
                }
            }
        }
    }

    ModuleBase::timer::end("ModuleIO", "add_HR");
}

// for molecule, if vacuum size is small, the number of R of Hs is smaller than SR
// which may lead to some errors
template <typename TR>
void ModuleIO::cal_velocity_basis_k(const UnitCell& ucell,
                                    TD_info* td_p,
                                    const LCAO_Orbitals& orb,
                                    const Parallel_Orbitals* pv,
                                    const K_Vectors& kv,
                                    const ModuleBase::Vector3<hamilt::HContainer<double>*>& rR,
                                    const hamilt::HContainer<TR>& sR,
                                    const std::vector<const hamilt::HContainer<std::complex<double>>*>& spin_hR,
                                    std::vector<ModuleBase::Vector3<std::complex<double>*>>& velocity_basis_k)
{
    ModuleBase::TITLE("ModuleIO", "cal_velocity_basis_k");
    ModuleBase::timer::start("ModuleIO", "cal_velocity_basis_k");
#ifdef __MPI
    const int nlocal = PARAM.globalv.nlocal;
    const char N_char = 'N';
    const std::complex<double> one_imag = ModuleBase::IMAG_UNIT;
    const std::complex<double> neg_one_imag = ModuleBase::NEG_IMAG_UNIT;
    const std::complex<double> one_real = ModuleBase::ONE;
    const std::complex<double> neg_one_real = ModuleBase::NEG_ONE;
    const std::complex<double> zero_complex = ModuleBase::ZERO;
    const char right = 'R';
    // td_la_backend ddla on the GPU: LibDDLA handle bound to the grid of pv; ScaLAPACK
    // otherwise (LibDDLA on the CPU was measured slower here, on the GPU faster).
    const ModuleBase::DdlaContext* td_ddla = td_p->ddla();
    const ModuleBase::DdlaContext* ddla = ModuleBase::ddla_linalg::gpu_backend(td_ddla);
    // LibDDLA keeps H(k), the LU factors of S(k) and H(k) S(k)^-1 in the
    // handle's memory for the three directions of a k-point. Per direction only
    // the folded partial_H, r and partial_S are uploaded and the velocity
    // matrix is copied back. The five matrices are allocated once.
    using ModuleBase::ddla_linalg::ResidentLU;
    using ModuleBase::ddla_linalg::ResidentMatrix;
    using Complex = std::complex<double>;
    const int* desc = pv->para_2d().desc();
    std::unique_ptr<ResidentMatrix<Complex>> h_dev;
    std::unique_ptr<ResidentMatrix<Complex>> s_dev;
    std::unique_ptr<ResidentMatrix<Complex>> h_is_dev;
    std::unique_ptr<ResidentMatrix<Complex>> v_dev;
    std::unique_ptr<ResidentMatrix<Complex>> r_dev;
    std::unique_ptr<ResidentLU<Complex>> s_lu;
    if (ddla != nullptr)
    {
        h_dev.reset(new ResidentMatrix<Complex>(ddla, desc));
        s_dev.reset(new ResidentMatrix<Complex>(ddla, desc));
        h_is_dev.reset(new ResidentMatrix<Complex>(ddla, desc));
        v_dev.reset(new ResidentMatrix<Complex>(ddla, desc));
        r_dev.reset(new ResidentMatrix<Complex>(ddla, desc));
    }

    std::complex<double>* hk = new std::complex<double>[pv->para_2d().size()];
    std::complex<double>* sk = new std::complex<double>[pv->para_2d().size()];
    std::complex<double>* partial_hk = new std::complex<double>[pv->para_2d().size()];
    std::complex<double>* partial_sk = new std::complex<double>[pv->para_2d().size()];
    std::complex<double>* rk = new std::complex<double>[pv->para_2d().size()];
    std::complex<double>* h_is = new std::complex<double>[pv->para_2d().size()];
    std::complex<double>* h_is_r = new std::complex<double>[pv->para_2d().size()];
    std::complex<double>* r_is = new std::complex<double>[pv->para_2d().size()];
    std::complex<double>* r_is_h = new std::complex<double>[pv->para_2d().size()];
    std::complex<double>* h_is_ps = new std::complex<double>[pv->para_2d().size()];

    for (size_t ik = 0; ik != kv.get_nks(); ++ik)
    {
        const hamilt::HContainer<std::complex<double>>& hR = *spin_hR[kv.isk[ik]];
        // set H(k), S(k)
        // 1.1 set H(k)
        ModuleBase::GlobalFunc::ZEROS(hk, pv->para_2d().size());
        const int nrow = pv->para_2d().nrloc();
        if (td_p->field().gauge() == 2)
        {
            module_rt::folding_HR_td(hR, hk, kv.kvec_d[ik], td_p->endpoint_A(), td_p->get_phase_hybrid(), nrow, 1);
        }
        else
        {
            hamilt::folding_HR(hR, hk, kv.kvec_d[ik], nrow, 1);
        }
        // 1.2 set S(k)
        ModuleBase::GlobalFunc::ZEROS(sk, pv->para_2d().size());
        if (td_p->field().gauge() == 2)
        {
            module_rt::folding_HR_td(sR, sk, kv.kvec_d[ik], td_p->endpoint_A(), td_p->get_phase_hybrid(), nrow, 1);
        }
        else
        {
            hamilt::folding_HR(sR, sk, kv.kvec_d[ik], nrow, 1);
        }
        // 2. LibDDLA: LU-factor S(k) in place and set H(k) S(k)^-1, all resident;
        //    ScaLAPACK: set inverse S(k) -> sk will be changed to sk_inv
        if (ddla != nullptr)
        {
            h_dev->refresh(hk);
            s_dev->refresh(sk);
            s_lu.reset(new ResidentLU<Complex>(*s_dev));
            if (s_lu->info() != 0)
            {
                ModuleBase::WARNING_QUIT("ModuleIO::cal_velocity_basis_k", "LibDDLA pgetrf found a singular S(k)");
            }
            ModuleBase::ddla_linalg::geadd(N_char, nlocal, nlocal, one_real, *h_dev, zero_complex, *h_is_dev);
            s_lu->solve(right, nlocal, *h_is_dev);
        }
        else
        {
        int* ipiv = new int[pv->para_2d().size()];
        int info = 0;
        // 2.1 compute ipiv
        ScalapackConnector::getrf(nlocal, nlocal, sk, 1, 1, pv->para_2d().desc(), ipiv, &info);
        int lwork = -1;
        int liwotk = -1;
        std::vector<std::complex<double>> work(1, 0);
        std::vector<int> iwork(1, 0);
        // 2.2 compute work
        ScalapackConnector::getri(nlocal, sk, 1, 1, pv->para_2d().desc(), ipiv, work.data(), &lwork, iwork.data(), &liwotk, &info);
        lwork = work[0].real();
        work.resize(lwork, 0);
        liwotk = iwork[0];
        iwork.resize(liwotk, 0);
        // 2.3 compute inverse matrix of Sk
        ScalapackConnector::getri(nlocal,
                                  sk, // return sk^-1
                                  1,
                                  1,
                                  pv->para_2d().desc(),
                                  ipiv,
                                  work.data(),
                                  &lwork,
                                  iwork.data(),
                                  &liwotk,
                                  &info);
        delete[] ipiv;
        assert(0 == info);
        }
        for (size_t i_alpha = 0; i_alpha != 3; ++i_alpha)
        {
            // 3. set partial_H(k), partial_S(k) and r(k)
            // 3.1 set partial_H(k)
            ModuleBase::GlobalFunc::ZEROS(partial_hk, pv->para_2d().size());
            if (td_p->field().gauge() == 2)
            {
                module_rt::folding_partial_HR_td(ucell,
                                                 hR,
                                                 partial_hk,
                                                 kv.kvec_d[ik],
                                                 td_p->endpoint_A(),
                                                 td_p->get_phase_hybrid(),
                                                 i_alpha,
                                                 nrow,
                                                 1);
            }
            else
            {
                module_rt::folding_partial_HR(ucell, hR, partial_hk, kv.kvec_d[ik], i_alpha, nrow, 1);
            }
            // 3.2 set partial S(k)
            ModuleBase::GlobalFunc::ZEROS(partial_sk, pv->para_2d().size());
            if (td_p->field().gauge() == 2)
            {
                module_rt::folding_partial_HR_td(ucell,
                                                 sR,
                                                 partial_sk,
                                                 kv.kvec_d[ik],
                                                 td_p->endpoint_A(),
                                                 td_p->get_phase_hybrid(),
                                                 i_alpha,
                                                 nrow,
                                                 1);
            }
            else
            {
                module_rt::folding_partial_HR(ucell, sR, partial_sk, kv.kvec_d[ik], i_alpha, nrow, 1);
            }
            // 3.3 set r(k)
            ModuleBase::GlobalFunc::ZEROS(rk, pv->para_2d().size());
            // folding_rR(rR[i_alpha], partial_sk, rk, pv, kv.kvec_d[ik], nrow, 1);
            if (td_p->field().gauge() == 2)
            {
                module_rt::folding_HR_td(*rR[i_alpha], rk, kv.kvec_d[ik], td_p->endpoint_A(), td_p->get_phase_hybrid(), nrow, 1);
            }
            else
            {
                hamilt::folding_HR(*rR[i_alpha], rk, kv.kvec_d[ik], nrow, 1); // set r(k)
            }
            // 4. calculate <\vu,k|v_a|\mu,k> = partial_Hk + IMAG_UNIT * (Hk * Sk_inv * rk) - IMAG_UNIT * (rk * Sk_inv *
            // Hk) - Hk * Sk_inv * partial_Sk
            if (ddla != nullptr)
            {
                // v = partial_Hk + i (Hk Sk^-1) rk
                v_dev->refresh(partial_hk);
                r_dev->refresh(rk);
                ModuleBase::ddla_linalg::gemm(N_char, N_char, nlocal, nlocal, nlocal, one_imag, *h_is_dev, *r_dev,
                                              one_real, *v_dev);
                // v -= i (rk Sk^-1) Hk, solving X S(k) = r(k) in place
                s_lu->solve(right, nlocal, *r_dev);
                ModuleBase::ddla_linalg::gemm(N_char, N_char, nlocal, nlocal, nlocal, neg_one_imag, *r_dev, *h_dev,
                                              one_real, *v_dev);
                // v -= (Hk Sk^-1) partial_Sk
                r_dev->refresh(partial_sk);
                ModuleBase::ddla_linalg::gemm(N_char, N_char, nlocal, nlocal, nlocal, neg_one_real, *h_is_dev, *r_dev,
                                              one_real, *v_dev);
                v_dev->copy_to_host(velocity_basis_k[ik][i_alpha]);
                continue;
            }
            // 4.1.1 Hk * Sk_inv (note 2.)
            ModuleBase::GlobalFunc::ZEROS(h_is, pv->para_2d().size());
            ScalapackConnector::gemm(N_char,
                                     N_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     one_real,
                                     hk,
                                     1,
                                     1,
                                     pv->para_2d().desc(),
                                     sk,
                                     1,
                                     1,
                                     pv->para_2d().desc(),
                                     zero_complex,
                                     h_is,
                                     1,
                                     1,
                                     pv->para_2d().desc());
            // 4.1.2 (Hk * Sk_inv) * rk
            ModuleBase::GlobalFunc::ZEROS(h_is_r, pv->para_2d().size());
            ModuleBase::ddla_linalg::gemm(ddla,
                                          N_char,
                                     N_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     one_real,
                                     h_is,
                                     pv->para_2d().desc(),
                                     rk,
                                     pv->para_2d().desc(),
                                     zero_complex,
                                     h_is_r,
                                     pv->para_2d().desc());
            // 4.2.1 rk * Sk_inv (note 2.)
            ModuleBase::GlobalFunc::ZEROS(r_is, pv->para_2d().size());
            ScalapackConnector::gemm(N_char,
                                     N_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     one_real,
                                     rk,
                                     1,
                                     1,
                                     pv->para_2d().desc(),
                                     sk,
                                     1,
                                     1,
                                     pv->para_2d().desc(),
                                     zero_complex,
                                     r_is,
                                     1,
                                     1,
                                     pv->para_2d().desc());
            // 4.2.2 (rk * Sk_inv) * Hk
            ModuleBase::GlobalFunc::ZEROS(r_is_h, pv->para_2d().size());
            ModuleBase::ddla_linalg::gemm(ddla,
                                          N_char,
                                     N_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     one_real,
                                     r_is,
                                     pv->para_2d().desc(),
                                     hk,
                                     pv->para_2d().desc(),
                                     zero_complex,
                                     r_is_h,
                                     pv->para_2d().desc());
            // 4.3.1 (Hk * Sk_inv) * partial_Sk
            ModuleBase::GlobalFunc::ZEROS(h_is_ps, pv->para_2d().size());
            ModuleBase::ddla_linalg::gemm(ddla,
                                          N_char,
                                     N_char,
                                     nlocal,
                                     nlocal,
                                     nlocal,
                                     one_real,
                                     h_is,
                                     pv->para_2d().desc(),
                                     partial_sk,
                                     pv->para_2d().desc(),
                                     zero_complex,
                                     h_is_ps,
                                     pv->para_2d().desc());
            // 4.4 h_is_r will be changed to partial_Hk + IMAG_UNIT * (Hk * Sk_inv * rk)
            ModuleBase::ddla_linalg::geadd(ddla, N_char, nlocal, nlocal, one_real, partial_hk, pv->para_2d().desc(), one_imag, h_is_r, pv->para_2d().desc());
            // 4.5 r_is_h will be changed to h_is_r - IMAG_UNIT * (rk * Sk_inv * Hk)
            ModuleBase::ddla_linalg::geadd(ddla, N_char, nlocal, nlocal, one_real, h_is_r, pv->para_2d().desc(), neg_one_imag, r_is_h, pv->para_2d().desc());
            // 4.6 h_is_ps will be changed to r_is_h - Hk * Sk_inv * partial_Sk
            ModuleBase::ddla_linalg::geadd(ddla, N_char, nlocal, nlocal, one_real, r_is_h, pv->para_2d().desc(), neg_one_real, h_is_ps, pv->para_2d().desc());
            // 5. copy h_is_ps to velocity_basis_k[ik][i_alpha]
            BlasConnector::copy(pv->para_2d().size(), h_is_ps, 1, velocity_basis_k[ik][i_alpha], 1);
        }
    }

    delete[] hk;
    delete[] sk;
    delete[] partial_hk;
    delete[] partial_sk;
    delete[] rk;
    delete[] h_is;
    delete[] h_is_r;
    delete[] r_is;
    delete[] r_is_h;
    delete[] h_is_ps;
#endif //__MPI
    ModuleBase::timer::end("ModuleIO", "cal_velocity_basis_k");
}

void ModuleIO::cal_velocity_matrix(const psi::Psi<std::complex<double>>* psi,
                                   const Parallel_Orbitals* pv,
                                   const K_Vectors& kv,
                                   const std::vector<ModuleBase::Vector3<std::complex<double>*>>& velocity_basis_k,
                                   std::vector<std::array<ModuleBase::ComplexMatrix, 3>>& velocity_k,
                                   const ModuleBase::DdlaContext* ddla)
{
    ModuleBase::TITLE("ModuleIO", "cal_velocity_matrix");
    ModuleBase::timer::start("ModuleIO", "cal_velocity_matrix");
#ifdef __MPI
    const char N_char = 'N';
    const char C_char = 'C';
    const std::complex<double> one_real = ModuleBase::ONE;
    const std::complex<double> zero_complex = ModuleBase::ZERO;
    const int nlocal = PARAM.globalv.nlocal;
    const int nbands = PARAM.inp.nbands;
    std::complex<double>* vk_c = new std::complex<double>[pv->mo_repr_layout().size()]; // local one
    std::complex<double>* v_c = new std::complex<double>[pv->nloc_wfc];
    // LibDDLA: C(k) is uploaded once per k-point and v * C stays in the
    // handle's memory; per direction only v is uploaded and C^H v C copied back.
    using ModuleBase::ddla_linalg::ResidentMatrix;
    using Complex = std::complex<double>;
    std::unique_ptr<ResidentMatrix<Complex>> v_dev;
    std::unique_ptr<ResidentMatrix<Complex>> vc_dev;
    std::unique_ptr<ResidentMatrix<Complex>> vk_dev;
    if (ddla != nullptr)
    {
        ModuleBase::GlobalFunc::ZEROS(vk_c, pv->mo_repr_layout().size());
        v_dev.reset(new ResidentMatrix<Complex>(ddla, pv->para_2d().desc()));
        vc_dev.reset(new ResidentMatrix<Complex>(ddla, pv->desc_wfc));
        vk_dev.reset(new ResidentMatrix<Complex>(ddla, vk_c, pv->mo_repr_layout().desc(), false));
    }

    for (int ik = 0; ik < kv.get_nks(); ik++)
    {
        // 1. set C
        psi->fix_k(ik);
        std::unique_ptr<const ResidentMatrix<Complex>> c_dev;
        if (ddla != nullptr)
        {
            const Complex* c_ptr = psi[0].get_pointer();
            c_dev.reset(new ResidentMatrix<Complex>(ddla, c_ptr, pv->desc_wfc));
        }
        // 2. set <\Psi_{n,\mu}|v_{\mu,\nu}|\Psi_{m,\nu}> = C^\dagger_{n,\mu} * v_{\mu,\nu} * C_{\nu,m}
        for (size_t i_alpha = 0; i_alpha != 3; ++i_alpha)
        {
            if (ddla != nullptr)
            {
                v_dev->refresh(velocity_basis_k[ik][i_alpha]);
                ModuleBase::ddla_linalg::gemm(N_char, N_char, nlocal, nbands, nlocal, one_real, *v_dev, *c_dev,
                                              zero_complex, *vc_dev);
                ModuleBase::ddla_linalg::gemm(C_char, N_char, nbands, nbands, nlocal, one_real, *c_dev, *vc_dev,
                                              zero_complex, *vk_dev);
                vk_dev->copy_to_host(vk_c);
            }
            else
            {
                ModuleBase::GlobalFunc::ZEROS(vk_c, pv->mo_repr_layout().size());
            ModuleBase::GlobalFunc::ZEROS(v_c, pv->nloc_wfc);
            // v_c_{\mu,m} = v_{\mu,\nu} * C_{\nu,m}
            ModuleBase::ddla_linalg::gemm(ddla,
                                          N_char,
                                     N_char,
                                     nlocal,
                                     nbands,
                                     nlocal,
                                     one_real,
                                     velocity_basis_k[ik][i_alpha],
                                     pv->para_2d().desc(),
                                     psi[0].get_pointer(),
                                     pv->desc_wfc,
                                     zero_complex,
                                     v_c,
                                     pv->desc_wfc);
            // velocity_k_{n,m} = C^\dagger_{n,\mu} * v_c_{\mu,m}
            ModuleBase::ddla_linalg::gemm(ddla,
                                          C_char,
                                     N_char,
                                     nbands,
                                     nbands,
                                     nlocal,
                                     one_real,
                                     psi[0].get_pointer(),
                                     pv->desc_wfc,
                                     v_c,
                                     pv->desc_wfc,
                                     zero_complex,
                                     vk_c,
                                          pv->mo_repr_layout().desc());
            }

            for (int ir = 0; ir < PARAM.inp.nbands; ++ir)
            {
                for (int ic = 0; ic < PARAM.inp.nbands; ++ic)
                {
                    if (pv->mo_repr_layout().in_this_processor(ir, ic))
                    {
                        // Taoni fix 2026-07-12: vk_c follows the local block-cyclic layout described by mo_repr_layout().
                        const int local_row = pv->mo_repr_layout().irloc(ir);
                        const int local_col = pv->mo_repr_layout().icloc(ic);
                        const int irc = local_col * pv->mo_repr_layout().nrloc() + local_row;
                        velocity_k[ik][i_alpha](ir, ic) = vk_c[irc];
                    }
                }
            }
        }
    }

    delete[] vk_c;
    delete[] v_c;
#endif //__MPI
    ModuleBase::timer::end("ModuleIO", "cal_velocity_matrix");
}
template <typename TR>
void ModuleIO::cal_current_comm_k(const UnitCell& ucell,
                                  const Grid_Driver& GridD,
                                  const LCAO_Orbitals& orb,
                                  const Parallel_Orbitals* pv,
                                  const K_Vectors& kv,
                                  TD_info* td_p,
                                  const hamilt::HContainer<TR>& sR,
                                  const std::vector<const hamilt::HContainer<std::complex<double>>*>& spin_hR,
                                  const psi::Psi<std::complex<double>>* psi,
                                  const elecstate::ElecState* pelec,
                                  std::vector<ModuleBase::Vector3<double>>& current_k)
{
    ModuleBase::TITLE("ModuleIO", "cal_current_exx");
    ModuleBase::timer::start("ModuleIO", "cal_current_exx");

    const int nlocal = PARAM.globalv.nlocal;
    const int nbands = PARAM.inp.nbands;
    // init
    ModuleBase::Vector3<hamilt::HContainer<double>*> rR(nullptr, nullptr, nullptr);
    std::vector<ModuleBase::Vector3<std::complex<double>*>> velocity_basis_k;
    std::vector<std::array<ModuleBase::ComplexMatrix, 3>> velocity_k;
    velocity_basis_k.resize(kv.get_nks());
    velocity_k.resize(kv.get_nks());
    for (size_t i_alpha = 0; i_alpha != 3; ++i_alpha)
    {
        rR[i_alpha] = new hamilt::HContainer<double>(pv);
        for (int ik = 0; ik < kv.get_nks(); ik++)
        {
            velocity_basis_k[ik][i_alpha] = new std::complex<double>[pv->para_2d().size()];
            ModuleBase::GlobalFunc::ZEROS(velocity_basis_k[ik][i_alpha], pv->para_2d().size());
            velocity_k[ik][i_alpha].create(nbands, nbands);
        }
    }
    // set rR
    set_rR_from_hR(ucell, GridD, orb, pv, td_p->r_calculator, spin_hR.front(), rR);
    // set velocity_basis_k
    cal_velocity_basis_k(ucell, td_p, orb, pv, kv, rR, sR, spin_hR, velocity_basis_k);
    // set velocity_k, on the GPU LibDDLA handle of td_la_backend ddla if any (see cal_velocity_basis_k)
    const ModuleBase::DdlaContext* td_ddla = td_p->ddla();
    const ModuleBase::DdlaContext* ddla = ModuleBase::ddla_linalg::gpu_backend(td_ddla);
    cal_velocity_matrix(psi, pv, kv, velocity_basis_k, velocity_k, ddla);

    // sum n and m for current_k
    for (size_t ik = 0; ik != kv.get_nks(); ++ik)
    {
        for (size_t i_alpha = 0; i_alpha != 3; ++i_alpha)
        {
            for (size_t ib = 0; ib != PARAM.inp.nbands; ++ib)
            {
                current_k[ik][i_alpha] -= pelec->wg(ik, ib) * velocity_k[ik][i_alpha](ib, ib).real() / 2.0; // for unit
            }
        }
    }
    // Taoni fix 2026-07-12: Reduce the current_k values across all MPI processes to get the total current for each k-point.
    for (size_t ik = 0; ik != kv.get_nks(); ++ik)
    {
        Parallel_Reduce::reduce_all(current_k[ik].x);
        Parallel_Reduce::reduce_all(current_k[ik].y);
        Parallel_Reduce::reduce_all(current_k[ik].z);
    }
    for (size_t i_alpha = 0; i_alpha < 3; ++i_alpha)
    {
        delete rR[i_alpha];
        for (int ik = 0; ik < kv.get_nks(); ik++)
        {
            delete[] velocity_basis_k[ik][i_alpha];
        }
    }

    ModuleBase::timer::end("ModuleIO", "cal_current_exx");
    ModuleBase::TITLE("ModuleIO", "cal_current_exx");
}
template <typename TR>
void ModuleIO::write_current(const UnitCell& ucell,
                             const Grid_Driver& GridD,
                             const int istep,
                             const psi::Psi<std::complex<double>>* psi,
                             const elecstate::ElecState* pelec,
                             const K_Vectors& kv,
                             const Parallel_Orbitals* pv,
                             const LCAO_Orbitals& orb,
                             TD_info* td_p,
                             const hamilt::HContainer<TR>* sR,
                             const std::vector<hamilt::HContainer<TR>*>& spin_hR,
                             const Exx_NAO<std::complex<double>>& exx_nao,
                             const Exx_Info& exx_info)
{
    ModuleBase::TITLE("ModuleIO", "write_current");
    ModuleBase::timer::start("ModuleIO", "write_current");
    // Restart replay is skipped by the caller, so only a fresh run writes step zero.
    const std::ios::openmode mode = istep == 0 ? std::ios::out | std::ios::trunc : std::ios::app;
    double omega = ucell.omega;

    std::vector<ModuleBase::Vector3<double>> current_k;
    std::vector<std::unique_ptr<hamilt::HContainer<std::complex<double>>>> full_hR;
    std::vector<const hamilt::HContainer<std::complex<double>>*> current_hR;
    for (const hamilt::HContainer<TR>* hR : spin_hR)
    {
        std::unique_ptr<hamilt::HContainer<std::complex<double>>> matrix(
            new hamilt::HContainer<std::complex<double>>(pv));
        hamilt::HContainer<std::complex<double>>* matrix_ptr = matrix.get();
        sum_HR(ucell, *pv, kv, hR, matrix_ptr, exx_nao, exx_info, *td_p);
        current_hR.push_back(matrix_ptr);
        full_hR.push_back(std::move(matrix));
    }
    current_k.resize(kv.get_nks());
    cal_current_comm_k(ucell, GridD, orb, pv, kv, td_p, *sR, current_hR, psi, pelec, current_k);

    int nspin0 = 1;
    if (PARAM.inp.nspin == 2)
    {
        nspin0 = 2;
    }
    for (int is = 0; is < nspin0; ++is)
    {
        int kpoint_index = 0;
        for (int ik = 0; ik < kv.get_nks(); ik++)
        {
            if (is == kv.isk[ik])
            {
                ++kpoint_index;
                if (GlobalV::MY_RANK == 0 && TD_info::out_current_k)
                {
                    std::string filename = PARAM.globalv.global_out_dir + "current_s" + std::to_string(is + 1) + "k"
                                           + std::to_string(kpoint_index) + "_comm.txt";
                    std::ofstream fout;
                    fout.open(filename, mode);
                    fout << std::right << std::setw(6) << istep + 1 << std::scientific << std::setprecision(12);
                    for (int direction = 0; direction < 3; ++direction)
                    {
                        fout << "  " << std::setw(19) << current_k[ik][direction] / omega;
                    }
                    fout << std::endl;
                    fout.close();
                }
            }
        }
    }

    ModuleBase::Vector3<double> current_total;
    for (int dir = 0; dir < 3; dir++)
    {
        for (int ik = 0; ik < kv.get_nks(); ik++)
        {
            current_total[dir] += current_k[ik][dir];
        }
    }
    if (GlobalV::MY_RANK == 0)
    {
        std::string filename = PARAM.globalv.global_out_dir + "current_tot_comm.txt";
        std::ofstream fout;
        fout.open(filename, mode);
        fout << std::right << std::setw(6) << istep + 1 << std::scientific << std::setprecision(12);
        for (int direction = 0; direction < 3; ++direction)
        {
            fout << "  " << std::setw(19) << current_total[direction] / omega;
        }
        fout << std::endl;
        fout.close();
    }

    ModuleBase::timer::end("ModuleIO", "write_current");
}
template void ModuleIO::write_current<double>(const UnitCell& ucell,
                                              const Grid_Driver& GridD,
                                              const int istep,
                                              const psi::Psi<std::complex<double>>* psi,
                                              const elecstate::ElecState* pelec,
                                              const K_Vectors& kv,
                                              const Parallel_Orbitals* pv,
                                              const LCAO_Orbitals& orb,
                                              TD_info* td_p,
                                              const hamilt::HContainer<double>* sR,
                                              const std::vector<hamilt::HContainer<double>*>& spin_hR,
                                              const Exx_NAO<std::complex<double>>& exx_nao,
                                              const Exx_Info& exx_info);

template void ModuleIO::write_current<std::complex<double>>(const UnitCell& ucell,
                                                            const Grid_Driver& GridD,
                                                            const int istep,
                                                            const psi::Psi<std::complex<double>>* psi,
                                                            const elecstate::ElecState* pelec,
                                                            const K_Vectors& kv,
                                                            const Parallel_Orbitals* pv,
                                                            const LCAO_Orbitals& orb,
                                                            TD_info* td_p,
                                                            const hamilt::HContainer<std::complex<double>>* sR,
                                                            const std::vector<hamilt::HContainer<std::complex<double>>*>& spin_hR,
                                                            const Exx_NAO<std::complex<double>>& exx_nao,
                                                            const Exx_Info& exx_info);
#endif //__LCAO
