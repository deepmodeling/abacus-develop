#include "hamilt_ulr.h"
#include "dm_trans/dm_trans.h"
#include "source_base/parallel_blkcyc.h"
#include "source_hamilt/hamilt.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_lcao/module_lr/operator_casida/operator_lr_diag.h"
#include "source_lcao/module_lr/operator_casida/operator_lr_hxc.h"
#include "source_lcao/module_lr/utils/lr_util_print.h"
#ifdef __EXX
#include "source_lcao/module_lr/operator_casida/operator_lr_exx.h"
#endif

#include <cstddef>

namespace LR
{
template<typename T>
HamiltULR<T>::HamiltULR(const std::string& xc_kernel,
    const int& nspin,
    const int& naos,
    const std::vector<int>& nocc,   ///< {up, down}
    const std::vector<int>& nvirt,   ///< {up, down}
    const UnitCell& ucell_in,
    const std::vector<double>& orb_cutoff,
    const Grid_Driver& gd_in,
    const psi::Psi<T>& psi_ks_in,
    const ModuleBase::matrix& eig_ks,
#ifdef __EXX
    std::weak_ptr<Exx_LRI<T>> exx_lri_in,
    const double& exx_alpha,
#endif
    const std::vector<std::shared_ptr<PotHxcLR>>& pot_in,
    const K_Vectors& kv_in,
    const std::vector<Parallel_Blkcyclic>& pX_in,   ///< {up, down}
    const Parallel_Blkcyclic& pc_in,
    const Parallel_Orbitals& pmat_in,
    const ModuleBase::DdlaContext* ddla_in) :nocc(nocc), nvirt(nvirt), pX(pX_in), ddla(ddla_in)
{
    nk = kv_in.get_nks() / nspin;
    ldim = nk * (pX[0].size() + pX[1].size());
    int pairs_per_kpoint = 0;
    for (std::size_t spin = 0; spin < nocc.size(); ++spin)
    {
        pairs_per_kpoint += nocc[spin] * nvirt[spin];
    }
    gdim = nk * pairs_per_kpoint;
    ModuleBase::TITLE("HamiltULR", "HamiltULR");
    this->DM_trans = LR_Util::make_unique<module_dm::DensityMatrix<T, T>>(&pmat_in, 1, kv_in.kvec_d, nk);
    LR_Util::initialize_DMR(*this->DM_trans, pmat_in, ucell_in, gd_in, orb_cutoff);
    // this->DM_trans->init_dmr(&gd_in, &ucell_in); // too large due to not restricted by orb_cutoff
    this->ops.resize(4);

    this->ops[0] = new OperatorLRDiag<T>(eig_ks.c, pX_in[0], nk, nocc[0], nvirt[0], /*add_on=*/true);
    this->ops[3] = new OperatorLRDiag<T>(eig_ks.c + nk * (nocc[0] + nvirt[0]), pX_in[1], nk, nocc[1], nvirt[1], /*add_on=*/true);

    auto newHxc = [this, &nspin, &naos, &nocc, &nvirt, &psi_ks_in, &pot_in, &ucell_in, &orb_cutoff, &gd_in, &kv_in, &pX_in, &pc_in, &pmat_in](const int& sl, const int& sr) { return new OperatorLRHxc<T>(nspin, naos, nocc, nvirt, psi_ks_in,
        *this->DM_trans, pot_in[sl], ucell_in, orb_cutoff, gd_in, kv_in, pX_in, pc_in, pmat_in, this->ddla, { sl,sr }, T(1.0), OperatorLRHxc<T>::MO_TO_AO_TYPE::CC_vo, hamilt::calculation_type::lr_dmtrans_hxc); };
    this->ops[0]->add(newHxc(0, 0));
    this->ops[1] = newHxc(0, 1);
    this->ops[2] = newHxc(1, 0);
    this->ops[3]->add(newHxc(1, 1));

#ifdef __EXX
    if (exx_kernel_list().count(xc_kernel) )
    {
        std::vector<psi::Psi<T>> psi_ks_spin = { LR_Util::get_psi_spin(psi_ks_in, 0, nk), LR_Util::get_psi_spin(psi_ks_in, 1, nk) };
        for (int is : {0, 1})
        {
            // this ground-state Casida operator defaults to MO_TO_AO_TYPE::CC_vo, which
            // never reads the force-only coxt_full/cvx_full buffers.
            this->ops[(is << 1) + is]->add(new OperatorLREXX<T>(nspin, naos, nocc[is], nvirt[is], ucell_in, psi_ks_spin[is],
                *this->DM_trans, exx_lri_in, kv_in, pX_in[is], pc_in, pmat_in, this->ddla,
                /*cal_force=*/false,
                (xc_kernel == "hf" ? 1.0 : exx_alpha), OperatorLREXX<T>::MO_TO_AO_TYPE::CC_vo, {}, hamilt::calculation_type::lr_dmtrans_exx));
        }
    }
#endif

    this->cal_dm_trans = [this, &psi_ks_in, &pc_in, naos, &nocc, &nvirt, &pmat_in](const int& is, const T* const X)->void
        {
            const psi::Psi<T> psi_ks_is = LR_Util::get_psi_spin(psi_ks_in, is, nk);
            // LR_Util::print_value(X, pX_in[is].size());
#ifdef __MPI
            std::vector<ct::Tensor>  dm_trans_2d = cal_dm_trans_pblas(this->ddla, X, pX[is], psi_ks_is, pc_in, naos, nocc[is], nvirt[is], pmat_in.para_2d(), (T)1.0 / (T)nk);
            if (this->tdm_sym)
                for (auto& t: dm_trans_2d)
                    LR_Util::matsym(this->ddla, t.data<T>(), naos, pmat_in.para_2d());
#else
            std::vector<ct::Tensor>  dm_trans_2d = cal_dm_trans_blas(X, psi_ks_is, nocc[is], nvirt[is], (T)1.0 / (T)nk);
            if (this->tdm_sym)
                for (auto& t: dm_trans_2d)
                    LR_Util::matsym(t.data<T>(), naos);
#endif
            // LR_Util::print_tensor<T>(dm_trans_2d[0], "DMtrans(k=0)", &pmat_in);
            // tensor to vector, then set DMK
            for (int ik = 0; ik < nk; ++ik)
            {
                this->DM_trans->set_dmk_ptr(ik, dm_trans_2d[ik].data<T>());
            }
        };
}

template<typename T>
HamiltULR<T>::~HamiltULR()
{
    for (hamilt::Operator<T>*& op: ops)
    {
        delete op;
    }
}

template<typename T>
void HamiltULR<T>::hPsi(const T* const psi_in, T* const hpsi, const int ld_psi, const int& nband) const
{
    ModuleBase::TITLE("HamiltULR", "hPsi");
    assert(ld_psi == this->ldim);
    const std::vector<std::size_t> xdim_is = {
        static_cast<std::size_t>(nk) * pX[0].size(),
        static_cast<std::size_t>(nk) * pX[1].size()
    };
    /// band-wise act (also works for close-shell, but not efficient)
    for (int ib = 0;ib < nband;++ib)
    {
        const int offset_band = ib * ld_psi;
        // every one of the four spin blocks accumulates into this band's output, and the
        // diagonal `OperatorLRDiag`s now add rather than assign, so clear it first
        std::fill(hpsi + offset_band, hpsi + offset_band + ld_psi, T(0));
        for (int is_bj : {0, 1})
        {
            const int offset_bj = offset_band + is_bj * xdim_is[0];
            cal_dm_trans(is_bj, psi_in + offset_bj);   // calculate transition density matrix here
            typename OperatorLRHxc<T>::TransitionDensityCache density_cache;
            for (int is_ai : {0, 1})
            {
                const int offset_ai = offset_band + is_ai * xdim_is[0];
                hamilt::Operator<T>* node(this->ops[(is_ai << 1) + is_bj]);
                while (node != nullptr)
                {
                    const T* input = psi_in + offset_bj;
                    T* output = hpsi + offset_ai;
                    act_with_shared_density(node, xdim_is[is_bj], input, output, density_cache);
                    node = (hamilt::Operator<T>*)(node->next_op);
                }
            }
        }
    }
}

template<typename T>
std::vector<T> HamiltULR<T>::matrix()const
{
    ModuleBase::TITLE("HamiltULR", "matrix");
    const std::vector<int> npairs = { this->nocc[0] * this->nvirt[0], this->nocc[1] * this->nvirt[1] };
    const std::vector<std::size_t> ldim_is = {
        static_cast<std::size_t>(nk) * pX[0].size(),
        static_cast<std::size_t>(nk) * pX[1].size()
    };
    const std::vector<int> gdim_is = { nk * npairs[0], nk * npairs[1] };
    std::vector<T> Amat_full(gdim * gdim, 0.0);
    for (int is_bj : {0, 1})
    {
        const int no = this->nocc[is_bj];
        const int nv = this->nvirt[is_bj];
        const Parallel_Blkcyclic& px = this->pX[is_bj];
        const int loffset_bj = is_bj * ldim_is[0];
        const int goffset_bj = is_bj * gdim_is[0];
        for (int ik_bj = 0;ik_bj < nk;++ik_bj)
        {
            for (int j = 0;j < no;++j)
            {
                for (int b = 0;b < nv;++b)
                {
                    const int gcol = goffset_bj + ik_bj * npairs[is_bj] + j * nv + b;//global
                    const int storage_size = std::max(this->ldim, 1);
                    std::vector<T> X_bj(storage_size, T(0));
                    const int lj = px.icloc(j);
                    const int lb = px.irloc(b);
                    const int lcol = loffset_bj + ik_bj * px.size() + lj * px.nrloc() + lb;//local
                    if (px.in_this_processor(b, j))
                    {
                        X_bj[lcol] = T(1);
                    }
                    this->cal_dm_trans(is_bj, X_bj.data() + loffset_bj);
                    std::vector<T> Aloc_col(storage_size, T(0)); // a col of A matrix (local)
                    for (int is_ai : {0, 1})
                    {
                        const int goffset_ai = is_ai * gdim_is[0];
                        const int loffset_ai = is_ai * ldim_is[0];
                        const Parallel_Blkcyclic& pax = this->pX[is_ai];
                        hamilt::Operator<T>* node(this->ops[(is_ai << 1) + is_bj]);
                        while (node != nullptr)
                        {
                            node->act(1, ldim_is[is_bj], /*npol=*/1, X_bj.data() + loffset_bj, Aloc_col.data() + loffset_ai);
                            node = (hamilt::Operator<T>*)(node->next_op);
                        }
#ifdef __MPI
                        for (int ik_ai = 0;ik_ai < this->nk;++ik_ai)
                        {
                            // The block being gathered is the OUT channel's, so its global
                            // shape is (nvirt[is_ai], nocc[is_ai]). Passing the IN channel's
                            // `nv`/`no` copies the wrong number of elements as soon as the
                            // two channels differ in size.
                            LR_Util::gather_2d_to_full(pax, Aloc_col.data() + loffset_ai + ik_ai * pax.size(),
                                Amat_full.data() + gcol * gdim /*col, bj*/ + goffset_ai + ik_ai * npairs[is_ai]/*row, ai*/,
                                false, this->nvirt[is_ai], this->nocc[is_ai]);
                        }
#else
                        // `Aloc_col` is the LOCAL vector, so it is indexed by `loffset_ai`
                        // (the two coincide only on one process).
                        std::memcpy(Amat_full.data() + gcol * gdim + goffset_ai, Aloc_col.data() + loffset_ai, gdim_is[is_ai] * sizeof(T));
#endif
                    }
                }
            }
        }
    }
    std::cout << "Full A matrix:" << std::endl;
    LR_Util::print_value(Amat_full.data(), gdim, gdim);
    return Amat_full;
}
template class HamiltULR<double>;
template class HamiltULR<std::complex<double>>;
}
