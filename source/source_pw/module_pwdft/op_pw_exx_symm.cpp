#include "source_pw/module_pwdft/op_pw_exx.h"

#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_cell/reciprocal_grid.h"
#include "source_pw/module_pwdft/exx_fft_grid_policy.h"
#include "source_pw/module_pwdft/kernels/exx_rotate_op.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <vector>

namespace hamilt
{
namespace
{
const double SYMM_VEC_TOL = 1.0e-8;
const double KPT_EQUIV_TOL = 1.0e-6;

bool is_eye_mat(const ModuleBase::Matrix3& m)
{
    const bool row1 = std::abs(m.e11 - 1.0) < SYMM_VEC_TOL && std::abs(m.e12) < SYMM_VEC_TOL
                      && std::abs(m.e13) < SYMM_VEC_TOL;
    const bool row2 = std::abs(m.e21) < SYMM_VEC_TOL && std::abs(m.e22 - 1.0) < SYMM_VEC_TOL
                      && std::abs(m.e23) < SYMM_VEC_TOL;
    const bool row3 = std::abs(m.e31) < SYMM_VEC_TOL && std::abs(m.e32) < SYMM_VEC_TOL
                      && std::abs(m.e33 - 1.0) < SYMM_VEC_TOL;
    return row1 && row2 && row3;
}

bool is_zero_vec(const ModuleBase::Vector3<double>& v)
{
    const bool zero_x = std::abs(v.x) < SYMM_VEC_TOL;
    const bool zero_y = std::abs(v.y) < SYMM_VEC_TOL;
    const bool zero_z = std::abs(v.z) < SYMM_VEC_TOL;
    return zero_x && zero_y && zero_z;
}

bool vecs_close(const ModuleBase::Vector3<double>& a, const ModuleBase::Vector3<double>& b)
{
    const bool close_x = std::abs(a.x - b.x) < SYMM_VEC_TOL;
    const bool close_y = std::abs(a.y - b.y) < SYMM_VEC_TOL;
    const bool close_z = std::abs(a.z - b.z) < SYMM_VEC_TOL;
    return close_x && close_y && close_z;
}

int next_fft_dim(const int min_dim)
{
    const int primes[3] = {2, 3, 5};
    for (int dim = min_dim;; ++dim)
    {
        int rem = dim;
        for (int i = 0; i < 3; ++i)
        {
            while (rem % primes[i] == 0)
            {
                rem /= primes[i];
            }
        }
        if (rem == 1)
        {
            return dim;
        }
    }
}
} // namespace

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::init_full_q() const
{
    const K_Vectors& kv = *source_points_;
    const Parallel_Kpoints& pools = kv.para_k;
    const int nq_ibz = kv.get_nkstot() / kv.get_spin_mult();
    if (source_basis_ != wfcpw || nspin_ == 4 || nq_ibz <= 0)
    {
        return;
    }

    const bool has_kstars = !kv.kstars.empty() && static_cast<int>(kv.kstars.size()) == nq_ibz;
    const bool has_tr_only = !has_kstars && kv.get_nkstot_nospin() > nq_ibz && kv.get_is_mp();
    if (!has_kstars && !has_tr_only)
    {
        return;
    }

    std::vector<ModuleBase::Vector3<double>> rep_kvec_d;
    std::vector<double> rep_wk(nq_ibz, 0.0);
    if (pools.kpar > 1)
    {
#ifdef __MPI
        pools.gatherkvec(kv.kvec_d, rep_kvec_d);
        if (my_rank_ == pools.get_startpro_pool(pools.my_pool))
        {
            const int first = pools.startk_pool[pools.my_pool];
            for (int iq = 0; iq < pools.nks_np; ++iq)
            {
                rep_wk[first + iq] = kv.wk[iq];
            }
        }
        Parallel_Reduce::reduce_all(rep_wk.data(), nq_ibz);
#endif
    }
    else
    {
        const std::vector<ModuleBase::Vector3<double>>::const_iterator kvec_end = kv.kvec_d.begin() + nq_ibz;
        const std::vector<double>::const_iterator wk_end = kv.wk.begin() + nq_ibz;
        rep_kvec_d.assign(kv.kvec_d.begin(), kvec_end);
        rep_wk.assign(kv.wk.begin(), wk_end);
    }

    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;
    const ModuleBase::Matrix3 eye(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Vector3<double> zero_vec(0.0, 0.0, 0.0);
    std::vector<ExxQPoint> qpts;
    if (has_kstars)
    {
        const ModuleSymmetry::Symmetry& symm = ucell->symm;
        for (int rep = 0; rep < nq_ibz; ++rep)
        {
            const std::map<int, ModuleBase::Vector3<double>>& star = kv.kstars[rep];
            const int star_size = static_cast<int>(star.size());
            if (star_size <= 0)
            {
                continue;
            }
            const int owner = pools.kpar > 1 ? pools.whichpool[rep] : 0;
            const int local = pools.kpar > 1 ? (rep - pools.startk_pool[owner]) : rep;
            const double weight_scale = 1.0 / static_cast<double>(star_size);
            const double q_weight = rep_wk[rep] / (spin_deg * static_cast<double>(star_size));
            for (std::map<int, ModuleBase::Vector3<double>>::const_iterator it = star.begin(); it != star.end(); ++it)
            {
                const int isym = it->first;
                const ModuleBase::Vector3<double>& k_full_d = it->second;
                const bool tr = (isym >= symm.nrotk);
                const int base = tr ? (isym - symm.nrotk) : isym;
                if (base < 0 || base >= symm.nrotk)
                {
                    ModuleBase::WARNING_QUIT("OperatorEXXPW", "Invalid symmetry operation index in kstars.");
                }
                ExxQPoint qp;
                qp.rep_global = rep;
                qp.rep_local = local;
                qp.rep_pool = owner;
                qp.symop = isym;
                qp.time_reversal = tr;
                qp.gmatrix = symm.gmatrix[base];
                qp.gtrans = symm.gtrans[base];
                qp.rep_kvec_d = rep_kvec_d[rep];
                qp.qvec_d = k_full_d;
                qp.qvec_c = k_full_d * ucell->G;
                qp.weight = q_weight;
                qp.weight_scale = weight_scale;
                const bool id_op = is_eye_mat(qp.gmatrix) && is_zero_vec(qp.gtrans);
                const ModuleBase::Vector3<double> neg_rep = -qp.rep_kvec_d;
                qp.identity = !tr && id_op && vecs_close(k_full_d, qp.rep_kvec_d);
                qp.conjugate_only = tr && id_op && vecs_close(k_full_d, neg_rep);
                qpts.push_back(qp);
            }
        }
    }
    else
    {
        for (int rep = 0; rep < nq_ibz; ++rep)
        {
            const int owner = pools.kpar > 1 ? pools.whichpool[rep] : 0;
            const int local = pools.kpar > 1 ? (rep - pools.startk_pool[owner]) : rep;
            const ModuleBase::Vector3<double>& k_rep_d = rep_kvec_d[rep];
            const ModuleBase::Vector3<double> raw_neg_k = -k_rep_d;
            ModuleBase::Vector3<double> neg_k = raw_neg_k;
            ModuleCell::restrict_kpt(neg_k, KPT_EQUIV_TOL);
            const bool self_tr = ModuleCell::kpoints_equivalent(neg_k, k_rep_d, KPT_EQUIV_TOL);
            const int star_size = self_tr ? 1 : 2;
            const double weight_scale = 1.0 / static_cast<double>(star_size);
            const double q_weight = rep_wk[rep] / (spin_deg * static_cast<double>(star_size));

            ExxQPoint id_pt;
            id_pt.rep_global = rep;
            id_pt.rep_local = local;
            id_pt.rep_pool = owner;
            id_pt.symop = 0;
            id_pt.time_reversal = false;
            id_pt.identity = true;
            id_pt.conjugate_only = false;
            id_pt.gmatrix = eye;
            id_pt.gtrans = zero_vec;
            id_pt.rep_kvec_d = k_rep_d;
            id_pt.qvec_d = k_rep_d;
            id_pt.qvec_c = k_rep_d * ucell->G;
            id_pt.weight = q_weight;
            id_pt.weight_scale = weight_scale;
            qpts.push_back(id_pt);

            if (!self_tr)
            {
                ExxQPoint tr_pt = id_pt;
                tr_pt.symop = 1;
                tr_pt.time_reversal = true;
                tr_pt.identity = false;
                tr_pt.qvec_d = neg_k;
                tr_pt.qvec_c = neg_k * ucell->G;
                tr_pt.conjugate_only = vecs_close(neg_k, raw_neg_k);
                qpts.push_back(tr_pt);
            }
        }
    }

    if (static_cast<int>(qpts.size()) <= nq_ibz)
    {
        return;
    }
    if (static_cast<int>(qpts.size()) != kv.get_nkstot_nospin())
    {
        ModuleBase::WARNING_QUIT(
            "OperatorEXXPW",
            "Reconstructed full EXX q-mesh size does not match unreduced k-point count.");
    }

    full_q_.swap(qpts);
    has_reduced_q_ = true;
    has_kstars_q_ = has_kstars;
    qvec_c_.resize(full_q_.size());
    qvec_d_.resize(full_q_.size());
    q_weights_.resize(full_q_.size());
    for (std::size_t i = 0; i < full_q_.size(); ++i)
    {
        qvec_c_[i] = full_q_[i].qvec_c;
        qvec_d_[i] = full_q_[i].qvec_d;
        q_weights_[i] = full_q_[i].weight;
    }
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::symm_grid_shape(int* shape) const
{
    int gmin_tgt[3] = {0, 0, 0};
    int gmax_tgt[3] = {0, 0, 0};
    int gmin_src[3] = {0, 0, 0};
    int gmax_src[3] = {0, 0, 0};
    int hmax[3] = {0, 0, 0};

    for (int ik = 0; ik < wfcpw->nks; ++ik)
    {
        for (int ig = 0; ig < wfcpw->npwk[ik]; ++ig)
        {
            const ModuleBase::Vector3<double> g = wfcpw->getgdirect(ik, ig);
            for (int axis = 0; axis < 3; ++axis)
            {
                const int h = static_cast<int>(std::lround(g[axis]));
                gmin_tgt[axis] = std::min(gmin_tgt[axis], h);
                gmax_tgt[axis] = std::max(gmax_tgt[axis], h);
            }
        }
    }

    const Parallel_Kpoints& pools = source_points_->para_k;
    const bool shared = pools.kpar > 1;
    for (std::size_t idx = 0; idx < full_q_.size(); ++idx)
    {
        const ExxQPoint& qp = full_q_[idx];
        if (shared && qp.rep_pool != pools.my_pool)
        {
            continue;
        }
        const int rep_local = qp.rep_local;
        const double sgn = qp.time_reversal ? -1.0 : 1.0;
        const ModuleBase::Matrix3& r = qp.gmatrix;
        const double rk_x = qp.rep_kvec_d.x * r.e11 + qp.rep_kvec_d.y * r.e12 + qp.rep_kvec_d.z * r.e13;
        const double rk_y = qp.rep_kvec_d.x * r.e21 + qp.rep_kvec_d.y * r.e22 + qp.rep_kvec_d.z * r.e23;
        const double rk_z = qp.rep_kvec_d.x * r.e31 + qp.rep_kvec_d.y * r.e32 + qp.rep_kvec_d.z * r.e33;
        const int g0_x = static_cast<int>(std::lround(sgn * rk_x - qp.qvec_d.x));
        const int g0_y = static_cast<int>(std::lround(sgn * rk_y - qp.qvec_d.y));
        const int g0_z = static_cast<int>(std::lround(sgn * rk_z - qp.qvec_d.z));
        for (int ig = 0; ig < wfcpw->npwk[rep_local]; ++ig)
        {
            const ModuleBase::Vector3<double> g = wfcpw->getgdirect(rep_local, ig);
            const double rx = g.x * r.e11 + g.y * r.e12 + g.z * r.e13;
            const double ry = g.x * r.e21 + g.y * r.e22 + g.z * r.e23;
            const double rz = g.x * r.e31 + g.y * r.e32 + g.z * r.e33;
            const int rx_i = static_cast<int>(std::lround(sgn * rx));
            const int ry_i = static_cast<int>(std::lround(sgn * ry));
            const int rz_i = static_cast<int>(std::lround(sgn * rz));
            const int rot[3] = {rx_i + g0_x, ry_i + g0_y, rz_i + g0_z};
            for (int axis = 0; axis < 3; ++axis)
            {
                gmin_src[axis] = std::min(gmin_src[axis], rot[axis]);
                gmax_src[axis] = std::max(gmax_src[axis], rot[axis]);
            }
        }
    }

    for (int ig = 0; ig < rhopw_dev_->npw; ++ig)
    {
        for (int axis = 0; axis < 3; ++axis)
        {
            const int h = static_cast<int>(std::lround(rhopw_dev_->gdirect[ig][axis]));
            const int abs_h = std::abs(h);
            hmax[axis] = std::max(hmax[axis], abs_h);
        }
    }

    for (int axis = 0; axis < 3; ++axis)
    {
        if (shared)
        {
            Parallel_Reduce::reduce_min(gmin_tgt[axis]);
            Parallel_Reduce::reduce_max(gmax_tgt[axis]);
            Parallel_Reduce::reduce_min(gmin_src[axis]);
            Parallel_Reduce::reduce_max(gmax_src[axis]);
            Parallel_Reduce::reduce_max(hmax[axis]);
        }
        const int fwd_span = gmax_tgt[axis] - gmin_src[axis];
        const int bwd_span = gmax_src[axis] - gmin_tgt[axis];
        const int pair_bound = std::max(fwd_span, bwd_span) + hmax[axis];
        const int neg_tgt = -gmin_tgt[axis];
        const int neg_src = -gmin_src[axis];
        const int tgt_ext = std::max(neg_tgt, gmax_tgt[axis]);
        const int src_ext = std::max(neg_src, gmax_src[axis]);
        const int wfc_ext = std::max(tgt_ext, src_ext);
        const int map_ext = std::max(wfc_ext, hmax[axis]);
        const int map_bound = 2 * map_ext;
        const int bound = std::max(pair_bound, map_bound);
        const int min_dim = bound + 1;
        shape[axis] = next_fft_dim(min_dim);
    }
}

template <typename T, typename Device>
bool OperatorEXXPW<T, Device>::set_symm_grid() const
{
    if (!has_reduced_q_)
    {
        return false;
    }
    int min_shape[3] = {0, 0, 0};
    symm_grid_shape(min_shape);

    std::vector<ExxSymmGridOp> ops;
    for (std::size_t i = 0; i < full_q_.size(); ++i)
    {
        const ExxQPoint& qp = full_q_[i];
        if (qp.identity || qp.conjugate_only)
        {
            continue;
        }
        ExxSymmGridOp op;
        op.symop = qp.symop;
        op.rotation = qp.gmatrix;
        op.translation = qp.gtrans;
        ops.push_back(op);
    }

    const ExxFftGrid wfc_grid(wfcpw->nx, wfcpw->ny, wfcpw->nz);
    const std::size_t wfc_npts = static_cast<std::size_t>(wfcpw->nrxx);
    const long long min_vol = static_cast<long long>(min_shape[0]) * min_shape[1] * min_shape[2];
    const bool use_small_base = min_vol < wfcpw->nrxx;
    ExxGridQuery query;
    query.init_grid = use_small_base ? ExxFftGrid(min_shape[0], min_shape[1], min_shape[2]) : wfc_grid;
    query.ops = ops;
    const std::size_t default_cap = exx_grid_cap(query.init_grid, sizeof(T));
    query.max_npts = std::max(default_cap, wfc_npts);
    ExxGridChoice choice = choose_exx_grid(query);
    if (use_small_base && (!choice.found || choice.grid_npts >= wfc_npts))
    {
        ExxGridQuery fallback_q;
        fallback_q.init_grid = wfc_grid;
        fallback_q.ops = ops;
        fallback_q.max_npts = exx_grid_cap(wfc_grid, sizeof(T));
        const ExxGridChoice fallback_c = choose_exx_grid(fallback_q);
        if (fallback_c.found && (!choice.found || fallback_c.grid_npts <= choice.grid_npts))
        {
            choice = fallback_c;
        }
    }
    if (!choice.found)
    {
        ModuleBase::WARNING_QUIT("OperatorEXXPW", exx_grid_msg(query, choice));
    }

    if (choice.grid == wfc_grid)
    {
        return true;
    }
    sg_nx = choice.grid.nx;
    sg_ny = choice.grid.ny;
    sg_nz = choice.grid.nz;
    sg_nxyz = sg_nx * sg_ny * sg_nz;
    exx_sg_ok = true;
    if (sg_nxyz > wfcpw->nrxx)
    {
        const std::size_t src_size = static_cast<std::size_t>(npol_) * static_cast<std::size_t>(sg_nxyz);
        resmem_complex_op()(psi_mq_real, src_size);
    }
    if (my_rank_ == 0)
    {
        std::cout << " EXX symmetry-compatible FFT grid: (" << sg_nx << "," << sg_ny << "," << sg_nz << ") instead of ("
                  << wfcpw->nx << "," << wfcpw->ny << "," << wfcpw->nz << ") for ecut_exx = " << ecut_exx_ << " Ry"
                  << std::endl;
    }
    return true;
}

template <typename T, typename Device>
T* OperatorEXXPW<T, Device>::rot_src_wfc(
    const ExxQPoint* qp,
    const int rep_local_spin,
    const T* source_pw) const
{
    wfc_to_real_exx(source_pw, rep_local_spin);
    if (qp == nullptr || qp->identity)
    {
        return psi_mq_real;
    }
    const std::size_t grid = static_cast<std::size_t>(exx_grid_size());
    if (qp->conjugate_only)
    {
        exx_conj_real<T, Device>(psi_mq_real, psi_mq_real, grid);
        return psi_mq_real;
    }
    if (!exx_grid_active())
    {
        ModuleBase::WARNING_QUIT(
            "OperatorEXXPW",
            "Reduced-k PW EXX real-space symmetry rotation requires a local FFT box.");
    }
    const int nx = exx_sg_ok ? sg_nx : wfcpw->nx;
    const int ny = exx_sg_ok ? sg_ny : wfcpw->ny;
    const int nz = exx_sg_ok ? sg_nz : wfcpw->nz;
    psi_rot_real_.resize({static_cast<int>(grid)});
    ExxRotateParams params;
    params.gmatrix = qp->gmatrix;
    params.gtrans = qp->gtrans;
    params.rep_kvec_d = qp->rep_kvec_d;
    params.full_kvec_d = qp->qvec_d;
    params.time_reversal = qp->time_reversal;
    T* rotated = psi_rot_real_.data<T>();
    exx_rot_real<T, Device>(nx, ny, nz, params, psi_mq_real, rotated);
    return rotated;
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::symm_exx_stress(ModuleBase::matrix* sigma) const
{
    if (has_kstars_q_ && sigma != nullptr && ucell != nullptr && ucell->symm.nrotk > 0)
    {
        ucell->symm.symmetrize_mat3(*sigma, ucell->lat);
    }
}

template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>;
template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif

} // namespace hamilt
