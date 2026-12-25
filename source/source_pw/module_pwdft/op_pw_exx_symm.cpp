#include "source_pw/module_pwdft/op_pw_exx.h"

#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "source_cell/module_symmetry/symmetry.h"
#include "source_cell/reciprocal_grid.h"
#include "source_pw/module_pwdft/exx_fft_grid_policy.h"
#include "source_pw/module_pwdft/kernels/exx_rotate_op.h"

#include <cmath>
#include <complex>
#include <iostream>
#include <vector>

namespace hamilt
{
namespace
{
const double SYMM_VEC_TOL = 1.0e-8;

bool is_identity_matrix(const ModuleBase::Matrix3& m)
{
    return std::abs(m.e11 - 1.0) < SYMM_VEC_TOL && std::abs(m.e12) < SYMM_VEC_TOL && std::abs(m.e13) < SYMM_VEC_TOL
           && std::abs(m.e21) < SYMM_VEC_TOL && std::abs(m.e22 - 1.0) < SYMM_VEC_TOL && std::abs(m.e23) < SYMM_VEC_TOL
           && std::abs(m.e31) < SYMM_VEC_TOL && std::abs(m.e32) < SYMM_VEC_TOL && std::abs(m.e33 - 1.0) < SYMM_VEC_TOL;
}

bool is_zero_vector(const ModuleBase::Vector3<double>& v)
{
    return std::abs(v.x) < SYMM_VEC_TOL && std::abs(v.y) < SYMM_VEC_TOL && std::abs(v.z) < SYMM_VEC_TOL;
}

bool vectors_close(const ModuleBase::Vector3<double>& a, const ModuleBase::Vector3<double>& b)
{
    return std::abs(a.x - b.x) < SYMM_VEC_TOL && std::abs(a.y - b.y) < SYMM_VEC_TOL
           && std::abs(a.z - b.z) < SYMM_VEC_TOL;
}
} // namespace

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::init_full_q_mesh() const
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
        rep_kvec_d.assign(kv.kvec_d.begin(), kv.kvec_d.begin() + nq_ibz);
        rep_wk.assign(kv.wk.begin(), kv.wk.begin() + nq_ibz);
    }

    const double spin_deg = nspin_ == 1 ? 2.0 : 1.0;
    const ModuleBase::Matrix3 eye(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    const ModuleBase::Vector3<double> zero_vec(0.0, 0.0, 0.0);
    std::vector<ExxQPoint> points;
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
                const bool id_op = is_identity_matrix(qp.gmatrix) && is_zero_vector(qp.gtrans);
                qp.identity = !tr && id_op && vectors_close(k_full_d, qp.rep_kvec_d);
                qp.conjugate_only = tr && id_op && vectors_close(k_full_d, -qp.rep_kvec_d);
                points.push_back(qp);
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
            ModuleBase::Vector3<double> neg_k = -k_rep_d;
            ModuleCell::restrict_kpt(neg_k, 1.0e-6);
            const bool self_tr = ModuleCell::kpoints_equivalent(neg_k, k_rep_d, 1.0e-6);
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
            points.push_back(id_pt);

            if (!self_tr)
            {
                ExxQPoint tr_pt = id_pt;
                tr_pt.symop = 1;
                tr_pt.time_reversal = true;
                tr_pt.identity = false;
                tr_pt.qvec_d = neg_k;
                tr_pt.qvec_c = neg_k * ucell->G;
                tr_pt.conjugate_only = vectors_close(neg_k, -k_rep_d);
                points.push_back(tr_pt);
            }
        }
    }

    if (static_cast<int>(points.size()) <= nq_ibz)
    {
        return;
    }
    if (static_cast<int>(points.size()) != kv.get_nkstot_nospin())
    {
        ModuleBase::WARNING_QUIT(
            "OperatorEXXPW",
            "Reconstructed full EXX q-mesh size does not match unreduced k-point count.");
    }

    full_q_.swap(points);
    has_reduced_q_ = true;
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
bool OperatorEXXPW<T, Device>::select_symmetry_grid(const int min_shape[3]) const
{
    if (!has_reduced_q_)
    {
        return false;
    }
    std::vector<ExxSymmetryGridOperation> ops;
    for (std::size_t i = 0; i < full_q_.size(); ++i)
    {
        const ExxQPoint& qp = full_q_[i];
        if (qp.identity || qp.conjugate_only)
        {
            continue;
        }
        ExxSymmetryGridOperation op;
        op.symop = qp.symop;
        op.rotation = qp.gmatrix;
        op.translation = qp.gtrans;
        ops.push_back(op);
    }

    const long long min_vol = static_cast<long long>(min_shape[0]) * min_shape[1] * min_shape[2];
    const bool use_small_base = min_vol < wfcpw->nrxx;
    ExxFftGridPolicyInput input;
    input.initial_grid = use_small_base ? ExxFftGrid(min_shape[0], min_shape[1], min_shape[2])
                                        : ExxFftGrid(wfcpw->nx, wfcpw->ny, wfcpw->nz);
    input.operations = ops;
    input.max_grid_points = default_exx_fft_grid_max_points(input.initial_grid, sizeof(T));
    const ExxFftGridPolicyResult result = choose_exx_fft_grid(input);
    if (!result.found)
    {
        ModuleBase::WARNING_QUIT("OperatorEXXPW", describe_exx_fft_grid_fallback(input, result));
    }

    const ExxFftGrid wfc_grid(wfcpw->nx, wfcpw->ny, wfcpw->nz);
    if (result.grid == wfc_grid)
    {
        return true;
    }
    sg_nx = result.grid.nx;
    sg_ny = result.grid.ny;
    sg_nz = result.grid.nz;
    sg_nxyz = sg_nx * sg_ny * sg_nz;
    exx_sg_ok = true;
    if (sg_nxyz > wfcpw->nrxx)
    {
        const std::size_t source_size = static_cast<std::size_t>(npol_) * static_cast<std::size_t>(sg_nxyz);
        resmem_complex_op()(psi_mq_real, source_size);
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
T* OperatorEXXPW<T, Device>::prepare_source_orbital(
    const ExxQPoint& qp,
    const int rep_local_spin,
    const T* source_pw) const
{
    wfc_to_real_exx(source_pw, rep_local_spin);
    const std::size_t grid = static_cast<std::size_t>(exx_grid_size());
    if (qp.identity)
    {
        return psi_mq_real;
    }
    if (qp.conjugate_only)
    {
        exx_conjugate_real<T, Device>(psi_mq_real, psi_mq_real, grid);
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
    params.gmatrix = qp.gmatrix;
    params.gtrans = qp.gtrans;
    params.rep_kvec_d = qp.rep_kvec_d;
    params.full_kvec_d = qp.qvec_d;
    params.time_reversal = qp.time_reversal;
    T* rotated = psi_rot_real_.data<T>();
    exx_rotate_realspace<T, Device>(nx, ny, nz, params, psi_mq_real, rotated);
    return rotated;
}

template <typename T, typename Device>
void OperatorEXXPW<T, Device>::symmetrize_exx_stress(ModuleBase::matrix* sigma) const
{
    if (has_reduced_q_ && sigma != nullptr && ucell != nullptr && ucell->symm.nrotk > 0)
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
