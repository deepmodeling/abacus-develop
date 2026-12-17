#include "op_pw_exx.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "source_cell/reciprocal_grid.h"
#include "source_io/module_parameter/parameter.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#ifdef __CUDA
#include <cuda_runtime_api.h>
#endif

namespace hamilt
{
#ifdef __CUDA
namespace
{
class CudaHostRegistration
{
  public:
    CudaHostRegistration(void *data, std::size_t bytes, bool enabled) : data_(data)
    {
        if (enabled)
        {
            const cudaError_t err = cudaHostRegister(data_, bytes, cudaHostRegisterPortable);
            if (err != cudaSuccess)
            {
                throw std::runtime_error("failed to register potential CPU memory operations");
            }
            registered_ = true;
        }
    }

    ~CudaHostRegistration()
    {
        if (registered_)
        {
            cudaHostUnregister(data_);
        }
    }

    CudaHostRegistration(const CudaHostRegistration &) = delete;
    CudaHostRegistration &operator=(const CudaHostRegistration &) = delete;

  private:
    void *data_;
    bool registered_ = false;
};
} // namespace
#endif

extern template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU>;
extern template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU>;
#if ((defined __CUDA) || (defined __ROCM))
extern template class OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU>;
extern template class OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU>;
#endif

template <typename Real, typename Device>
void get_exx_potential(
    const int *nmp,
    const ModulePW::PW_Basis_K *wfcpw,
    ModulePW::PW_Basis *rhopw_dev,
    Real *pot,
    double tpiba,
    bool gamma_extrapolation,
    int ik,
    const ModuleBase::Vector3<double> &q_c,
    const ModuleBase::Vector3<double> &q_d,
    bool is_stress,
    const CoulombParam &coulomb_param_in,
    const std::vector<std::vector<double>> &fock_div,
    const std::vector<std::vector<double>> &erfc_div)
{
    using syncmem_real_c2d_op = base_device::memory::synchronize_memory_op<Real, Device, base_device::DEVICE_CPU>;

    Real nqs_half1 = 0.5 * nmp[0];
    Real nqs_half2 = 0.5 * nmp[1];
    Real nqs_half3 = 0.5 * nmp[2];

    int npw = rhopw_dev->npw;
    double tpiba2 = tpiba * tpiba;
    const ModuleBase::Vector3<double> &k_c = wfcpw->kvec_c[ik];
    const ModuleBase::Vector3<double> &k_d = wfcpw->kvec_d[ik];
    std::vector<Real> pot_cpu(npw, 0);

    // calculate Fock pot
    std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string, std::string>>>::const_iterator
        it_fock = coulomb_param_in.find(Conv_Coulomb_Pot_K::Coulomb_Type::Fock);
    if (it_fock != coulomb_param_in.end())
    {
        for (int i = 0; i < it_fock->second.size(); i++)
        {
            std::map<std::string, std::string> param = it_fock->second[i];
            const double exx_div = fock_div[ik][i];
            double alpha = std::stod(param["alpha"]);
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for (int ig = 0; ig < rhopw_dev->npw; ig++)
            {
                const ModuleBase::Vector3<double> g_d = rhopw_dev->gdirect[ig];
                const ModuleBase::Vector3<double> kqg_d = k_d - q_d + g_d;
                // For gamma_extrapolation (https://doi.org/10.1103/PhysRevB.79.205114)
                // 7/8 of the points in the grid are "activated" and 1/8 are disabled.
                // grid_factor is designed for the 7/8 of the grid to function like all of the points
                Real grid_factor = 1;
                double extrapolate_grid = 8.0 / 7.0;
                if (gamma_extrapolation)
                {
                    // if isint(kqg_d[0] * nqs_half1) && isint(kqg_d[1] * nqs_half2) && isint(kqg_d[2] * nqs_half3)
                    auto isint = [](double x)
                    {
                        double epsilon = 1e-6; // this follows the isint judgement in q-e
                        return std::abs(x - std::round(x)) < epsilon;
                    };
                    if (isint(kqg_d[0] * nqs_half1) && isint(kqg_d[1] * nqs_half2) && isint(kqg_d[2] * nqs_half3))
                    {
                        grid_factor = 0;
                    }
                    else
                    {
                        grid_factor = extrapolate_grid;
                    }
                }

                Real gg = (k_c - q_c + rhopw_dev->gcar[ig]).norm2() * tpiba2;
                // if (kqgcar2 > 1e-12) // vasp uses 1/40 of the smallest (k spacing)**2
                if (gg >= 1e-8)
                {
                    Real fac = -ModuleBase::FOUR_PI * ModuleBase::e2 / gg;
                    pot_cpu[ig] += fac * grid_factor * alpha;
                }
                // }
                else
                {
                    pot_cpu[ig] += exx_div * alpha;
                }
                // assert(is_finite(density_recip[ig]));
            }
        }
    }

    // calculate erfc pot
    std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string, std::string>>>::const_iterator
        it_erfc = coulomb_param_in.find(Conv_Coulomb_Pot_K::Coulomb_Type::Erfc);
    if (it_erfc != coulomb_param_in.end())
    {
        for (int i = 0; i < it_erfc->second.size(); i++)
        {
            std::map<std::string, std::string> param = it_erfc->second[i];
            double erfc_omega = std::stod(param["omega"]);
            double erfc_omega2 = erfc_omega * erfc_omega;
            double alpha = std::stod(param["alpha"]);
            const double exx_div = erfc_div[ik][i];
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for (int ig = 0; ig < rhopw_dev->npw; ig++)
            {
                const ModuleBase::Vector3<double> g_d = rhopw_dev->gdirect[ig];
                const ModuleBase::Vector3<double> kqg_d = k_d - q_d + g_d;
                // For gamma_extrapolation (https://doi.org/10.1103/PhysRevB.79.205114)
                // 7/8 of the points in the grid are "activated" and 1/8 are disabled.
                // grid_factor is designed for the 7/8 of the grid to function like all of the points
                Real grid_factor = 1;
                double extrapolate_grid = 8.0 / 7.0;
                if (gamma_extrapolation)
                {
                    // if isint(kqg_d[0] * nqs_half1) && isint(kqg_d[1] * nqs_half2) && isint(kqg_d[2] * nqs_half3)
                    auto isint = [](double x)
                    {
                        double epsilon = 1e-6; // this follows the isint judgement in q-e
                        return std::abs(x - std::round(x)) < epsilon;
                    };
                    if (isint(kqg_d[0] * nqs_half1) && isint(kqg_d[1] * nqs_half2) && isint(kqg_d[2] * nqs_half3))
                    {
                        grid_factor = 0;
                    }
                    else
                    {
                        grid_factor = extrapolate_grid;
                    }
                }

                Real gg = (k_c - q_c + rhopw_dev->gcar[ig]).norm2() * tpiba2;

                // if (kqgcar2 > 1e-12) // vasp uses 1/40 of the smallest (k spacing)**2
                if (gg >= 1e-8)
                {
                    Real fac = -ModuleBase::FOUR_PI * ModuleBase::e2 / gg;
                    pot_cpu[ig] += fac * (1.0 - std::exp(-gg / 4.0 / erfc_omega2)) * grid_factor * alpha;
                }
                // }
                else
                {
                    if (!gamma_extrapolation)
                    {
                        if (is_stress)
                        {
                            pot_cpu[ig] += (-ModuleBase::PI * ModuleBase::e2 / erfc_omega2) * alpha;
                        }
                        else
                        {
                            pot_cpu[ig] += (exx_div - ModuleBase::PI * ModuleBase::e2 / erfc_omega2) * alpha;
                        }
                    }
                    else
                    {
                        pot_cpu[ig] += exx_div * alpha;
                    }
                }
            }
        }
    }

    // copy the potential to the device memory
    Real *pot_cpu_data = pot_cpu.data();
#ifdef __CUDA
    const bool use_gpu = PARAM.inp.device == "gpu";
    const std::size_t bytes = sizeof(Real) * npw;
    CudaHostRegistration registration(pot_cpu_data, bytes, use_gpu);
#endif
    syncmem_real_c2d_op()(pot, pot_cpu_data, npw);
}

template <typename Real, typename Device>
void get_exx_stress_potential(
    const K_Vectors *kv,
    const ModulePW::PW_Basis_K *wfcpw,
    ModulePW::PW_Basis *rhopw_dev,
    Real *pot,
    double tpiba,
    bool gamma_extrapolation,
    double ucell_omega,
    int ik,
    const ModuleBase::Vector3<double> &q_c,
    const ModuleBase::Vector3<double> &q_d,
    const CoulombParam &coulomb_param_in)
{
    using syncmem_real_c2d_op = base_device::memory::synchronize_memory_op<Real, Device, base_device::DEVICE_CPU>;

    Real nqs_half1 = 0.5 * kv->nmp[0];
    Real nqs_half2 = 0.5 * kv->nmp[1];
    Real nqs_half3 = 0.5 * kv->nmp[2];

    int npw = rhopw_dev->npw;
    double tpiba2 = tpiba * tpiba;
    std::vector<Real> pot_cpu(npw, 0);

    // calculate Fock pot
    std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string, std::string>>>::const_iterator
        it_fock = coulomb_param_in.find(Conv_Coulomb_Pot_K::Coulomb_Type::Fock);
    if (it_fock != coulomb_param_in.end())
    {
        for (std::map<std::string, std::string> param : it_fock->second)
        {
            double alpha = std::stod(param["alpha"]);

            const ModuleBase::Vector3<double> k_c = wfcpw->kvec_c[ik];
            const ModuleBase::Vector3<double> k_d = wfcpw->kvec_d[ik];

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for (int ig = 0; ig < rhopw_dev->npw; ig++)
            {
                const ModuleBase::Vector3<double> g_d = rhopw_dev->gdirect[ig];
                const ModuleBase::Vector3<double> kqg_d = k_d - q_d + g_d;
                // For gamma_extrapolation (https://doi.org/10.1103/PhysRevB.79.205114)
                // 7/8 of the points in the grid are "activated" and 1/8 are disabled.
                // grid_factor is designed for the 7/8 of the grid to function like all of the points
                Real grid_factor = 1;
                double extrapolate_grid = 8.0 / 7.0;
                if (gamma_extrapolation)
                {
                    // if isint(kqg_d[0] * nqs_half1) && isint(kqg_d[1] * nqs_half2) && isint(kqg_d[2] * nqs_half3)
                    auto isint = [](double x)
                    {
                        double epsilon = 1e-6; // this follows the isint judgement in q-e
                        return std::abs(x - std::round(x)) < epsilon;
                    };
                    if (isint(kqg_d[0] * nqs_half1) && isint(kqg_d[1] * nqs_half2) && isint(kqg_d[2] * nqs_half3))
                    {
                        grid_factor = 0;
                    }
                    else
                    {
                        grid_factor = extrapolate_grid;
                    }
                }

                Real gg = (k_c - q_c + rhopw_dev->gcar[ig]).norm2() * tpiba2;
                // if (kqgcar2 > 1e-12) // vasp uses 1/40 of the smallest (k spacing)**2
                if (gg >= 1e-8)
                {
                    pot_cpu[ig] += 1.0 / gg * grid_factor * alpha;
                }
            }
        }
    }

    // calculate erfc pot
    std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string, std::string>>>::const_iterator
        it_erfc = coulomb_param_in.find(Conv_Coulomb_Pot_K::Coulomb_Type::Erfc);
    if (it_erfc != coulomb_param_in.end())
    {
        for (std::map<std::string, std::string> param : it_erfc->second)
        {
            double erfc_omega = std::stod(param["omega"]);
            double erfc_omega2 = erfc_omega * erfc_omega;
            double alpha = std::stod(param["alpha"]);

            const ModuleBase::Vector3<double> k_c = wfcpw->kvec_c[ik];
            const ModuleBase::Vector3<double> k_d = wfcpw->kvec_d[ik];

#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
            for (int ig = 0; ig < rhopw_dev->npw; ig++)
            {
                const ModuleBase::Vector3<double> g_d = rhopw_dev->gdirect[ig];
                const ModuleBase::Vector3<double> kqg_d = k_d - q_d + g_d;
                // For gamma_extrapolation (https://doi.org/10.1103/PhysRevB.79.205114)
                // 7/8 of the points in the grid are "activated" and 1/8 are disabled.
                // grid_factor is designed for the 7/8 of the grid to function like all of the points
                Real grid_factor = 1;
                double extrapolate_grid = 8.0 / 7.0;
                if (gamma_extrapolation)
                {
                    // if isint(kqg_d[0] * nqs_half1) && isint(kqg_d[1] * nqs_half2) && isint(kqg_d[2] * nqs_half3)
                    auto isint = [](double x)
                    {
                        double epsilon = 1e-6; // this follows the isint judgement in q-e
                        return std::abs(x - std::round(x)) < epsilon;
                    };
                    if (isint(kqg_d[0] * nqs_half1) && isint(kqg_d[1] * nqs_half2) && isint(kqg_d[2] * nqs_half3))
                    {
                        grid_factor = 0;
                    }
                    else
                    {
                        grid_factor = extrapolate_grid;
                    }
                }

                Real gg = (k_c - q_c + rhopw_dev->gcar[ig]).norm2() * tpiba2;
                // if (kqgcar2 > 1e-12) // vasp uses 1/40 of the smallest (k spacing)**2
                if (gg >= 1e-8)
                {
                    pot_cpu[ig] += (1.0 - (1.0 + gg / 4.0 / erfc_omega2) * std::exp(-gg / 4.0 / erfc_omega2)) /
                                   (1.0 - std::exp(-gg / 4.0 / erfc_omega2)) / gg * grid_factor * alpha;
                }
                // }
                else
                {
                    if (!gamma_extrapolation)
                    {
                        pot_cpu[ig] += 1.0 / 4.0 / erfc_omega2 * alpha;
                    }
                }
            }
        }
    }

    // copy the potential to the device memory
    Real *pot_cpu_data = pot_cpu.data();
#ifdef __CUDA
    const bool use_gpu = PARAM.inp.device == "gpu";
    const std::size_t bytes = sizeof(Real) * npw;
    CudaHostRegistration registration(pot_cpu_data, bytes, use_gpu);
#endif
    syncmem_real_c2d_op()(pot, pot_cpu_data, npw);
}

// Auxiliary-function correction evaluated at G+k-q for each target k.
// Retains the supplied source k-point weights, including nonuniform weights.
// Normalized by the total source weight at the sampled zero modes.
// References:
// Gygi and Baldereschi, Phys. Rev. B 34, 4405 (1986), https://doi.org/10.1103/PhysRevB.34.4405.
// Sorouri, Foulkes and Hine, J. Chem. Phys. 124, 064105 (2006), https://doi.org/10.1063/1.2166016.
double exx_divergence(
    const double &erfc_omega,
    const std::vector<ModuleBase::Vector3<double>> &qvec_c,
    const std::vector<ModuleBase::Vector3<double>> &qvec_d,
    const std::vector<double> &weights,
    const ModuleBase::Vector3<double> &k_c,
    const ModuleBase::Vector3<double> &k_d,
    const ModulePW::PW_Basis &rho_basis,
    const double &source_cutoff,
    const double &exchange_cutoff,
    const int *nmp,
    const bool &gamma_extrapolation,
    const double &omega)
{
    const double alpha = 10.0 / source_cutoff;
    const double tpiba2 = rho_basis.tpiba * rho_basis.tpiba;
    const double ggecut = exchange_cutoff / tpiba2;
    double div = 0.0;
    double zero_weight = 0.0;
    for (std::size_t iq = 0; iq < weights.size(); ++iq)
    {
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : div, zero_weight)
#endif
        for (int ig = 0; ig < rho_basis.npw; ++ig)
        {
            if (rho_basis.gg[ig] > ggecut)
            {
                continue;
            }
            const ModuleBase::Vector3<double> q_c = k_c - qvec_c[iq] + rho_basis.gcar[ig];
            const ModuleBase::Vector3<double> q_d = k_d - qvec_d[iq] + rho_basis.gdirect[ig];
            const double qq = q_c.norm2();
            if (qq * tpiba2 < 1e-8)
            {
                zero_weight += weights[iq];
                continue;
            }
            double grid_factor = 1.0;
            if (gamma_extrapolation)
            {
                bool coarse_point = true;
                for (int axis = 0; axis < 3; ++axis)
                {
                    const double coordinate = q_d[axis] * nmp[axis] * 0.5;
                    coarse_point = coarse_point && std::abs(coordinate - std::round(coordinate)) < 1e-6;
                }
                grid_factor = coarse_point ? 0.0 : 8.0 / 7.0;
            }
            double value = std::exp(-alpha * qq) / qq;
            if (erfc_omega > 0.0)
            {
                value *= -std::expm1(-qq * tpiba2 / (4.0 * erfc_omega * erfc_omega));
            }
            div += weights[iq] * value * grid_factor;
        }
    }
    Parallel_Reduce::reduce_pool(div);
    Parallel_Reduce::reduce_pool(zero_weight);
    // Independent target paths receive a correction only at sampled zero modes.
    if (zero_weight == 0.0)
    {
        return 0.0;
    }
    if (!gamma_extrapolation)
    {
        const double finite_part = erfc_omega > 0.0 ? tpiba2 / (4.0 * erfc_omega * erfc_omega) : -alpha;
        div += zero_weight * finite_part;
    }
    // Analytic radial Gaussian integral, with beta in physical reciprocal units.
    const double beta = alpha / tpiba2;
    double integral = 1.0 / std::sqrt(ModuleBase::PI * beta);
    if (erfc_omega > 0.0)
    {
        integral -= 1.0 / std::sqrt(ModuleBase::PI * (beta + 1.0 / (4.0 * erfc_omega * erfc_omega)));
    }
    div *= ModuleBase::e2 * ModuleBase::FOUR_PI / tpiba2;
    div -= ModuleBase::e2 * omega * integral;
    // The source occupation already contains the quadrature weight.
    return div / zero_weight;
}

void build_tr_partners(
    const K_Vectors &source_points,
    const ModuleBase::Matrix3 &latvec,
    const ModuleBase::Matrix3 &G,
    const int nspin,
    const std::vector<ModuleBase::Vector3<double>> &qvec_d,
    std::vector<bool> *has_tr,
    std::vector<ModuleBase::Vector3<double>> *q_tr_c,
    std::vector<ModuleBase::Vector3<double>> *q_tr_d,
    std::vector<std::array<int, 3>> *tr_shift)
{
    const int spin_mult = source_points.get_spin_mult();
    const int nq = source_points.get_nkstot() / spin_mult;
    has_tr->assign(nq, false);
    q_tr_c->assign(nq, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
    q_tr_d->assign(nq, ModuleBase::Vector3<double>(0.0, 0.0, 0.0));
    tr_shift->assign(nq, {{0, 0, 0}});
    const std::size_t nfull = source_points.kvec_c_full.size();
    if (nspin == 4 || nfull <= static_cast<std::size_t>(nq))
    {
        return;
    }

    constexpr double kpt_tol = 1.0e-6;
    const ModuleBase::Matrix3 latvec_t = latvec.Transpose();
    std::vector<ModuleBase::Vector3<double>> full_d(nfull);
    for (std::size_t i = 0; i < nfull; ++i)
    {
        full_d[i] = source_points.kvec_c_full[i] * latvec_t;
    }

    std::vector<bool> matched(nfull, false);
    std::size_t matched_count = 0;
    for (int q = 0; q < nq; ++q)
    {
        const ModuleBase::Vector3<double> &qd = qvec_d[q];
        const bool is_trim = ModuleCell::kpoints_equivalent(qd, -qd, kpt_tol);
        bool found_pos = false;
        bool found_neg = false;
        for (std::size_t i = 0; i < nfull; ++i)
        {
            if (matched[i])
            {
                continue;
            }
            if (ModuleCell::kpoints_equivalent(full_d[i], qd, kpt_tol))
            {
                matched[i] = true;
                ++matched_count;
                found_pos = true;
            }
            else if (!is_trim && ModuleCell::kpoints_equivalent(full_d[i], -qd, kpt_tol))
            {
                matched[i] = true;
                ++matched_count;
                found_neg = true;
            }
        }
        if (!found_pos)
        {
            ModuleBase::WARNING_QUIT(
                "OperatorEXXPW", "IBZ source k-point does not match the unreduced k-point mesh");
        }
        if (found_neg)
        {
            (*has_tr)[q] = true;
            ModuleBase::Vector3<double> partner_d = -qd;
            ModuleCell::restrict_kpt(partner_d, kpt_tol);
            (*q_tr_d)[q] = partner_d;
            (*q_tr_c)[q] = partner_d * G;
            for (int axis = 0; axis < 3; ++axis)
            {
                (*tr_shift)[q][axis] = static_cast<int>(std::lround(partner_d[axis] + qd[axis]));
            }
        }
    }
    if (matched_count != nfull)
    {
        ModuleBase::WARNING_QUIT("OperatorEXXPW", "PW EXX supports only symmetry = 0 or -1");
    }
}

void cal_exx_divs(
    const CoulombParam &coulomb_param,
    const K_Vectors &source_points,
    const std::vector<ModuleBase::Vector3<double>> &qvec_c,
    const std::vector<ModuleBase::Vector3<double>> &qvec_d,
    const std::vector<bool> &has_tr,
    const std::vector<ModuleBase::Vector3<double>> &q_tr_c,
    const std::vector<ModuleBase::Vector3<double>> &q_tr_d,
    const ModulePW::PW_Basis_K &target_basis,
    const ModulePW::PW_Basis &rho_basis,
    const double &source_cutoff,
    const double &exchange_cutoff,
    const bool &gamma_extrapolation,
    const double &omega,
    const int &nspin,
    const int &my_rank,
    std::vector<std::vector<double>> *fock_div,
    std::vector<std::vector<double>> *erfc_div)
{
    const int spin_mult = source_points.get_spin_mult();
    const int nq = source_points.get_nkstot() / spin_mult;
    const int nq_local = source_points.get_nks() / spin_mult;
    const double spin_deg = nspin == 1 ? 2.0 : 1.0;
    std::vector<double> weights(nq, 0.0);
    // A frozen source already contains the full q mesh in every target pool.
    const Parallel_Kpoints &pools = source_points.para_k;
    const bool distributed = pools.kpar > 1;
    if (!distributed || my_rank == pools.get_startpro_pool(pools.my_pool))
    {
        const int start = distributed ? pools.startk_pool[pools.my_pool] : 0;
        for (int iq = 0; iq < nq_local; ++iq)
        {
            weights[start + iq] = source_points.wk[iq] / spin_deg;
        }
    }
    if (distributed)
    {
        Parallel_Reduce::reduce_all(weights.data(), nq);
    }
    std::vector<ModuleBase::Vector3<double>> div_qc;
    std::vector<ModuleBase::Vector3<double>> div_qd;
    std::vector<double> div_weights;
    const std::size_t reserve_n = source_points.kvec_c_full.empty()
                                      ? static_cast<std::size_t>(nq)
                                      : source_points.kvec_c_full.size();
    div_qc.reserve(reserve_n);
    div_qd.reserve(reserve_n);
    div_weights.reserve(reserve_n);
    for (int iq = 0; iq < nq; ++iq)
    {
        const bool split = static_cast<std::size_t>(iq) < has_tr.size() && has_tr[iq];
        const double w = split ? 0.5 * weights[iq] : weights[iq];
        div_qc.push_back(qvec_c[iq]);
        div_qd.push_back(qvec_d[iq]);
        div_weights.push_back(w);
        if (split)
        {
            div_qc.push_back(q_tr_c[iq]);
            div_qd.push_back(q_tr_d[iq]);
            div_weights.push_back(w);
        }
    }
    fock_div->assign(target_basis.nks, std::vector<double>());
    erfc_div->assign(target_basis.nks, std::vector<double>());
    for (const CoulombParam::value_type &component : coulomb_param)
    {
        const bool screened = component.first == Conv_Coulomb_Pot_K::Coulomb_Type::Erfc;
        if (!screened && component.first != Conv_Coulomb_Pot_K::Coulomb_Type::Fock)
        {
            continue;
        }
        std::vector<std::vector<double>> &corrections = screened ? *erfc_div : *fock_div;
        for (int ik = 0; ik < target_basis.nks; ++ik)
        {
            for (const std::map<std::string, std::string> &param : component.second)
            {
                double correction = 0.0;
                if (!screened || param.at("singularity_correction") == "gygi")
                {
                    const double screening = screened ? std::stod(param.at("omega")) : 0.0;
                    correction = exx_divergence(
                        screening, div_qc, div_qd, div_weights, target_basis.kvec_c[ik], target_basis.kvec_d[ik],
                        rho_basis, source_cutoff, exchange_cutoff, source_points.nmp, gamma_extrapolation, omega);
                }
                corrections[ik].push_back(correction);
            }
        }
    }
}
template void get_exx_potential<float, base_device::DEVICE_CPU>(
    const int *,
    const ModulePW::PW_Basis_K *,
    ModulePW::PW_Basis *,
    float *,
    double,
    bool,
    int,
    const ModuleBase::Vector3<double> &,
    const ModuleBase::Vector3<double> &,
    bool,
    const CoulombParam &,
    const std::vector<std::vector<double>> &,
    const std::vector<std::vector<double>> &);
template void get_exx_potential<double, base_device::DEVICE_CPU>(
    const int *,
    const ModulePW::PW_Basis_K *,
    ModulePW::PW_Basis *,
    double *,
    double,
    bool,
    int,
    const ModuleBase::Vector3<double> &,
    const ModuleBase::Vector3<double> &,
    bool,
    const CoulombParam &,
    const std::vector<std::vector<double>> &,
    const std::vector<std::vector<double>> &);
template void get_exx_stress_potential<float, base_device::DEVICE_CPU>(
    const K_Vectors *,
    const ModulePW::PW_Basis_K *,
    ModulePW::PW_Basis *,
    float *,
    double,
    bool,
    double,
    int,
    const ModuleBase::Vector3<double> &,
    const ModuleBase::Vector3<double> &,
    const CoulombParam &);
template void get_exx_stress_potential<double, base_device::DEVICE_CPU>(
    const K_Vectors *,
    const ModulePW::PW_Basis_K *,
    ModulePW::PW_Basis *,
    double *,
    double,
    bool,
    double,
    int,
    const ModuleBase::Vector3<double> &,
    const ModuleBase::Vector3<double> &,
    const CoulombParam &);
#if ((defined __CUDA) || (defined __ROCM))
template void get_exx_potential<float, base_device::DEVICE_GPU>(
    const int *,
    const ModulePW::PW_Basis_K *,
    ModulePW::PW_Basis *,
    float *,
    double,
    bool,
    int,
    const ModuleBase::Vector3<double> &,
    const ModuleBase::Vector3<double> &,
    bool,
    const CoulombParam &,
    const std::vector<std::vector<double>> &,
    const std::vector<std::vector<double>> &);
template void get_exx_potential<double, base_device::DEVICE_GPU>(
    const int *,
    const ModulePW::PW_Basis_K *,
    ModulePW::PW_Basis *,
    double *,
    double,
    bool,
    int,
    const ModuleBase::Vector3<double> &,
    const ModuleBase::Vector3<double> &,
    bool,
    const CoulombParam &,
    const std::vector<std::vector<double>> &,
    const std::vector<std::vector<double>> &);
template void get_exx_stress_potential<float, base_device::DEVICE_GPU>(
    const K_Vectors *,
    const ModulePW::PW_Basis_K *,
    ModulePW::PW_Basis *,
    float *,
    double,
    bool,
    double,
    int,
    const ModuleBase::Vector3<double> &,
    const ModuleBase::Vector3<double> &,
    const CoulombParam &);
template void get_exx_stress_potential<double, base_device::DEVICE_GPU>(
    const K_Vectors *,
    const ModulePW::PW_Basis_K *,
    ModulePW::PW_Basis *,
    double *,
    double,
    bool,
    double,
    int,
    const ModuleBase::Vector3<double> &,
    const ModuleBase::Vector3<double> &,
    const CoulombParam &);
#endif
} // namespace hamilt
