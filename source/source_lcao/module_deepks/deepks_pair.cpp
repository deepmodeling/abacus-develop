#ifdef __MLALGO
#include "deepks_pair.h"
#include "deepks_basic.h"
#include "deepks_descriptor.h"
#include "deepks_fpre.h"
#include "deepks_pdm.h"
#include "deepks_spre.h"
#include "deepks_vdrpre.h"
#include "lcao_deepks_io.h"
#include "source_base/omp_thread_guard.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <numeric>

namespace DeePKS_domain
{
template <typename TK, typename TR>
void validate_pair_density(
    const std::vector<std::vector<TK>> &dmk,
    const hamilt::HContainer<TR> &sr,
    const Parallel_Blkcyclic &pv,
    const K_Vectors &kv,
    const double nelec)
{
    const ModuleBase::OmpThreadGuard thread_guard;
    const int n = pv.nrglb();
    const int nr = pv.nrloc();
    const int nc = pv.ncloc();
    const int nk = kv.get_nks();
    if (n <= 0 || n > std::numeric_limits<int>::max() / n || pv.ncglb() != n || nk <= 0 ||
        static_cast<std::size_t>(nk) != dmk.size() || kv.wk.size() < dmk.size() || kv.kvec_d.size() < dmk.size())
    {
        ModuleBase::WARNING_QUIT("validate_pair_density", "Invalid DM(k) dimensions");
    }
    const double weight = std::accumulate(kv.wk.begin(), kv.wk.begin() + nk, 0.0);
    double electrons = 0.0;
    double reversal_error = 0.0;
    for (int ik = 0; ik < nk; ++ik)
    {
        if (dmk[ik].size() != pv.size())
        {
            ModuleBase::WARNING_QUIT("validate_pair_density", "Invalid local DM(k) dimensions");
        }
        if (!std::isfinite(kv.wk[ik]) || kv.wk[ik] <= 0.0)
        {
            ModuleBase::WARNING_QUIT("validate_pair_density", "Fixed DM(k) requires positive k-point weights");
        }
        // A reduced mesh may store only one representative of a time-reversal pair.
        for (int jk = 0; jk <= ik; ++jk)
        {
            const ModuleBase::Vector3<double> sum = kv.kvec_d[ik] + kv.kvec_d[jk];
            if (std::abs(sum.x - std::round(sum.x)) < 1e-9 && std::abs(sum.y - std::round(sum.y)) < 1e-9 &&
                std::abs(sum.z - std::round(sum.z)) < 1e-9)
            {
                for (std::size_t i = 0; i < dmk[ik].size(); ++i)
                {
                    const double error = std::abs(dmk[ik][i] / kv.wk[ik] - std::conj(dmk[jk][i]) / kv.wk[jk]);
                    reversal_error = std::max(reversal_error, error);
                }
            }
        }
        std::vector<std::complex<double>> sk(nr * nc);
        hamilt::folding_HR(sr, sk.data(), kv.kvec_d[ik], nc, 0);
        const int size = n * n;
        std::vector<std::complex<double>> d(size);
        std::vector<std::complex<double>> s(size);
        for (int i = 0; i < nr; ++i)
        {
            for (int j = 0; j < nc; ++j)
            {
                // Copy the column-major DM(k) into the row-major tensor without transposing it.
                d[pv.irglb(i) * n + pv.icglb(j)] = dmk[ik][j * nr + i];
                s[pv.irglb(i) * n + pv.icglb(j)] = sk[i * nc + j];
            }
        }
        if (!pv.is_serial())
        {
            Parallel_Reduce::reduce_all(d.data(), size);
            Parallel_Reduce::reduce_all(s.data(), size);
        }
        const torch::Tensor density = torch::from_blob(d.data(), {n, n}, torch::kComplexDouble);
        const torch::Tensor overlap = torch::from_blob(s.data(), {n, n}, torch::kComplexDouble);
        const torch::Tensor adjoint = density.conj().transpose(0, 1);
        if (!torch::isfinite(density).all().item<bool>() || !torch::allclose(density, adjoint, 1e-9, 1e-10))
        {
            ModuleBase::WARNING_QUIT("validate_pair_density", "DM(k) must be finite and Hermitian");
        }
        // S = L L^H. The eigenvalues of L^H D L are the weighted occupations.
        try
        {
            const torch::Tensor lower = torch::linalg_cholesky(overlap);
            const torch::Tensor orthogonal = lower.conj().transpose(0, 1).mm(density).mm(lower);
            const torch::Tensor occ = torch::linalg_eigvalsh(orthogonal);
            electrons += occ.sum().item<double>();
            const double scale = weight / kv.wk[ik];
            if (occ.min().item<double>() * scale < -1e-7 || occ.max().item<double>() * scale > 2.0 + 1e-7)
            {
                ModuleBase::WARNING_QUIT("validate_pair_density", "DM(k) occupations must be in [0, 2]");
            }
        }
        catch (const std::exception &error)
        {
            ModuleBase::WARNING_QUIT("validate_pair_density", error.what());
        }
    }
    if (!pv.is_serial())
    {
        Parallel_Reduce::reduce_max(reversal_error);
    }
    if (reversal_error > 1e-8)
    {
        ModuleBase::WARNING_QUIT("validate_pair_density", "DM(k) violates time-reversal symmetry");
    }
    if (!std::isfinite(electrons) || std::abs(electrons - nelec) > 1e-7)
    {
        ModuleBase::WARNING_QUIT("validate_pair_density", "Sum of Tr[D(k) S(k)] does not match nelec");
    }
}

template void validate_pair_density(
    const std::vector<std::vector<double>> &,
    const hamilt::HContainer<double> &,
    const Parallel_Blkcyclic &,
    const K_Vectors &,
    const double);
template void validate_pair_density(
    const std::vector<std::vector<std::complex<double>>> &,
    const hamilt::HContainer<double> &,
    const Parallel_Blkcyclic &,
    const K_Vectors &,
    const double);
template void validate_pair_density(
    const std::vector<std::vector<std::complex<double>>> &,
    const hamilt::HContainer<std::complex<double>> &,
    const Parallel_Blkcyclic &,
    const K_Vectors &,
    const double);
} // namespace DeePKS_domain

template <typename TK>
DeePKS_domain::ForceStressLabelOperators DeePKS_domain::build_force_stress_operators(
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &grid,
    const std::vector<ModuleBase::Vector3<double>> &kvec_d,
    const LCAO_Deepks<TK> &ld,
    const std::vector<torch::Tensor> &gevdm,
    const bool force,
    const bool stress,
    const int rank)
{
    ForceStressLabelOperators result;
    if (force)
    {
        const int nks = kvec_d.size();
        torch::Tensor gdmx;
        const torch::Tensor gvx = cal_force_precalc<TK>(
            nks, ucell, orb, pv, grid, kvec_d, ld.deepks_param, ld.phialpha, ld.dm_r, gevdm, gdmx, rank);
        if (rank == 0)
        {
            result.force = -gvx.reshape({3 * ucell.nat, -1});
        }
    }
    if (stress)
    {
        const int nks = kvec_d.size();
        torch::Tensor gdmepsl;
        const torch::Tensor gvepsl = cal_stress_precalc<TK>(
            nks, ucell, orb, pv, grid, kvec_d, ld.deepks_param, ld.phialpha, ld.dm_r, gevdm, gdmepsl, rank);
        if (rank == 0)
        {
            result.stress = gvepsl.reshape({6, -1});
        }
    }
    return result;
}

void DeePKS_domain::write_pair_property(
    const std::string &property,
    const std::string &directory,
    const torch::Tensor &metric,
    const torch::Tensor &value,
    const bool gradient_labels,
    const int rank,
    std::ostream &ofs_running)
{
    if (rank != 0)
    {
        return;
    }
    if (gradient_labels)
    {
        const std::string metric_name = property + "_metric";
        const std::string projection_name = property + "_projection";
        const std::string metric_file = LCAO_deepks_io::get_filename(metric_name, directory, 1, -1, false, -1);
        const std::string projection_file = LCAO_deepks_io::get_filename(projection_name, directory, 1, -1, false, -1);
        LCAO_deepks_io::save_tensor2npy<double>(metric_file, metric, rank, ofs_running);
        LCAO_deepks_io::save_tensor2npy<double>(projection_file, value, rank, ofs_running);
    }
    else
    {
        const std::string correction_name = property + "_delta";
        const std::string correction_file = LCAO_deepks_io::get_filename(correction_name, directory, 1, -1, false, -1);
        LCAO_deepks_io::save_tensor2npy<double>(correction_file, value, rank, ofs_running);
    }
}

template DeePKS_domain::ForceStressLabelOperators DeePKS_domain::build_force_stress_operators<double>(
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    const std::vector<ModuleBase::Vector3<double>> &,
    const LCAO_Deepks<double> &,
    const std::vector<torch::Tensor> &,
    const bool,
    const bool,
    const int);
template DeePKS_domain::ForceStressLabelOperators DeePKS_domain::build_force_stress_operators<std::complex<double>>(
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    const std::vector<ModuleBase::Vector3<double>> &,
    const LCAO_Deepks<std::complex<double>> &,
    const std::vector<torch::Tensor> &,
    const bool,
    const bool,
    const int);

// ---------------------------------------------------------------------------

template <typename TK, typename TR>
DeePKS_domain::PairLabelSample DeePKS_domain::build_pair_label_sample(
    const int nlocal,
    const int nat,
    const std::vector<ModuleBase::Vector3<double>> &kvec_d,
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &GridD,
    const module_dm::DensityMatrix<TK, double> &dm,
    LCAO_Deepks<TK> &ld,
    const torch::Tensor &dot_phialpha_hamilt_target,
    const torch::Tensor &dot_phialpha_hamilt_base,
    const bool gradient_labels)
{
    ModuleBase::TITLE("DeePKS_domain", "build_pair_label_sample");
    ModuleBase::timer::start("DeePKS_domain", "build_pair_label_sample");
    const ModuleBase::OmpThreadGuard thread_guard;

    const DeePKS_Param &deepks_param = ld.deepks_param;
    const std::vector<hamilt::HContainer<double> *> &phialpha = ld.phialpha;

    DeePKS_domain::update_dmr(kvec_d, dm.get_dmk_vec(), ucell, orb, pv, GridD, ld.dm_r);

    bool init_pdm = false;
    std::vector<torch::Tensor> pdm(ld.pdm.size());
    DeePKS_domain::cal_pdm<TK>(init_pdm, deepks_param, kvec_d, ld.dm_r, phialpha, ucell, orb, GridD, pv, pdm);

    std::vector<torch::Tensor> descriptor;
    DeePKS_domain::cal_descriptor(nat, deepks_param, pdm, descriptor);
    torch::Tensor descriptor_out = torch::cat(descriptor).reshape({nat, deepks_param.des_per_atom});

    std::vector<torch::Tensor> gevdm;
    DeePKS_domain::cal_gevdm(nat, deepks_param, pdm, gevdm);

    PairLabelSample state;
    state.descriptor = descriptor_out.detach().contiguous();
    state.gevdm = gevdm;
    for (const torch::Tensor &block : pdm)
    {
        state.pdm.push_back(block.detach());
    }
    for (const torch::Tensor &block : descriptor)
    {
        state.descriptor_blocks.push_back(block.detach());
    }
    if (!gradient_labels)
    {
        ModuleBase::timer::end("DeePKS_domain", "build_pair_label_sample");
        return state;
    }

    cal_hr_label_precalc(
        nlocal, nat, deepks_param, phialpha, gevdm, ucell, orb, pv, GridD, dot_phialpha_hamilt_target,
        dot_phialpha_hamilt_base, state.metric, state.projection);

    ModuleBase::timer::end("DeePKS_domain", "build_pair_label_sample");
    return state;
}

template DeePKS_domain::PairLabelSample DeePKS_domain::build_pair_label_sample<double, double>(
    const int,
    const int,
    const std::vector<ModuleBase::Vector3<double>> &,
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    const module_dm::DensityMatrix<double, double> &,
    LCAO_Deepks<double> &,
    const torch::Tensor &,
    const torch::Tensor &,
    const bool);

template DeePKS_domain::PairLabelSample DeePKS_domain::build_pair_label_sample<std::complex<double>, double>(
    const int,
    const int,
    const std::vector<ModuleBase::Vector3<double>> &,
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    const module_dm::DensityMatrix<std::complex<double>, double> &,
    LCAO_Deepks<std::complex<double>> &,
    const torch::Tensor &,
    const torch::Tensor &,
    const bool);

template DeePKS_domain::PairLabelSample
DeePKS_domain::build_pair_label_sample<std::complex<double>, std::complex<double>>(
    const int,
    const int,
    const std::vector<ModuleBase::Vector3<double>> &,
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    const module_dm::DensityMatrix<std::complex<double>, double> &,
    LCAO_Deepks<std::complex<double>> &,
    const torch::Tensor &,
    const torch::Tensor &,
    const bool);

#endif
