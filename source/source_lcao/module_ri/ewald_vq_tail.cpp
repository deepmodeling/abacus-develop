#include "ewald_vq.hpp"

#include "ewald_mpi_utils.h"
#include "ewald_tail_utils.h"
#include "exx_rotate_abfs.h"
#include "source_base/tool_quit.h"
#include "source_basis/module_ao/orb_atomic_lm.h"

#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

// Members of Ewald_Vq that measure the bare-minus-Gaussian difference outside
// the real-space range.
// Helpers of this file.
namespace
{
template <typename T>
RI::Tensor<T> tensor_adjoint(const RI::Tensor<T> &tensor)
{
    return tensor.transpose();
}
RI::Tensor<std::complex<double>> tensor_adjoint(const RI::Tensor<std::complex<double>> &tensor)
{
    return tensor.dagger();
}
/// The block (key.atom_i, (key.atom_j, key.cell)) of a map of blocks,
/// or a null pointer when the map has no such block.
template <typename Tdata>
const RI::Tensor<Tdata> *find_tensor(
    const std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>> &tensor_map,
    const EwaldVqDetail::TailKey &key)
{
    typename std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>>::const_iterator outer =
        tensor_map.find(key.atom_i);
    if (outer == tensor_map.end())
    {
        return nullptr;
    }
    const std::pair<int, std::array<int, 3>> jr{key.atom_j, key.cell};
    typename std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>::const_iterator inner =
        outer->second.find(jr);
    return inner == outer->second.end() ? nullptr : &inner->second;
}
} // namespace
template <typename Tdata>
std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>>
Ewald_Vq<Tdata>::cal_realspace_difference(const UnitCell &ucell,
    const std::vector<TA> &list_A0,
    const std::vector<TAC> &list_A1,
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> &Vs_in,
    const bool truncate_analytic_tail)
{
    return this->cal_Vs_minus_gauss_with_tail(ucell, list_A0, list_A1, Vs_in, truncate_analytic_tail);
}

template <typename Tdata>
EwaldVqDetail::TailStats Ewald_Vq<Tdata>::cal_short_range_tail_stats(const UnitCell &ucell,
    const std::vector<EwaldVqDetail::TailKey> &local_keys,
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> &Vs_bare,
    const std::size_t local_production_blocks,
    const double local_reference_norm)
{
    using TailKey = EwaldVqDetail::TailKey;
    using TailBlockCoverage = EwaldVqDetail::TailBlockCoverage;

    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> projected_gaussian;
    const std::map<int, std::vector<std::pair<int, EwaldVqDetail::TailCell>>> grouped =
        EwaldVqDetail::group_tail_keys_by_atom(local_keys);
    for (typename std::map<int, std::vector<std::pair<int, EwaldVqDetail::TailCell>>>::const_iterator grouped_it =
             grouped.begin();
         grouped_it != grouped.end(); ++grouped_it)
    {
        const int iat0 = grouped_it->first;
        const std::vector<std::pair<int, EwaldVqDetail::TailCell>> &list_A1 = grouped_it->second;
        const std::vector<TA> list_A0{iat0};
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> gaussian = this->cal_Vs_gauss(ucell, list_A0, list_A1);
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> projected =
            this->project_Vs_dVs_gauss(ucell, list_A0, list_A1, gaussian);
        for (typename std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>::const_iterator projected_it = projected.begin();
             projected_it != projected.end(); ++projected_it)
        {
            projected_gaussian[projected_it->first].insert(projected_it->second.begin(), projected_it->second.end());
        }
    }
    std::map<TailKey, EwaldVqDetail::TailBlockPlan> plans;
    std::vector<TailKey> multipole_keys;
    for (const TailKey &key : local_keys)
    {
        const int it0 = ucell.iat2it[key.atom_i];
        const int ia0 = ucell.iat2ia[key.atom_i];
        const int it1 = ucell.iat2it[key.atom_j];
        const int ia1 = ucell.iat2ia[key.atom_j];
        const ModuleBase::Vector3<double> tau0 = ucell.atoms[it0].tau[ia0];
        const ModuleBase::Vector3<double> tau1 = ucell.atoms[it1].tau[ia1];
        const Abfs::Vector3_Order<double> delta = -tau0 + tau1 + (RI_Util::array3_to_Vector3(key.cell) * ucell.latvec);
        const double distance = delta.norm() * ucell.lat0;
        const double bare_support = this->abfs_rcut[it0] + this->abfs_rcut[it1];
        const double gaussian_support = this->g_abfs_rcut[it0] + this->g_abfs_rcut[it1];

        const RI::Tensor<Tdata> *bare = find_tensor(Vs_bare, key);
        const RI::Tensor<Tdata> *gaussian = find_tensor(projected_gaussian, key);
        const EwaldVqDetail::TailBlockPlan plan = EwaldVqDetail::plan_tail_block(
            bare != nullptr, gaussian != nullptr, distance, bare_support, gaussian_support);
        plans[key] = plan;
        if (plan.use_bare_multipole || plan.use_gaussian_multipole)
        {
            multipole_keys.push_back(key);
        }
    }
    const std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> multipole_blocks =
        this->cal_analytic_multipole_Vs(ucell, multipole_keys);

    EwaldVqDetail::TailStats local_stats;
    local_stats.production_blocks = local_production_blocks;
    local_stats.reference_norm = local_reference_norm;
    std::map<TailKey, TailBlockCoverage> coverage;
    std::map<TailKey, RI::Tensor<Tdata>> differences;
    for (const TailKey &key : local_keys)
    {
        const int it0 = ucell.iat2it[key.atom_i];
        const int ia0 = ucell.iat2ia[key.atom_i];
        const int it1 = ucell.iat2it[key.atom_j];
        const int ia1 = ucell.iat2ia[key.atom_j];
        const ModuleBase::Vector3<double> tau0 = ucell.atoms[it0].tau[ia0];
        const ModuleBase::Vector3<double> tau1 = ucell.atoms[it1].tau[ia1];
        const Abfs::Vector3_Order<double> delta = -tau0 + tau1 + (RI_Util::array3_to_Vector3(key.cell) * ucell.latvec);
        const double distance = delta.norm() * ucell.lat0;
        const EwaldVqDetail::TailBlockPlan plan = plans.at(key);
        coverage[key] = plan.coverage;

        const RI::Tensor<Tdata> *bare = find_tensor(Vs_bare, key);
        const RI::Tensor<Tdata> *gaussian = find_tensor(projected_gaussian, key);
        const RI::Tensor<Tdata> *analytic = find_tensor(multipole_blocks, key);
        if (plan.use_bare_multipole)
        {
            bare = analytic;
        }
        if (plan.use_gaussian_multipole)
        {
            gaussian = analytic;
        }
        EwaldVqDetail::TailSample sample;
        sample.key = key;
        sample.distance = distance;
        if (bare != nullptr)
        {
            sample.bare_norm = bare->norm(2.0);
        }
        if (gaussian != nullptr)
        {
            sample.gaussian_norm = gaussian->norm(2.0);
        }
        if (plan.coverage == TailBlockCoverage::Common && bare != nullptr && gaussian != nullptr)
        {
            const RI::Tensor<Tdata> difference(*bare - *gaussian);
            sample.difference_norm = difference.norm(2.0);
            differences.emplace(key, std::move(difference));
        }
        else if (plan.coverage == TailBlockCoverage::AnalyticCancellation)
        {
            sample.bare_norm = 0.0;
            sample.gaussian_norm = 0.0;
        }
        else
        {
            local_stats.coverage_complete = false;
        }
        EwaldVqDetail::accumulate_tail_sample(local_stats, sample);
    }
    for (typename std::map<TailKey, TailBlockCoverage>::const_iterator coverage_it = coverage.begin();
         coverage_it != coverage.end(); ++coverage_it)
    {
        const TailKey &key = coverage_it->first;
        const TailBlockCoverage block_coverage = coverage_it->second;
        if (!(EwaldVqDetail::canonical_hermitian_key(key) == key))
        {
            continue;
        }
        const TailKey partner = EwaldVqDetail::hermitian_partner(key);
        const typename std::map<TailKey, TailBlockCoverage>::const_iterator partner_coverage = coverage.find(partner);
        if (partner_coverage == coverage.end() || block_coverage == TailBlockCoverage::Incomplete ||
            partner_coverage->second == TailBlockCoverage::Incomplete)
        {
            local_stats.coverage_complete = false;
            continue;
        }
        const typename std::map<TailKey, RI::Tensor<Tdata>>::const_iterator difference = differences.find(key);
        const typename std::map<TailKey, RI::Tensor<Tdata>>::const_iterator partner_difference =
            differences.find(partner);
        if (difference != differences.end() && partner_difference != differences.end())
        {
            const RI::Tensor<Tdata> partner_adjoint = tensor_adjoint(partner_difference->second);
            local_stats.hermitian_residual =
                std::max(local_stats.hermitian_residual, (difference->second - partner_adjoint).norm(2.0));
        }
        else if (difference != differences.end())
        {
            local_stats.hermitian_residual = std::max(local_stats.hermitian_residual, difference->second.norm(2.0));
        }
        else if (partner_difference != differences.end())
        {
            local_stats.hermitian_residual =
                std::max(local_stats.hermitian_residual, partner_difference->second.norm(2.0));
        }
    }
    return EwaldVqDetail::reduce_tail_stats(local_stats);
}

// The exchange term is evaluated with real and with complex coefficients.

template std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<double>>>
Ewald_Vq<double>::cal_realspace_difference(const UnitCell &ucell,
    const std::vector<int> &list_A0,
    const std::vector<std::pair<int, std::array<int, 3>>> &list_A1,
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<double>>> &Vs_in,
    const bool truncate_analytic_tail);
template EwaldVqDetail::TailStats Ewald_Vq<double>::cal_short_range_tail_stats(const UnitCell &ucell,
    const std::vector<EwaldVqDetail::TailKey> &local_keys,
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<double>>> &Vs_bare,
    const std::size_t local_production_blocks,
    const double local_reference_norm);

template std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<std::complex<double>>>>
Ewald_Vq<std::complex<double>>::cal_realspace_difference(const UnitCell &ucell,
    const std::vector<int> &list_A0,
    const std::vector<std::pair<int, std::array<int, 3>>> &list_A1,
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<std::complex<double>>>> &Vs_in,
    const bool truncate_analytic_tail);
template EwaldVqDetail::TailStats Ewald_Vq<std::complex<double>>::cal_short_range_tail_stats(const UnitCell &ucell,
    const std::vector<EwaldVqDetail::TailKey> &local_keys,
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<std::complex<double>>>> &Vs_bare,
    const std::size_t local_production_blocks,
    const double local_reference_norm);
