#ifndef EXX_LRI_EWALD_RANGE_HPP
#define EXX_LRI_EWALD_RANGE_HPP

// Real-space range of the Ewald sums in the exchange term.
// The bare Coulomb blocks and the Gaussian blocks are subtracted in real
// space before the Fourier transform. The range of the real-space sum is
// chosen here: the requested range is checked against the shells that lie
// outside of it, and in the adaptive modes it is enlarged until the blocks
// in those shells are small enough (select_ewald_realspace_range).

#include "ewald_mpi_utils.h"
#include "ewald_tail_utils.h"
#include "exx_abfs_ctor_orbs.h"
#include "lri_cv.h"
#include "source_base/element_basis_index.h"


#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace ExxLriDetail
{
template<typename Tdata>
inline std::vector<std::pair<int, std::array<int, 3>>> filter_ewald_exact_near_pairs_for_atom(
    const UnitCell& ucell,
    const int iat0,
    const std::vector<std::pair<int, std::array<int, 3>>>& list_A1_full,
    const std::vector<double>& abfs_cutoff)
{
    std::vector<std::pair<int, std::array<int, 3>>> list_A1_near;
    const int it0 = ucell.iat2it[iat0];
    const int ia0 = ucell.iat2ia[iat0];
    const ModuleBase::Vector3<double> tau0 = ucell.atoms[it0].tau[ia0];

    for (const std::pair<int, std::array<int, 3>>& jr: list_A1_full)
    {
        const int iat1 = jr.first;
        const int it1 = ucell.iat2it[iat1];
        const int ia1 = ucell.iat2ia[iat1];
        const ModuleBase::Vector3<double> tau1 = ucell.atoms[it1].tau[ia1];
        const Abfs::Vector3_Order<double> delta_R = -tau0 + tau1 + (RI_Util::array3_to_Vector3(jr.second) * ucell.latvec);
        const double exact_near_rcut = abfs_cutoff[it0] + abfs_cutoff[it1];
        if (delta_R.norm() * ucell.lat0 < exact_near_rcut)
        {
            list_A1_near.push_back(jr);
        }
    }
    return list_A1_near;
}

/// Bare Coulomb blocks of the given keys. Only pairs inside the range of the
/// bare auxiliary products are evaluated; the other blocks vanish.
template<typename Tdata>
inline std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>>
build_explicit_ewald_bare_coulomb(
    const UnitCell& ucell,
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& abfs,
    const std::vector<EwaldVqDetail::TailKey>& keys,
    LRI_CV<Tdata>& cv)
{
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>> result;
    const std::vector<double> abfs_cutoff = Exx_Abfs::Construct_Orbs::get_Rcut(abfs);
    const std::map<int, std::vector<std::pair<int, EwaldVqDetail::TailCell>>> grouped = EwaldVqDetail::group_tail_keys_by_atom(keys);
    for (const std::pair<const int, std::vector<std::pair<int, EwaldVqDetail::TailCell>>>& grouped_it : grouped)
    {
        const int iat0 = grouped_it.first;
        const std::vector<std::pair<int, std::array<int, 3>>> list_A1 = filter_ewald_exact_near_pairs_for_atom<Tdata>(
            ucell,
            iat0,
            grouped_it.second,
            abfs_cutoff);
        if (list_A1.empty()) continue;
        const std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>> part = cv.cal_Vs(ucell,
                                    std::vector<int>{iat0},
                                    list_A1,
                                    {{"writable_Vws", false}});
        for (const std::pair<const int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>>& part_it : part)
        {
            result[part_it.first].insert(part_it.second.begin(), part_it.second.end());
        }
    }
    return result;
}

inline void print_ewald_tail_report(const Exx_Info_RI& info,
                                    const EwaldVqDetail::TailMode mode,
                                    const std::array<int, 3>& production_period,
                                    const std::array<int, 3>& probe_period,
                                    const EwaldVqDetail::TailStats& stats,
                                    const EwaldVqDetail::TailDecision decision)
{
    const std::ios::fmtflags saved_flags = std::cout.flags();
    const std::streamsize saved_precision = std::cout.precision();
    std::cout << std::scientific << std::setprecision(12)
              << "Ewald short-range tail:\n"
              << "  mode: " << EwaldVqDetail::tail_mode_name(mode) << '\n'
              << "  lambda: " << info.ewald_lambda << '\n'
              << "  exx_ccp_rmesh_times: " << info.ccp_rmesh_times << '\n'
              << "  production period: " << production_period[0] << ' ' << production_period[1] << ' '
              << production_period[2] << '\n'
              << "  probe period: " << probe_period[0] << ' ' << probe_period[1] << ' ' << probe_period[2] << '\n'
              << "  production blocks: " << stats.production_blocks << '\n'
              << "  shell blocks: " << stats.shell_blocks << '\n'
              << "  max |Vbare-Vgauss|_F: " << stats.max_norm << '\n'
              << "  sum |Vbare-Vgauss|_F: " << stats.sum_norm << '\n'
              << "  relative max: " << EwaldVqDetail::relative_tail_max(stats) << '\n'
              << "  relative sum: " << EwaldVqDetail::relative_tail_sum(stats) << '\n'
              << "  max Hermitian residual: " << stats.hermitian_residual << '\n'
              << "  worst I,J,R: " << stats.worst_key.atom_i << ' ' << stats.worst_key.atom_j << ' '
              << stats.worst_key.cell[0] << ' ' << stats.worst_key.cell[1] << ' '
              << stats.worst_key.cell[2] << '\n'
              << "  worst distance/bare/Gaussian: " << stats.worst_distance << ' '
              << stats.worst_bare_norm << ' ' << stats.worst_gaussian_norm << '\n'
              << "  coverage complete: " << (stats.coverage_complete ? "true" : "false") << '\n'
              << "  decision: " << EwaldVqDetail::tail_decision_name(decision) << std::endl;
    std::cout.flags(saved_flags);
    std::cout.precision(saved_precision);
}

/// Options of the Ewald sums that belong to the exchange term. In the
/// adaptive modes the exact radial mesh of the auxiliary basis is enlarged so
/// that the bare and the Gaussian pair ranges coincide.
template<typename T>
inline typename Ewald_Vq<T>::Ewald_Options make_ewald_options(
    const Exx_Info_RI& info,
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& lcaos,
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& abfs)
{
    typename Ewald_Vq<T>::Ewald_Options options;
    options.lambda = info.ewald_lambda;
    options.tail_check = EwaldVqDetail::tail_settings().mode;
    options.exx_info_ri = &info;
    if (EwaldVqDetail::uses_adaptive_realspace_range(EwaldVqDetail::parse_tail_mode(options.tail_check)))
    {
        options.exact_ccp_rmesh_times = EwaldVqDetail::adaptive_exact_rmesh_times(
            info.ccp_rmesh_times,
            Exx_Abfs::Construct_Orbs::get_Rcut(lcaos),
            Exx_Abfs::Construct_Orbs::get_Rcut(abfs));
    }
    return options;
}

/// Reports the size of the bare-minus-Gaussian difference in the shells
/// outside the real-space range of the Ewald sums. period and list_As_Vs
/// define the range and the distribution of the real-space blocks, and
/// bare_coulomb holds the bare Coulomb blocks computed with them. The range
/// is not changed. The program stops when the check cannot be completed.
template<typename Tdata>
inline void check_ewald_realspace_tail(
    const Exx_Info_RI& info,
    const UnitCell& ucell,
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& abfs,
    const std::vector<int>& atoms,
    const std::array<int, 3>& period,
    const std::pair<std::vector<int>, std::vector<std::vector<std::pair<int, std::array<int, 3>>>>>& list_As_Vs,
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>>& bare_coulomb,
    LRI_CV<Tdata>& cv,
    Ewald_Vq<Tdata>& evq)
{
    const EwaldVqDetail::TailSettings& settings = EwaldVqDetail::tail_settings();
    const EwaldVqDetail::TailMode tail_mode = EwaldVqDetail::parse_tail_mode(settings.mode);
    if (tail_mode == EwaldVqDetail::TailMode::Off)
    {
        return;
    }
    const std::array<bool, 3> periodic{true, true, true};
    const int mpi_rank = EwaldVqDetail::comm_rank();
    const int mpi_size = EwaldVqDetail::comm_size();

    const std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>> production_difference
        = evq.cal_realspace_difference(ucell,
                                       list_As_Vs.first,
                                       list_As_Vs.second[0],
                                       bare_coulomb,
                                       false);
    std::size_t local_production_blocks = 0;
    double local_reference_norm = 0.0;
    for (const std::pair<const int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>>& blocks_i : production_difference)
    {
        local_production_blocks += blocks_i.second.size();
        for (const std::pair<const std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>& block : blocks_i.second)
        {
            local_reference_norm = std::max(local_reference_norm, block.second.norm(2.0));
        }
    }

    const EwaldVqDetail::TailCell probe_period
        = EwaldVqDetail::expand_odd_period(period, periodic, settings.guard_cells);
    const std::vector<EwaldVqDetail::TailKey> local_shell_keys = EwaldVqDetail::distribute_tail_shell_keys(
        atoms,
        period,
        probe_period,
        mpi_rank,
        mpi_size);
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>> shell_bare
        = build_explicit_ewald_bare_coulomb<Tdata>(ucell, abfs, local_shell_keys, cv);
    const EwaldVqDetail::TailStats stats = evq.cal_short_range_tail_stats(ucell,
                                                                           local_shell_keys,
                                                                           shell_bare,
                                                                           local_production_blocks,
                                                                           local_reference_norm);
    // The range is not enlarged, so the number of enlargements is zero.
    const EwaldVqDetail::TailDecision decision = EwaldVqDetail::decide_tail(stats,
                                                                            settings.tolerances,
                                                                            tail_mode,
                                                                            0,
                                                                            settings.max_expansions);
    if (mpi_rank == 0)
    {
        print_ewald_tail_report(info, tail_mode, period, probe_period, stats, decision);
    }
    if (decision == EwaldVqDetail::TailDecision::Fail)
    {
        throw std::runtime_error("The check of the real-space range of the Ewald sums cannot be completed: "
                                 "some bare or Gaussian blocks are missing inside their range");
    }
}
} // namespace ExxLriDetail

#endif
