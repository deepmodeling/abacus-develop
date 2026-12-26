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

// Members of Ewald_Vq that replace bare blocks beyond both ranges by their
// analytic multipole limit.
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
template <typename Tresult>
std::map<int, std::map<std::pair<int, std::array<int, 3>>, Tresult>> Ewald_Vq<Tdata>::project_Vs_dVs_gauss(
    const UnitCell &ucell,
    const std::vector<TA> &list_A0,
    const std::vector<TAC> &list_A1,
    std::map<TA, std::map<TAC, Tresult>> &Vs_dVs_gauss_in)
{
    using Tin_convert = typename LRI_CV_Tools::TinType<Tresult>::type;
    std::map<TA, std::map<TAC, Tresult>> pVs_dVs_gauss;
#pragma omp parallel for collapse(2) schedule(dynamic)
    for (size_t i0 = 0; i0 < list_A0.size(); ++i0)
    {
        for (size_t i1 = 0; i1 < list_A1.size(); ++i1)
        {
            const TA iat0 = list_A0[i0];
            const int it0 = ucell.iat2it[iat0];
            const int ia0 = ucell.iat2ia[iat0];
            const TA iat1 = list_A1[i1].first;
            const int it1 = ucell.iat2it[iat1];
            const int ia1 = ucell.iat2ia[iat1];
            const TC &cell1 = list_A1[i1].second;

            const ModuleBase::Vector3<double> tau0 = ucell.atoms[it0].tau[ia0];
            const ModuleBase::Vector3<double> tau1 = ucell.atoms[it1].tau[ia1];

            const double Rcut = std::min(this->cal_V_Rcut(it0, it1), this->cal_V_Rcut(it1, it0));
            const Abfs::Vector3_Order<double> R_delta =
                -tau0 + tau1 + (RI_Util::array3_to_Vector3(cell1) * ucell.latvec);
            if (R_delta.norm() * ucell.lat0 < Rcut)
            {
                const size_t size0 = this->index_abfs[it0].count_size;
                const size_t size1 = this->index_abfs[it1].count_size;
                Tresult data;
                LRI_CV_Tools::init_elem(data, size0, size1);

                // pA * pB * V(R)_gauss
                for (int l0 = 0; l0 != this->g_abfs_ccp.at(it0).size(); ++l0)
                {
                    for (int l1 = 0; l1 != this->g_abfs.at(it1).size(); ++l1)
                    {
                        for (size_t n0 = 0; n0 != this->g_abfs_ccp.at(it0).at(l0).size(); ++n0)
                        {
                            const double pA = this->multipole.at(it0).at(l0).at(n0);
                            for (size_t n1 = 0; n1 != this->g_abfs.at(it1).at(l1).size(); ++n1)
                            {
                                const double pB = this->multipole.at(it1).at(l1).at(n1);
                                Tin_convert pp = RI::Global_Func::convert<Tin_convert>(pA * pB);
                                for (size_t m0 = 0; m0 != 2 * l0 + 1; ++m0)
                                {
                                    for (size_t m1 = 0; m1 != 2 * l1 + 1; ++m1)
                                    {
                                        const size_t index0 = this->index_abfs.at(it0).at(l0).at(n0).at(m0);
                                        const size_t index1 = this->index_abfs.at(it1).at(l1).at(n1).at(m1);

                                        LRI_CV_Tools::add_elem(data, index0, index1,
                                            Vs_dVs_gauss_in.at(list_A0[i0]).at(list_A1[i1]), index0, index1, pp);
                                    }
                                }
                            }
                        }
                    }
                }
#pragma omp critical(Ewald_Vq_set_Vs_dVs_minus_gauss)
                pVs_dVs_gauss[list_A0[i0]][list_A1[i1]] = data;
            }
        }
    }
    return pVs_dVs_gauss;
}

template <typename Tdata>
std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>>
Ewald_Vq<Tdata>::cal_analytic_multipole_Vs(const UnitCell &ucell, const std::vector<EwaldVqDetail::TailKey> &keys)
{
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> multipole_blocks;
    if (keys.empty())
    {
        return multipole_blocks;
    }
    if (std::abs(this->bare_multipole_scale) <= std::numeric_limits<double>::epsilon())
    {
        ModuleBase::WARNING_QUIT("Ewald_Vq",
            "The Fock mixing parameter of the Ewald settings is needed by the analytic "
            "multipole blocks of the Ewald sums, but could not be read.");
    }
    if (this->p_info_ri == nullptr)
    {
        throw std::invalid_argument("Ewald_Vq::init must receive the settings of the exchange term "
                                    "before analytic multipole blocks are evaluated.");
    }
    // Moment_abfs keeps a reference to its argument, so a copy is passed.
    Exx_Info_RI local_info = *this->p_info_ri;
    Moment_abfs<Tdata> moment_abfs(local_info);
    moment_abfs.cal_multipole(this->abfs);
    const std::vector<double> zero_cutoff(this->abfs.size(), 0.0);
    const std::map<int, std::vector<std::pair<int, EwaldVqDetail::TailCell>>> grouped =
        EwaldVqDetail::group_tail_keys_by_atom(keys);
    for (std::map<int, std::vector<std::pair<int, EwaldVqDetail::TailCell>>>::const_iterator grouped_it =
             grouped.begin();
         grouped_it != grouped.end(); ++grouped_it)
    {
        std::vector<TAC> nonzero_keys;
        const int iat0 = grouped_it->first;
        const int it0 = ucell.iat2it[iat0];
        const int ia0 = ucell.iat2ia[iat0];
        const ModuleBase::Vector3<double> tau0 = ucell.atoms[it0].tau[ia0];
        for (const TAC &jr : grouped_it->second)
        {
            const int it1 = ucell.iat2it[jr.first];
            const int ia1 = ucell.iat2ia[jr.first];
            const ModuleBase::Vector3<double> tau1 = ucell.atoms[it1].tau[ia1];
            const Abfs::Vector3_Order<double> delta =
                -tau0 + tau1 + (RI_Util::array3_to_Vector3(jr.second) * ucell.latvec);
            if (delta.norm() * ucell.lat0 > 1e-12)
            {
                nonzero_keys.push_back(jr);
            }
        }
        if (nonzero_keys.empty())
        {
            continue;
        }
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> part;
        moment_abfs.cal_VR(ucell, this->abfs,
            std::make_pair(std::vector<TA>{iat0}, std::vector<std::vector<TAC>>{nonzero_keys}), zero_cutoff, 0.0,
            this->cv, part,
            false, // apply_cutoff
            false, // write_vws
            true,  // allow_insert
            this->bare_multipole_scale,
            true); // ignore_upper_coulomb_cutoff
        for (typename std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>::const_iterator part_it = part.begin();
             part_it != part.end(); ++part_it)
        {
            multipole_blocks[part_it->first].insert(part_it->second.begin(), part_it->second.end());
        }
    }
    return multipole_blocks;
}

template <typename Tdata>
std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<Tdata>>>
Ewald_Vq<Tdata>::set_Vs_minus_gauss_common_candidates(const UnitCell &ucell,
    const std::vector<TA> &list_A0,
    const std::vector<TAC> &list_A1,
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> &Vs_in,
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> &Vs_gauss_in)
{
    const std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> projected_gaussian =
        this->project_Vs_dVs_gauss(ucell, list_A0, list_A1, Vs_gauss_in);

    std::vector<EwaldVqDetail::TailKey> multipole_keys;
    bool local_complete = true;
    EwaldVqDetail::TailKey first_incomplete_key{};
    double first_incomplete_distance = 0.0;
    double first_incomplete_bare_support = 0.0;
    double first_incomplete_gaussian_support = 0.0;
    bool first_incomplete_has_bare = false;
    bool first_incomplete_has_gaussian = false;
    for (const TA iat0 : list_A0)
    {
        const int it0 = ucell.iat2it[iat0];
        const int ia0 = ucell.iat2ia[iat0];
        const ModuleBase::Vector3<double> tau0 = ucell.atoms[it0].tau[ia0];
        for (const TAC &jr : list_A1)
        {
            const EwaldVqDetail::TailKey key{iat0, jr.first, jr.second};
            const int it1 = ucell.iat2it[jr.first];
            const int ia1 = ucell.iat2ia[jr.first];
            const ModuleBase::Vector3<double> tau1 = ucell.atoms[it1].tau[ia1];
            const Abfs::Vector3_Order<double> delta =
                -tau0 + tau1 + (RI_Util::array3_to_Vector3(jr.second) * ucell.latvec);
            const double distance = delta.norm() * ucell.lat0;
            const double bare_support = this->abfs_rcut[it0] + this->abfs_rcut[it1];
            const double gaussian_support = this->g_abfs_rcut[it0] + this->g_abfs_rcut[it1];
            const EwaldVqDetail::TailBlockPlan plan = EwaldVqDetail::plan_tail_block(find_tensor(Vs_in, key) != nullptr,
                find_tensor(projected_gaussian, key) != nullptr, distance, bare_support, gaussian_support);
            if (plan.coverage == EwaldVqDetail::TailBlockCoverage::Incomplete)
            {
                if (local_complete)
                {
                    first_incomplete_key = key;
                    first_incomplete_distance = distance;
                    first_incomplete_bare_support = bare_support;
                    first_incomplete_gaussian_support = gaussian_support;
                    first_incomplete_has_bare = find_tensor(Vs_in, key) != nullptr;
                    first_incomplete_has_gaussian = find_tensor(projected_gaussian, key) != nullptr;
                }
                local_complete = false;
            }
            else if (plan.use_bare_multipole || plan.use_gaussian_multipole)
            {
                multipole_keys.push_back(key);
            }
        }
    }
    int complete = local_complete ? 1 : 0;
    EwaldVqDetail::reduce_min_over_ranks(complete);
    if (complete == 0)
    {
        if (!local_complete)
        {
            const int mpi_rank = EwaldVqDetail::comm_rank();
            std::cerr << "Ewald candidate coverage failure on rank " << mpi_rank
                      << ": I,J,R=" << first_incomplete_key.atom_i << ' ' << first_incomplete_key.atom_j << ' '
                      << first_incomplete_key.cell[0] << ' ' << first_incomplete_key.cell[1] << ' '
                      << first_incomplete_key.cell[2] << ", distance=" << first_incomplete_distance
                      << ", bare_support=" << first_incomplete_bare_support
                      << ", Gaussian_support=" << first_incomplete_gaussian_support
                      << ", has_bare=" << (first_incomplete_has_bare ? "true" : "false")
                      << ", has_Gaussian=" << (first_incomplete_has_gaussian ? "true" : "false") << std::endl;
        }
        ModuleBase::WARNING_QUIT("Ewald_Vq", "A block of the Ewald sums is missing inside its compact support.");
    }
    const std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> multipole_blocks =
        this->cal_analytic_multipole_Vs(ucell, multipole_keys);
    std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> difference;
    for (const TA iat0 : list_A0)
    {
        const int it0 = ucell.iat2it[iat0];
        const int ia0 = ucell.iat2ia[iat0];
        const ModuleBase::Vector3<double> tau0 = ucell.atoms[it0].tau[ia0];
        for (const TAC &jr : list_A1)
        {
            const EwaldVqDetail::TailKey key{iat0, jr.first, jr.second};
            const int it1 = ucell.iat2it[jr.first];
            const int ia1 = ucell.iat2ia[jr.first];
            const ModuleBase::Vector3<double> tau1 = ucell.atoms[it1].tau[ia1];
            const Abfs::Vector3_Order<double> delta =
                -tau0 + tau1 + (RI_Util::array3_to_Vector3(jr.second) * ucell.latvec);
            const double distance = delta.norm() * ucell.lat0;
            const double bare_support = this->abfs_rcut[it0] + this->abfs_rcut[it1];
            const double gaussian_support = this->g_abfs_rcut[it0] + this->g_abfs_rcut[it1];
            const RI::Tensor<Tdata> *bare = find_tensor(Vs_in, key);
            const RI::Tensor<Tdata> *gaussian = find_tensor(projected_gaussian, key);
            const EwaldVqDetail::TailBlockPlan plan = EwaldVqDetail::plan_tail_block(
                bare != nullptr, gaussian != nullptr, distance, bare_support, gaussian_support);
            if (plan.coverage == EwaldVqDetail::TailBlockCoverage::AnalyticCancellation)
            {
                continue;
            }
            const RI::Tensor<Tdata> *analytic = find_tensor(multipole_blocks, key);
            if (plan.use_bare_multipole)
            {
                bare = analytic;
            }
            if (plan.use_gaussian_multipole)
            {
                gaussian = analytic;
            }
            if (bare == nullptr || gaussian == nullptr)
            {
                ModuleBase::WARNING_QUIT(
                    "Ewald_Vq", "An analytic multipole block of the Ewald sums could not be evaluated.");
            }
            difference[iat0][jr] = *bare - *gaussian;
        }
    }
    return difference;
}

// The exchange term is evaluated with real and with complex coefficients.

template std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<double>>>
Ewald_Vq<double>::project_Vs_dVs_gauss(
    const UnitCell& ucell,
    const std::vector<int>& list_A0,
    const std::vector<std::pair<int, std::array<int, 3>>>& list_A1,
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<double>>>& Vs_dVs_gauss_in);
template std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<double>>>
Ewald_Vq<double>::set_Vs_minus_gauss_common_candidates(const UnitCell &ucell,
    const std::vector<int> &list_A0,
    const std::vector<std::pair<int, std::array<int, 3>>> &list_A1,
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<double>>> &Vs_in,
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<double>>> &Vs_gauss_in);

template std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<std::complex<double>>>>
Ewald_Vq<std::complex<double>>::project_Vs_dVs_gauss(
    const UnitCell& ucell,
    const std::vector<int>& list_A0,
    const std::vector<std::pair<int, std::array<int, 3>>>& list_A1,
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<std::complex<double>>>>& Vs_dVs_gauss_in);
template std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<std::complex<double>>>>
Ewald_Vq<std::complex<double>>::set_Vs_minus_gauss_common_candidates(const UnitCell &ucell,
    const std::vector<int> &list_A0,
    const std::vector<std::pair<int, std::array<int, 3>>> &list_A1,
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<std::complex<double>>>> &Vs_in,
    std::map<int, std::map<std::pair<int, std::array<int, 3>>, RI::Tensor<std::complex<double>>>> &Vs_gauss_in);
