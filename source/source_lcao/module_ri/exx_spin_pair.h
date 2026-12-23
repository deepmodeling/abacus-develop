/// @file exx_spin_pair.h
/// Reconstruct the lower off-diagonal EXX block when screening preserves Hermitian symmetry.
/// For nspin=4, is=0, 1, 2, 3 denote up-up, up-down, down-up and down-down, respectively.
#ifndef EXX_SPIN_PAIR_H
#define EXX_SPIN_PAIR_H

#include <cmath>
#include <complex>
#include <type_traits>
#include <RI/global/Array_Operator.hpp>
#include <RI/global/Tensor.hpp>
#include <map>
#include <limits>

namespace ExxSpinPair
{
using Cell = std::array<int, 3>;
template <typename T>
using Blocks = std::map<int, std::map<std::pair<int, Cell>, RI::Tensor<T>>>;

/// Swap atoms A and B, wrap -R modulo the cell period and conjugate-transpose the orbital block.
/// For X = D or H_exx, this gives X[2](B,A,-R) = X[1](A,B,R)^dagger.
template <typename T>
Blocks<T> adjoint(const Blocks<T>& input, const Cell& period)
{
    using namespace RI::Array_Operator;
    Blocks<T> result;
    for (const typename Blocks<T>::value_type& row : input)
    {
        for (const typename Blocks<T>::mapped_type::value_type& block : row.second)
        {
            RI::Tensor<T>& target = result[block.first.first][{row.first, (-block.first.second) % period}];
            if constexpr (std::is_arithmetic<T>::value)
            {
                target = block.second.transpose();
            }
            else
            {
                target = block.second.dagger();
            }
        }
    }
    return result;
}

/// Require identical block keys and the same screening decision for each pair of blocks:
/// max_ij |L_ij| > threshold if and only if max_ij |R_ij| > threshold.
template <typename T>
bool compatible(const Blocks<T>& left, const Blocks<T>& right, double threshold)
{
    if (left.size() != right.size()) { return false; }
    for (const typename Blocks<T>::value_type& row : left)
    {
        const typename Blocks<T>::const_iterator other = right.find(row.first);
        if (other == right.end() || row.second.size() != other->second.size()) { return false; }
        for (const typename Blocks<T>::mapped_type::value_type& block : row.second)
        {
            const typename Blocks<T>::mapped_type::const_iterator peer = other->second.find(block.first);
            if (peer == other->second.end()) { return false; }
            // LibRI filters each assembled density independently with a strict max-norm cutoff.
            const double p = std::numeric_limits<double>::max();
            if ((block.second.norm(p) > threshold) != (peer->second.norm(p) > threshold)) { return false; }
        }
    }
    return true;
}

/// Compare D[1] with the redistributed adjoint of D[2] and check that every screened
/// Coulomb block has a reverse partner. If any rank reports a mismatch, the caller
/// contracts is=2 directly on all ranks.
template <typename T, typename Distribution>
bool matching_support(const Blocks<T>& density, const Blocks<T>& reverse, const Blocks<T>& coulomb,
                      const Distribution& post, const Cell& period, double threshold)
{
    const Blocks<T> partner = post.set_tensors_map2(adjoint(reverse, period));
    // Replicated Coulomb blocks only need a presence marker after screening.
    Blocks<T> keys;
    for (const typename Blocks<T>::value_type& row : coulomb)
    {
        for (const typename Blocks<T>::mapped_type::value_type& block : row.second)
        {
            RI::Tensor<T> marker({1, 1});
            marker(0, 0) = 1;
            keys[row.first][block.first] = marker;
        }
    }
    const Blocks<T> direct = post.set_tensors_map2(keys);
    const Blocks<T> reversed = post.set_tensors_map2(adjoint(keys, period));
    return compatible(density, partner, threshold) && compatible(direct, reversed, 0.0);
}
} // namespace ExxSpinPair
#endif
