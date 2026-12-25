/// @file exx_spin_pair.h
/// Reconstruct the lower off-diagonal EXX block by Hermitian symmetry.
/// For nspin=4, is=0, 1, 2, 3 denote up-up, up-down, down-up and down-down, respectively.
#ifndef EXX_SPIN_PAIR_H
#define EXX_SPIN_PAIR_H

#include <array>
#include <cmath>
#include <map>
#include <type_traits>
#include <utility>
#include <RI/global/Array_Operator.hpp>
#include <RI/global/Tensor.hpp>

namespace ExxSpinPair
{
using Cell = std::array<int, 3>;
template <typename T>
using Blocks = std::map<int, std::map<std::pair<int, Cell>, RI::Tensor<T>>>;

/// Swap atoms A and B, wrap -R modulo the cell period and conjugate-transpose the orbital block.
/// H_exx[2](B,A,-R) = H_exx[1](A,B,R)^dagger.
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
} // namespace ExxSpinPair
#endif
