#ifndef EXX_SPIN_PAIR_H
#define EXX_SPIN_PAIR_H

#include <cmath>
#include <complex>
#include <type_traits>
#include <RI/global/Array_Operator.hpp>
#include <RI/global/Tensor.hpp>
#include <map>

namespace ExxSpinPair
{
using Cell = std::array<int, 3>;
template <typename T>
using Blocks = std::map<int, std::map<std::pair<int, Cell>, RI::Tensor<T>>>;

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
