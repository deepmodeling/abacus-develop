#ifndef ABACUS_RIRS_BACKEND_H
#define ABACUS_RIRS_BACKEND_H
#include "static_fit.h"
#include "source_basis/module_ao/orb_read.h"

namespace rirs
{
namespace sparse
{
using Orbitals = std::vector<std::vector<std::vector<const Numerical_Orbital_Lm*>>>;

/// The fitted operator owns its backend for the whole electronic cycle.
struct FittedExchange
{
    virtual ~FittedExchange() = default;
    virtual Graph& graph() = 0;
    virtual void bind(const std::vector<int>& positions) = 0;
    virtual void exchange(double* blocks, size_t count, int spin) = 0;
    virtual void adjoint(const Geometry& geometry, const Points& points,
                         const FitParameters& params, Row& gradient) = 0;
};

std::unique_ptr<FittedExchange> fit_exchange(const std::string& device, const Geometry& geometry,
                                             const Orbitals& basis, const Points& points,
                                             const FitParameters& params, bool derivatives);
}
}
#endif
