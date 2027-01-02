#ifndef ABACUS_RIRS_BACKEND_H
#define ABACUS_RIRS_BACKEND_H
#include "static_fit.h"
#include "source_basis/module_ao/orb_read.h"

namespace rirs
{
namespace sparse
{
using NaoBySpecies = std::vector<std::vector<std::vector<const Numerical_Orbital_Lm*>>>;

/// The fitted operator owns its backend for the whole electronic cycle.
struct FittedFock
{
    virtual ~FittedFock() = default;
    virtual AoGraph& ao_graph() = 0;
    virtual void bind_dm_offsets(const std::vector<int>& positions) = 0;
    virtual void build_fock(double* dm_k_buf, size_t count, int spin) = 0;
    virtual void fock_adjoint(const AtomGeometry& geom, const Vec3List& points,
                         const FitParams& params, RealArray& gradient) = 0;
};

std::unique_ptr<FittedFock> fit_fock(const std::string& device, const AtomGeometry& geom,
                                             const NaoBySpecies& basis, const Vec3List& points,
                                             const FitParams& params, bool derivatives);
}
}
#endif
