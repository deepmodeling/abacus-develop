#include "rirs_backend.h"
#include "static_adjoint.h"
#include "rirs_cpu_backend.h"
#ifdef __CUDA
#include "kernels/cuda/rirs_cuda_backend.h"
#endif

namespace rirs
{
namespace sparse
{
namespace
{
template<class Device>
class GridFock final : public FittedFock
{
    std::unique_ptr<FockGrid<Device>> fock_grid;
    std::unique_ptr<AtomQuadrature<Device>> atom_quad;

  public:
    GridFock(const AtomGeometry& geom, const NaoBySpecies& basis, const Vec3List& points,
        const FitParams& params, bool derivatives)
    {
        std::unique_ptr<AtomQuadrature<Device>>* retained = derivatives ? &atom_quad : nullptr;
        fock_grid = fit_grid<Device>(geom,basis,points,params,retained);
    }

    AoGraph& ao_graph() override { return fock_grid->ao_graph; }
    void bind_dm_offsets(const std::vector<int>& positions) override { fock_grid->bind_dm_offsets(positions); }
    void build_fock(double* dm_k_buf, size_t count, int spin) override
    {
        fock_grid->build_fock(dm_k_buf,dm_k_buf,count,spin);
    }
    void fock_adjoint(const AtomGeometry& geom, const Vec3List& points,
                 const FitParams& params, RealArray& gradient) override
    {
        grid_adjoint(geom,points,*fock_grid,*atom_quad,params,gradient);
    }
};
}

std::unique_ptr<FittedFock> fit_fock(const std::string& device, const AtomGeometry& geom,
                                             const NaoBySpecies& basis, const Vec3List& points,
                                             const FitParams& params, bool derivatives)
{
    using FockPtr = std::unique_ptr<FittedFock>;
    if (device == "cpu") return FockPtr(new GridFock<CPU>(geom,basis,points,params,derivatives));
#ifdef __CUDA
    if (device == "gpu") return FockPtr(new GridFock<Cuda>(geom,basis,points,params,derivatives));
#endif
    throw std::invalid_argument("Unsupported RI-RS device "+device);
}
}
}
