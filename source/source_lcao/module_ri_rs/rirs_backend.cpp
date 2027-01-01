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
class Fit final : public FittedExchange
{
    std::unique_ptr<SparseGrid<Device>> grid;
    std::unique_ptr<AtomicGrid<Device>> quadrature;

  public:
    Fit(const Geometry& geometry, const Orbitals& basis, const Points& points,
        const FitParameters& params, bool derivatives)
    {
        std::unique_ptr<AtomicGrid<Device>>* retained = derivatives ? &quadrature : nullptr;
        grid = static_fit<Device>(geometry,basis,points,params,retained);
    }

    Graph& graph() override { return grid->graph; }
    void bind(const std::vector<int>& positions) override { grid->bind(positions); }
    void exchange(double* blocks, size_t count, int spin) override
    {
        grid->exchange(blocks,blocks,count,spin);
    }
    void adjoint(const Geometry& geometry, const Points& points,
                 const FitParameters& params, Row& gradient) override
    {
        static_adjoint(geometry,points,*grid,*quadrature,params,gradient);
    }
};
}

std::unique_ptr<FittedExchange> fit_exchange(const std::string& device, const Geometry& geometry,
                                             const Orbitals& basis, const Points& points,
                                             const FitParameters& params, bool derivatives)
{
    using Operator = std::unique_ptr<FittedExchange>;
    if (device == "cpu") return Operator(new Fit<CPU>(geometry,basis,points,params,derivatives));
#ifdef __CUDA
    if (device == "gpu") return Operator(new Fit<Cuda>(geometry,basis,points,params,derivatives));
#endif
    throw std::invalid_argument("Unsupported RI-RS device "+device);
}
}
}
