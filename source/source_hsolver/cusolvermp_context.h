#ifndef ABACUS_HSOLVER_CUSOLVERMP_CONTEXT_H
#define ABACUS_HSOLVER_CUSOLVERMP_CONTEXT_H

#include <memory>

namespace module_rt
{
struct PropagationContext;
}

namespace hsolver
{
// All participating ranks release the SCF cache before another workflow creates a handle.
void release_cusolvermp_contexts();

// The driver scope owns this slot. Direct calls outside a scope use local resources.
std::shared_ptr<module_rt::PropagationContext>* propagation_context_slot();

// Driver owns this scope for cuSOLVERMp runs and releases it during hardware cleanup.
// Keep the owner outside the exception boundary that aborts MPI on rank-local failures.
class CusolvermpContextScope
{
  public:
    CusolvermpContextScope();
    ~CusolvermpContextScope();
    CusolvermpContextScope(const CusolvermpContextScope&) = delete;
    CusolvermpContextScope& operator=(const CusolvermpContextScope&) = delete;

  private:
    struct State;
    std::unique_ptr<State> state_;
};
}

#endif
