#ifndef ABACUS_HSOLVER_CUSOLVERMP_CONTEXT_H
#define ABACUS_HSOLVER_CUSOLVERMP_CONTEXT_H

#include <memory>

namespace hsolver
{
// All participating ranks release the SCF cache before another workflow creates a handle.
void release_cusolvermp_contexts();

// The executable owns distributed solver resources until the driver returns.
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
