#ifndef ABACUS_HSOLVER_CUSOLVERMP_CONTEXT_H
#define ABACUS_HSOLVER_CUSOLVERMP_CONTEXT_H

#include <memory>
#ifdef __CUBLASMP
#include "cublasmp_context.h"
#endif

namespace hsolver
{
// All participating ranks release the SCF cache before another workflow creates a handle.
void release_cusolvermp_contexts();

#ifdef __CUBLASMP
// Borrow the driver's distributed algebra context; nullptr means call-local ownership.
CublasmpContext* cublasmp_context();
#endif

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
