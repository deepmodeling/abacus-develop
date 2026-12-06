#ifndef ABACUS_HSOLVER_CUSOLVERMP_CONTEXT_H
#define ABACUS_HSOLVER_CUSOLVERMP_CONTEXT_H

namespace hsolver
{
// The executable owns distributed solver resources until the driver returns.
class CusolvermpContextScope
{
  public:
    CusolvermpContextScope();
    ~CusolvermpContextScope();
    CusolvermpContextScope(const CusolvermpContextScope&) = delete;
    CusolvermpContextScope& operator=(const CusolvermpContextScope&) = delete;
};
}

#endif
