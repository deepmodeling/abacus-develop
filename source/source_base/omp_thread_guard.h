#ifndef MODULEBASE_OMP_THREAD_GUARD_H
#define MODULEBASE_OMP_THREAD_GUARD_H

#ifdef _OPENMP
#include <omp.h>
#endif

namespace ModuleBase
{
// Libraries such as LibTorch and ELPA can change the calling task's OpenMP
// thread count. Keep that change local to the library call, including on
// early returns and exceptions. Construct and destroy on the same thread.
class OmpThreadGuard
{
  public:
    OmpThreadGuard()
    {
#ifdef _OPENMP
        threads_ = omp_get_max_threads();
#endif
    }

    ~OmpThreadGuard()
    {
#ifdef _OPENMP
        omp_set_num_threads(threads_);
#endif
    }

    OmpThreadGuard(const OmpThreadGuard &) = delete;
    OmpThreadGuard &operator=(const OmpThreadGuard &) = delete;

  private:
#ifdef _OPENMP
    int threads_;
#endif
};
} // namespace ModuleBase

#endif
