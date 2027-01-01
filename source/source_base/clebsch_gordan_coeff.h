#ifndef CLEBSCH_GORDAN_H
#define CLEBSCH_GORDAN_H

#include "source_base/intarray.h"
#include "source_base/realarray.h"

namespace ModuleBase
{

class Clebsch_Gordan
{
  public:
    Clebsch_Gordan();
    ~Clebsch_Gordan();

    /// Project products of real harmonics with 0 <= l < lli onto the
    /// orthonormal YlmReal basis. ap(k,i,j) is the integral of Yk Yi Yj.
    /// lpl(i,j,0..lpx(i,j)-1) lists increasing k with |ap| > 1e-3.
    static void clebsch_gordan(const int& lli,
                               ModuleBase::realArray& ap,
                               ModuleBase::IntArray& lpx,
                               ModuleBase::IntArray& lpl);
};

} // namespace ModuleBase

#endif // CLEBSCH_GORDAN_H
