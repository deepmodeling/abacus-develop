#include "ylm_real.h"
#include "source_base/module_math/module_ylm/ylm_recurrence.h"
#include "src_spillage/common.h"

#include <cmath>
#include <vector>

void Ylm_Real(
    const int lmax2,
    const int ng,
    const Vector3<double> *g,
    matrix &ylm)
{
    if (ng < 1 || lmax2 < 1)
    {
        cout << "\n YLM_REAL: ng < 1 or lmax2 < 1";
        QUIT();
        return;
    }

    const int dim = static_cast<int>(std::sqrt(lmax2));
    if (dim * dim != lmax2)
    {
        WARNING_QUIT("YLM_REAL", "Expected a square number of channels.");
    }
    const int lmax = dim - 1;
    const ModuleBase::harmonics::Factors<double> *table =
        lmax > ModuleBase::harmonics::low_lmax ? ModuleBase::harmonics::host_factors<double>(lmax) : nullptr;
    for (int ig = 0; ig < ng; ++ig)
    {
        double q[3] = {};
        if (lmax > 0)
        {
            q[0] = g[ig].x;
            q[1] = g[ig].y;
            q[2] = g[ig].z;
        }
        ModuleBase::harmonics::batch_point(lmax, q, table, ylm.nc, ylm.c + ig);
    }
}
