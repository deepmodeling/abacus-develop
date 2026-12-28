#ifndef MODULE_IO_DMR_MESH_H
#define MODULE_IO_DMR_MESH_H

#include "source_cell/klist.h"

#include <array>
#include <cmath>

namespace ModuleIO
{
// Effective shift in units of one mesh spacing. In particular, an even
// Monkhorst-Pack mesh can be shifted even when the KPT offsets are zero.
struct DmrMesh
{
    std::array<int, 3> period;
    std::array<double, 3> shift;
    int nspin;

    bool gamma_centered() const
    {
        for (int i = 0; i < 3; ++i)
        {
            if (period[i] <= 0 || shift[i] != 0.0)
            {
                return false;
            }
        }
        return true;
    }
};

inline DmrMesh dmr_mesh(const K_Vectors& kv, const int nspin)
{
    DmrMesh mesh = {};
    mesh.nspin = nspin;
    if (kv.is_uniform_mp() && !kv.kvec_d.empty())
    {
        // Any representative has the same fractional part after multiplying by N.
        const ModuleBase::Vector3<double>& k = kv.kvec_d.front();
        const double coord[3] = {k.x, k.y, k.z};
        for (int i = 0; i < 3; ++i)
        {
            mesh.period[i] = kv.nmp[i];
            const double offset = std::remainder(coord[i] * kv.nmp[i], 1.0);
            mesh.shift[i] = std::abs(offset) < 1e-10 ? 0.0 : offset;
        }
    }
    return mesh;
}
} // namespace ModuleIO

#endif
