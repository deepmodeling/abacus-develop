#include "rvv10_half_sphere.h"

#include "rvv10_kernel.h"
#include "source_base/matrix3.h"
#include "source_base/parallel_device.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_basis/module_pw/pw_basis_big.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

namespace vdw
{
namespace rvv10
{
namespace
{

// Every channel is the transform of a real field, so half of the G sphere carries all of
// it. The half-sphere basis below is gamma-only with the FFT grid, the cutoff and the
// real-space planes of pw and keeps x >= 0 (y >= 0 without xprime), with both G and -G on
// the plane x = 0; its transforms are real-to-complex.
struct HalfSphereKey
{
    double ggecut;
    std::array<int, 11> count;
    bool operator==(const HalfSphereKey &other) const { return ggecut == other.ggecut && count == other.count; }
};

// The density grid of a run hands out whole blocks of bz planes; a plain PW_Basis hands out
// single planes, which is PW_Basis_Big with blocks of one.
std::array<int, 3> plane_blocks(const ModulePW::PW_Basis &pw)
{
    const ModulePW::PW_Basis_Big *big = dynamic_cast<const ModulePW::PW_Basis_Big *>(&pw);
    if (big == nullptr)
    {
        return {{1, 1, 1}};
    }
    return {{big->bx, big->by, big->bz}};
}

// Everything the G vectors and the planes of the half sphere depend on except the lattice, which a cell
// relaxation changes while it keeps the G vectors of the density basis (ESolver_FP::before_scf).
HalfSphereKey half_sphere_key(const ModulePW::PW_Basis &pw, const std::array<int, 3> &block)
{
    const int xprime = pw.xprime ? 1 : 0;
    const int full_pw = pw.full_pw ? 1 : 0;
    return {pw.ggecut, {{pw.nx, pw.ny, pw.nz, pw.poolnproc, pw.poolrank, xprime, pw.distribution_type, full_pw,
                           block[0], block[1], block[2]}}};
}

double pool_sum(double value, const ModulePW::PW_Basis &pw)
{
#ifdef __MPI
    Parallel_Common::reduce_data(&value, 1, pw.pool_world);
#endif
    return value;
}

// Whether the half sphere leaves every process of the pool with plane waves: pw must
// distribute sticks (not whole planes), and the pool must hold at least two kept sticks
// per process.
bool half_sphere_fits(const ModulePW::PW_Basis &pw)
{
    if (pw.full_pw || pw.distribution_type != 1)
    {
        return false;
    }
    double kept = 0.0;
    for (int is = 0; is < pw.nst; ++is)
    {
        int ix = pw.is2fftixy[is] / pw.fftny;
        int iy = pw.is2fftixy[is] % pw.fftny;
        ix -= (ix >= pw.nx / 2 + 1) ? pw.nx : 0;
        iy -= (iy >= pw.ny / 2 + 1) ? pw.ny : 0;
        kept += ((pw.xprime ? ix : iy) >= 0) ? 1.0 : 0.0;
    }
    return pool_sum(kept, pw) >= 2.0 * pw.poolnproc;
}

// Whether half holds exactly the G vectors of pw with x >= 0 (y >= 0 without xprime). half was set up for the
// lattice of pw and holds every vector of that side within its cutoff, so those of pw are the same ones if all of
// them are within the cutoff and there are as many. They differ when pw was set up for an earlier cell.
bool holds_g_vectors(const ModulePW::PW_Basis &half, const ModulePW::PW_Basis &pw)
{
    double kept = 0.0;
    double outside = 0.0;
    for (int ig = 0; ig < pw.npw; ++ig)
    {
        const double side = pw.xprime ? pw.gdirect[ig].x : pw.gdirect[ig].y;
        if (side < -0.5)
        {
            continue;
        }
        kept += 1.0;
        outside += (pw.gg[ig] > half.ggecut) ? 1.0 : 0.0;
    }
    const double kept_in_pool = pool_sum(kept, pw);
    const double outside_in_pool = pool_sum(outside, pw);
    return outside_in_pool == 0.0 && kept_in_pool == static_cast<double>(half.npwtot);
}

// Sets up half for pw; true if it has the real-space planes of pw on every process and the G vectors of pw.
bool build_half_sphere(const ModulePW::PW_Basis &pw, const std::array<int, 3> &block, ModulePW::PW_Basis_Big &half)
{
    half.setbxyz(block[0], block[1], block[2]);
#ifdef __MPI
    half.initmpi(pw.poolnproc, pw.poolrank, pw.pool_world);
#endif
    half.initgrids(pw.lat0, pw.latvec, pw.nx, pw.ny, pw.nz);
    half.initparameters(true, pw.ggecut * pw.tpiba2, 1, pw.xprime);
    // PW_Basis_Sup hides the plain setuptransform() of PW_Basis; the plain one is meant here.
    ModulePW::PW_Basis &plain = half;
    plain.setuptransform();
    half.collect_local_pw();
    const bool same_planes =
        half.nrxx == pw.nrxx && half.nplane == pw.nplane && half.startz_current == pw.startz_current;
    const double differs = same_planes ? 0.0 : 1.0;
    const double differs_in_pool = pool_sum(differs, pw);
    const bool same_g_vectors = holds_g_vectors(half, pw);
    return differs_in_pool == 0.0 && same_g_vectors;
}

// The half sphere of the last density basis and the state it was set up for. It is created with new and freed
// by release_rvv10_cache() at the end of a run: as a static object it would be destroyed after main() has
// called fftw_cleanup_threads(), and its FFTW plans with it.
struct HalfSphereCache
{
    ModulePW::PW_Basis_Big half{"cpu", "double"};
    HalfSphereKey key;
    std::vector<int> ig2isz;    // G vectors of the density basis on this process, as PW_Basis::ig2isz
    std::vector<int> is2fftixy; // and their sticks, as PW_Basis::is2fftixy
    double lat0 = 0.0;
    ModuleBase::Matrix3 latvec;
#ifdef __MPI
    MPI_Comm comm = MPI_COMM_NULL;
#endif
    bool usable = false;
};

HalfSphereCache *&half_sphere_cache()
{
    static HalfSphereCache *cache = nullptr;
    return cache;
}

// Whether pw has, on this process, the G vectors that the cache was set up for, in the same order.
bool same_source(const HalfSphereCache &cache, const ModulePW::PW_Basis &pw)
{
    return cache.ig2isz.size() == static_cast<std::size_t>(pw.npw) &&
           cache.is2fftixy.size() == static_cast<std::size_t>(pw.nst) &&
           std::equal(cache.ig2isz.begin(), cache.ig2isz.end(), pw.ig2isz) &&
           std::equal(cache.is2fftixy.begin(), cache.is2fftixy.end(), pw.is2fftixy);
}
} // namespace

const ModulePW::PW_Basis *half_sphere(const ModulePW::PW_Basis &pw)
{
    const std::array<int, 3> block = plane_blocks(pw);
    const HalfSphereKey key = half_sphere_key(pw, block);
    HalfSphereCache *&cache = half_sphere_cache();
    bool same_grid = cache != nullptr && cache->key == key && same_source(*cache, pw);
#ifdef __MPI
    same_grid = same_grid && cache->comm == pw.pool_world;
#endif
    const bool same_lattice = same_grid && cache->lat0 == pw.lat0 && cache->latvec == pw.latvec;
    const double local_rebuild = same_grid ? 0.0 : 1.0;
    const double local_new_lattice = same_lattice ? 0.0 : 1.0;
    const double rebuild = pool_sum(local_rebuild, pw);
    const double new_lattice = pool_sum(local_new_lattice, pw);
    if (rebuild > 0.0)
    {
        delete cache;
        cache = new HalfSphereCache;
        cache->key = key;
        cache->ig2isz.assign(pw.ig2isz, pw.ig2isz + pw.npw);
        cache->is2fftixy.assign(pw.is2fftixy, pw.is2fftixy + pw.nst);
#ifdef __MPI
        cache->comm = pw.pool_world;
#endif
        cache->usable = half_sphere_fits(pw) && build_half_sphere(pw, block, cache->half);
    }
    else if (new_lattice > 0.0 && cache->usable)
    {
        // as ESolver_FP::before_scf updates the density basis: new lattice, same G vectors
        ModulePW::PW_Basis &half = cache->half;
        half.initgrids(pw.lat0, pw.latvec, pw.nx, pw.ny, pw.nz);
        half.collect_local_pw();
    }
    cache->lat0 = pw.lat0;
    cache->latvec = pw.latvec;
    return cache->usable ? &cache->half : nullptr;
}
} // namespace rvv10

void release_rvv10_cache()
{
    rvv10::HalfSphereCache *&cache = rvv10::half_sphere_cache();
    delete cache;
    cache = nullptr;
}
} // namespace vdw
