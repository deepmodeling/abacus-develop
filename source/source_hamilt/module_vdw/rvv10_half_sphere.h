#ifndef RVV10_HALF_SPHERE_H
#define RVV10_HALF_SPHERE_H

namespace ModulePW
{
class PW_Basis;
}

namespace vdw
{
namespace rvv10
{

// The half-sphere basis of pw; nullptr, on every process alike, where it does not fit and the full sphere of pw
// is used instead. Collective over the pool of pw. The basis is kept until release_rvv10_cache().
const ModulePW::PW_Basis *half_sphere(const ModulePW::PW_Basis &pw);

} // namespace rvv10
} // namespace vdw

#endif // RVV10_HALF_SPHERE_H
