#ifndef DFPT_OVERLAP_H
#define DFPT_OVERLAP_H

#include "source_base/module_parallel/para_world.h"
#include <complex>
#include <cstddef>
#include <memory>

namespace ModulePW
{
class PW_Basis;
}

namespace ModuleDFPT
{

/// Borrow the basis communicator for distributed overlaps. A null pointer
/// denotes local work (serial, a single rank or a complete analytic vector).
std::unique_ptr<Parallel::ParaWorld> pw_world(const ModulePW::PW_Basis &basis);

/// Agree on failures before entering a collective with replicated dimensions.
bool any_pw_failure(bool failed, const Parallel::ParaWorld *pw);

/// All shards supply the same ordered set of occupied or projector overlaps.
void sum_overlaps(std::complex<double> *overlaps, std::size_t count, const Parallel::ParaWorld *pw);

} // namespace ModuleDFPT

#endif // DFPT_OVERLAP_H
