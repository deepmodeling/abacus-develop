#ifndef DFTU_NAO_LINEAR_MIXER_H
#define DFTU_NAO_LINEAR_MIXER_H

#include <vector>

class OccupationMatrix;

namespace DFTU_LCAO {

/// Temporary stateless linear occupation mixing for LCAO onsite DFT+U only.
/// TODO: Replace this implementation once LCAO and PW occupation mixing are
/// unified using the charge mixing framework.
/// Mix the projected local buffer with the existing occupation block when
/// initialized is true; otherwise preserve the first unseeded projection.
/// Does not write occupation or own history. The caller commits the result
/// and then marks its atom/spin block initialized. File input seeds flags only.
void mix_onsite_occ_linear(const OccupationMatrix& occupation,
                           int atom,
                           int l,
                           int spin,
                           double beta,
                           bool initialized,
                           std::vector<double>& output);

} // namespace DFTU_LCAO

#endif
