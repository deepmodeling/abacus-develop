#ifndef DFPT_EXIT_CODES_H
#define DFPT_EXIT_CODES_H

namespace ModuleDFPT
{

/// Exit codes for DFPT response failures, passed as the `ret` value of
/// ModuleBase::WARNING_QUIT. The code is the shared contract consumed by
/// the process exit status, the quit banner (EXIT CODE line) and the
/// generic expected-failure driver; message text is human diagnostics
/// only. Programming-contract violations (internal invariants, session
/// wiring) keep the project default exit code 1.
namespace DFPT_EXIT
{
/// The ground state did not converge before the response phase started.
const int GROUND_STATE = 2;
/// An inner linear solve (projected CG or response diagonalization) hit
/// its iteration limit, broke down or produced non-finite data.
const int INNER_LINEAR = 3;
/// An outer response mixing loop (displacement, electric field or q0)
/// did not converge within its iteration budget.
const int OUTER_RESPONSE = 4;
/// A required response input is missing, unverified or dimensionally
/// invalid (legs, projectors, occupied states, wiring).
const int MISSING_DATA = 5;
/// A publication guard rejected the results: spectra, raw matrices or
/// polar responses missing, incomplete or non-finite, or staging failed.
const int PUBLICATION = 6;
} // namespace DFPT_EXIT

} // namespace ModuleDFPT

#endif // DFPT_EXIT_CODES_H
