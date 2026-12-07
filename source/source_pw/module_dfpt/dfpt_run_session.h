#ifndef DFPT_RUN_SESSION_H
#define DFPT_RUN_SESSION_H

#include <iosfwd>
#include <string>
#include <vector>

namespace ModuleDFPT
{

/// Output-generation state machine for one DFPT production invocation.
///
/// A run goes through the lifecycle begin() -> verify() -> commit():
/// - begin() starts a unique generation (run identity + staging
///   directory + running log) before any ground-state work, then
///   registers the top-level quit hook;
/// - verify() records the numerical qualification of the responses
///   (converged response sources, complete finite spectra and requested
///   polar products) before any file is staged;
/// - any fatal quit after begin() invokes the registered hook, which
///   records the reason in the generation and preserves the previous
///   owned generation intact (old dyn bytes are never overwritten);
/// - commit() checks and publishes the staged files, installs the new
///   Complete marker last (a partial publication never commits) and
///   removes the quit hook.
///
/// Guard sites throughout the response pipeline call
/// ModuleBase::WARNING_QUIT directly; failure bookkeeping happens in
/// exactly one place, the registered hook, so error reporting and the
/// output lifecycle stay decoupled.
///
/// An incomplete or failed generation never inherits a previous
/// Complete marker: reusing an output suffix cannot leave old dyn
/// files looking like results of the latest run.
class DFPT_RunSession
{
  public:
    DFPT_RunSession() = default;
    ~DFPT_RunSession();
    void begin(const std::string &output_directory, int rank, std::ostream *running_log);
    void verify();
    void commit(int nq, bool write_dyn);
    const std::string &staging_directory() const { return staging_directory_; }
    const std::string &run_id() const { return run_id_; }
    std::ostream *running_log() const { return running_log_; }

  private:
    enum class State
    {
        Idle,
        Running,
        Verified,
        Complete,
        Failed
    };
    bool write_state(const char *state, const std::vector<std::string> &products);
    void archive_previous_products();
    void record_read(const std::string &path) const;
    void record_file(const std::string &path) const;
    void record_failure(const std::string &reason);
    State state_ = State::Idle;
    int rank_ = 0;
    std::string output_directory_;
    std::string run_directory_;
    std::string staging_directory_;
    std::string run_id_;
    std::ostream *running_log_ = nullptr;
};
} // namespace ModuleDFPT
#endif // DFPT_RUN_SESSION_H
