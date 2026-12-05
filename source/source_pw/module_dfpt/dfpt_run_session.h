#ifndef DFPT_RUN_SESSION_H
#define DFPT_RUN_SESSION_H

#include <iosfwd>
#include <string>
#include <vector>

namespace ModuleDFPT
{

/// Output-generation state machine for one DFPT production invocation.
///
/// A run goes through the lifecycle begin() -> [verify()/fail()] ->
/// commit() or fail():
/// - begin() starts a unique generation (run identity + staging
///   directory + running log) before any ground-state work;
/// - verify() checks that every expected product (dyn files) was
///   actually published and complete;
/// - fail() records the reason and preserves the previous owned
///   generation intact (old dyn bytes are never overwritten);
/// - commit() publishes the staged files and installs the new
///   Complete marker last (a partial publication never commits).
///
/// An incomplete or failed generation never inherits a previous
/// Complete marker: reusing an output suffix cannot leave old dyn
/// files looking like results of the latest run.
class DFPT_RunSession
{
  public:
    DFPT_RunSession() = default;
    void begin(const std::string &output_directory, int rank, std::ostream *running_log);
    void verify();
    void commit(int nq, bool write_dyn);
    void fail(const std::string &reason);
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
    State state_ = State::Idle;
    int rank_ = 0;
    std::string output_directory_;
    std::string run_directory_;
    std::string staging_directory_;
    std::string run_id_;
    std::ostream *running_log_ = nullptr;
};
} // namespace ModuleDFPT
#endif
