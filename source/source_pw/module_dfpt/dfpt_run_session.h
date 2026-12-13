#ifndef DFPT_RUN_SESSION_H
#define DFPT_RUN_SESSION_H

#include <iosfwd>
#include <string>
#include <vector>

namespace ModuleDFPT
{

/// File lifecycle for one PW DFPT invocation. Only a Complete manifest
/// for the current run identifies a usable product set. A failed operation
/// returns its diagnostic to the owner, which decides when to terminate.
class DFPT_RunSession
{
  public:
    DFPT_RunSession() = default;
    DFPT_RunSession(const DFPT_RunSession &) = delete;
    DFPT_RunSession &operator=(const DFPT_RunSession &) = delete;

    bool begin(
        const std::string &output_directory,
        int rank,
        std::ostream *running_log,
        std::string &error);
    bool verify(std::string &error);
    bool commit(int nq, bool write_dyn, std::string &error);

    /// Best effort. Never change an earlier run's status or mask the original error.
    void record_failure(const std::string &reason);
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
    bool archive_previous_products(std::string &error);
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
#endif // DFPT_RUN_SESSION_H
