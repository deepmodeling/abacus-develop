#ifndef DFPT_RUN_SESSION_H
#define DFPT_RUN_SESSION_H

#include <iosfwd>
#include <string>
#include <vector>

namespace ModuleDFPT
{
/// One production invocation owns its output generation. An incomplete or
/// failed generation never inherits a previous Complete marker.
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
