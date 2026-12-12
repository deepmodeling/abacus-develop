#include "dfpt_run_session.h"
#include "dfpt_exit_codes.h"
#include "source_base/fs_compat.h"
#include "source_base/tool_quit.h"

#include <cerrno>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <dirent.h>
#include <fstream>
#include <iostream>
#include <sstream>
#include <sys/stat.h>
#include <unistd.h>

namespace ModuleDFPT
{
namespace
{
bool dyn_name(const std::string &name)
{
    if (name.size() <= 5 || name.substr(0, 5) != "dyn.q")
    {
        return false;
    }
    for (size_t i = 5; i < name.size(); ++i)
    {
        if (name[i] < '0' || name[i] > '9')
        {
            return false;
        }
    }
    return true;
}

bool regular_file(const std::string &path)
{
    struct stat info;
    return lstat(path.c_str(), &info) == 0 && S_ISREG(info.st_mode);
}

bool owned_dyn(const std::string &path)
{
    if (!regular_file(path))
    {
        return false;
    }
    std::ifstream file(path);
    std::string first;
    std::string second;
    return static_cast<bool>(std::getline(file, first)) && static_cast<bool>(std::getline(file, second)) &&
           first == "Dynamical matrix file" && second.find("ABACUS DFPT output") == 0;
}
} // namespace

void DFPT_RunSession::record_read(const std::string &path) const
{
    std::cout << " DFPT session: read " << path << std::endl;
    if (running_log_ != nullptr)
    {
        (*running_log_) << " DFPT session: read " << path << std::endl;
    }
}

void DFPT_RunSession::record_file(const std::string &path) const
{
    if (running_log_ != nullptr)
    {
        (*running_log_) << " DFPT session: wrote " << path << std::endl;
    }
}

bool DFPT_RunSession::write_state(const char *state, const std::vector<std::string> &products)
{
    const std::string temporary = run_directory_ + "/state.next";
    std::ofstream file(temporary);
    file << "ABACUS DFPT session 1\nrun_id " << run_id_ << "\nstate " << state << "\nproduct_count " << products.size()
         << "\n";
    for (const std::string &product : products)
    {
        file << "product " << product << "\n";
    }
    file.close();
    const std::string destination = output_directory_ + "/dfpt.status";
    if (file.fail() || std::rename(temporary.c_str(), destination.c_str()) != 0)
    {
        return false;
    }
    record_file(destination);
    return true;
}

DFPT_RunSession::~DFPT_RunSession()
{
    // A destroyed session must not leave a hook pointing at it; commit()
    // has already cleared the hook on the success path.
    ModuleBase::clear_quit_hook();
}

void DFPT_RunSession::record_failure(const std::string &reason)
{
    state_ = State::Failed;
    if (rank_ == 0 && !run_directory_.empty())
    {
        // Best effort: an earlier Running/Verified marker is also incomplete
        // if the filesystem cannot record Failed. Never create Complete here.
        const std::string diagnostic = run_directory_ + "/failure.txt";
        std::ofstream details(diagnostic);
        details << reason << std::endl;
        details.close();
        record_file(diagnostic);
        write_state("Failed", {});
    }
}

void DFPT_RunSession::begin(const std::string &output_directory, int rank, std::ostream *running_log)
{
    // Install this session's hook first: every later fatal quit, including
    // guards inside begin(), records through this session. Early guards
    // find run_directory_ empty and record nothing, matching the state the
    // filesystem can express at that point.
    ModuleBase::register_quit_hook(
        [this](const std::string &scope, const std::string &description, int ret)
        {
            record_failure(scope + ": " + description);
            static_cast<void>(ret);
        });
    if (state_ != State::Idle)
    {
        ModuleBase::WARNING_QUIT("DFPT_RunSession", "DFPT session is already initialized");
    }
    rank_ = rank;
    running_log_ = running_log;
    state_ = State::Running;
    if (rank_ != 0)
    {
        return;
    }
    char resolved[PATH_MAX];
    if (realpath(output_directory.c_str(), resolved) == nullptr)
    {
        ModuleBase::WARNING_QUIT("DFPT_RunSession", "Cannot resolve the DFPT output directory: " + output_directory);
    }
    output_directory_ = resolved;
    const std::string status_path = output_directory_ + "/dfpt.status";
    std::string previous;
    struct stat info;
    if (lstat(status_path.c_str(), &info) == 0)
    {
        if (!S_ISREG(info.st_mode))
        {
            ModuleBase::WARNING_QUIT(
                "DFPT_RunSession",
                "Refusing a non-regular DFPT status path; use a fresh output suffix: " + status_path);
        }
        std::ifstream old(status_path);
        std::string header;
        std::string id_key;
        std::string id;
        std::string state_key;
        std::string state;
        std::getline(old, header);
        old >> id_key >> id >> state_key >> state;
        if (!old || header != "ABACUS DFPT session 1" || id_key != "run_id" || state_key != "state")
        {
            ModuleBase::WARNING_QUIT(
                "DFPT_RunSession",
                "Cannot establish ownership of the old status file; use a fresh output suffix: " + status_path);
        }
        if (state != "Complete" && state != "Failed")
        {
            ModuleBase::WARNING_QUIT(
                "DFPT_RunSession",
                "An earlier DFPT session is incomplete or active; use a fresh output suffix: " + status_path);
        }
        old.clear();
        old.seekg(0);
        std::ostringstream saved;
        saved << old.rdbuf();
        if (old.bad())
        {
            ModuleBase::WARNING_QUIT("DFPT_RunSession", "Cannot preserve the previous DFPT status: " + status_path);
        }
        previous = saved.str();
        std::cout << " DFPT session: read " << status_path << std::endl;
        if (running_log_ != nullptr)
        {
            (*running_log_) << " DFPT session: read " << status_path << std::endl;
        }
    }
    else if (errno != ENOENT)
    {
        ModuleBase::WARNING_QUIT("DFPT_RunSession", "Cannot inspect the DFPT status path: " + status_path);
    }
    const std::string pattern = output_directory_ + "/.dfpt-run-XXXXXX";
    std::vector<char> scratch(pattern.begin(), pattern.end());
    scratch.push_back('\0');
    char *created = mkdtemp(scratch.data());
    if (created == nullptr)
    {
        ModuleBase::WARNING_QUIT(
            "DFPT_RunSession", "Cannot create a private DFPT generation directory: " + output_directory_);
    }
    run_directory_ = created;
    const size_t slash = run_directory_.find_last_of('/');
    run_id_ = run_directory_.substr(slash + 1);
    // Invalidate the previous Complete before archiving or GS setup.
    if (!write_state("Running", {}))
    {
        const std::string invalidated = run_directory_ + "/uncommitted_previous.status";
        std::rename(status_path.c_str(), invalidated.c_str());
        ModuleBase::WARNING_QUIT("DFPT_RunSession", "Cannot establish the current DFPT Running status");
    }
    if (!previous.empty())
    {
        const std::string saved_path = run_directory_ + "/previous.status";
        std::ofstream saved(saved_path);
        saved << previous;
        saved.close();
        if (saved.fail())
        {
            ModuleBase::WARNING_QUIT("DFPT_RunSession", "Cannot preserve the previous DFPT status: " + saved_path);
        }
        record_file(saved_path);
    }
    staging_directory_ = run_directory_ + "/products";
    if (ModuleBase::make_private_directory(staging_directory_) != 0)
    {
        ModuleBase::WARNING_QUIT("DFPT_RunSession", "Cannot create DFPT staging directory: " + staging_directory_);
    }
    archive_previous_products();
    std::cout << " DFPT run_id=" << run_id_ << " state=Running" << std::endl;
}

void DFPT_RunSession::archive_previous_products()
{
    DIR *directory = opendir(output_directory_.c_str());
    if (directory == nullptr)
    {
        ModuleBase::WARNING_QUIT("DFPT_RunSession", "Cannot inspect old DFPT products: " + output_directory_);
    }
    std::vector<std::string> names;
    errno = 0;
    for (dirent *entry = readdir(directory); entry != nullptr; entry = readdir(directory))
    {
        const std::string name = entry->d_name;
        if (dyn_name(name))
        {
            names.push_back(name);
        }
    }
    const int read_error = errno;
    const int close_error = closedir(directory);
    if (read_error != 0 || close_error != 0)
    {
        ModuleBase::WARNING_QUIT("DFPT_RunSession", "Cannot finish reading the DFPT output directory");
    }
    for (const std::string &name : names)
    {
        const std::string old_path = output_directory_ + "/" + name;
        record_read(old_path);
        if (!owned_dyn(old_path))
        {
            ModuleBase::WARNING_QUIT(
                "DFPT_RunSession",
                "Cannot establish ownership of an old dyn path; use a fresh output suffix: " + old_path);
        }
    }
    const std::string history = run_directory_ + "/previous";
    if (!names.empty() && ModuleBase::make_private_directory(history) != 0)
    {
        ModuleBase::WARNING_QUIT("DFPT_RunSession", "Cannot create DFPT history directory: " + history);
    }
    for (const std::string &name : names)
    {
        const std::string old_path = output_directory_ + "/" + name;
        const std::string archived_path = history + "/" + name;
        if (std::rename(old_path.c_str(), archived_path.c_str()) != 0)
        {
            ModuleBase::WARNING_QUIT("DFPT_RunSession", "Cannot preserve the old DFPT product: " + old_path);
        }
        record_file(archived_path);
    }
}

void DFPT_RunSession::verify()
{
    if (state_ != State::Running)
    {
        ModuleBase::WARNING_QUIT("DFPT_RunSession", "DFPT results cannot be verified in the current session state");
    }
    state_ = State::Verified;
    if (rank_ == 0 && !write_state("Verified", {}))
    {
        ModuleBase::WARNING_QUIT("DFPT_RunSession", "Cannot record verified DFPT results");
    }
}

void DFPT_RunSession::commit(int nq, bool write_dyn)
{
    if (state_ != State::Verified || nq <= 0)
    {
        ModuleBase::WARNING_QUIT("DFPT_RunSession", "DFPT publication requires verified results and a valid q count");
    }
    std::vector<std::string> products;
    if (rank_ == 0 && write_dyn)
    {
        for (int q = 0; q < nq; ++q)
        {
            const std::string name = "dyn.q" + std::to_string(q);
            const std::string staged = staging_directory_ + "/" + name;
            const std::string destination = output_directory_ + "/" + name;
            record_read(staged);
            if (!owned_dyn(staged))
            {
                ModuleBase::WARNING_QUIT(
                    "DFPT_RunSession", "Missing or invalid staged DFPT product: " + staged, DFPT_EXIT::PUBLICATION);
            }
            // link is an atomic no-overwrite publication on this filesystem;
            // all generation files were staged beneath the same output root.
            if (link(staged.c_str(), destination.c_str()) != 0)
            {
                ModuleBase::WARNING_QUIT(
                    "DFPT_RunSession", "Cannot publish DFPT product without overwriting another file: " + destination,
                    DFPT_EXIT::PUBLICATION);
            }
            if (unlink(staged.c_str()) != 0)
            {
                ModuleBase::WARNING_QUIT(
                    "DFPT_RunSession", "Cannot finish staging the DFPT product: " + staged, DFPT_EXIT::PUBLICATION);
            }
            products.push_back(name);
            record_file(destination);
        }
    }
    if (rank_ == 0 && !write_state("Complete", products))
    {
        ModuleBase::WARNING_QUIT(
            "DFPT_RunSession", "Cannot commit DFPT Complete status after product publication", DFPT_EXIT::PUBLICATION);
    }
    // Report the public paths only after the whole generation is complete.
    // The writer's earlier diagnostics refer to temporary staging paths.
    for (const std::string &name : products)
    {
        std::cout << " DFPT_Write_Dyn: wrote " << output_directory_ << "/" << name << std::endl;
    }
    state_ = State::Complete;
    // The generation is published; later fatal quits no longer touch it.
    ModuleBase::clear_quit_hook();
}
} // namespace ModuleDFPT
