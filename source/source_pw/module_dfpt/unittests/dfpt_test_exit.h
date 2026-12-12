#ifndef DFPT_TEST_EXIT_H
#define DFPT_TEST_EXIT_H

#include <sys/wait.h>

namespace ModuleDFPT
{
// A crash must never satisfy a response or publication guard.
inline bool exited_with_failure(int status) { return WIFEXITED(status) && WEXITSTATUS(status) != 0; }
} // namespace ModuleDFPT

#endif
