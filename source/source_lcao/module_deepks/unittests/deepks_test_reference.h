#ifndef DEEPKS_TEST_REFERENCE_H
#define DEEPKS_TEST_REFERENCE_H

#include <cstdlib>
#include <stdexcept>
#include <string>

namespace DeepksTestRunner
{
inline std::string reference_file(const bool gamma_only_local, const std::string &name)
{
    const char *directory = std::getenv("ABACUS_DEEPKS_TEST_REFERENCES");
    if (directory == nullptr)
    {
        throw std::runtime_error("Set ABACUS_DEEPKS_TEST_REFERENCES to the staged DeePKS reference directory");
    }
    const std::string case_dir = gamma_only_local ? "NO_GO_deepks_UT" : "NO_KP_deepks_UT";
    return std::string(directory) + "/" + case_dir + "/" + name;
}
} // namespace DeepksTestRunner

#endif
