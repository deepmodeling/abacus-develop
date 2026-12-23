#ifndef ABACUS_RIRS_CONTRACT_H
#define ABACUS_RIRS_CONTRACT_H
#include <fstream>
#include <stdexcept>
#include <string>

namespace rirs
{
inline long long writes()
{
    std::ifstream io("/proc/self/io");
    std::string name;
    long long value;
    while (io >> name >> value)
        if (name == "write_bytes:") return value;
    throw std::runtime_error("no process I/O accounting");
}

} // namespace rirs
#endif
