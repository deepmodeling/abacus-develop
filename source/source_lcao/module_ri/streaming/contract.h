#ifndef ABACUS_RIRS_CONTRACT_H
#define ABACUS_RIRS_CONTRACT_H
#include <fstream>
#include <cstdlib>
#include <string>

namespace rirs
{
inline long long write_bytes(std::istream& io)
{
    std::string name;
    long long value;
    while (io >> name >> value)
        if (name == "write_bytes:") return value;
    return 0;
}

inline long long writes()
{
    if (!std::getenv("RIRS_PROFILE")) return 0;
    std::ifstream io("/proc/self/io");
    return write_bytes(io);
}

} // namespace rirs
#endif
