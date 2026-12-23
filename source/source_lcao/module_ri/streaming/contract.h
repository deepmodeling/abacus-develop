#ifndef ABACUS_RIRS_CONTRACT_H
#define ABACUS_RIRS_CONTRACT_H
#include <fstream>
#include <stdexcept>
#include <string>
#include <type_traits>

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

template<class F> void real_only(std::true_type, F f) { f(0.); }
template<class F> void real_only(std::false_type, F) {}
} // namespace rirs
#endif
