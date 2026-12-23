#ifndef ABACUS_RIRS_FIT_POLICY_H
#define ABACUS_RIRS_FIT_POLICY_H

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <string>

namespace rirs
{
enum class FitPolicy { automatic, replicated, distributed };

inline FitPolicy fit_policy(const char* option)
{
    if (!option || std::string(option)=="auto") return FitPolicy::automatic;
    const std::string value(option);
    if (value=="0" || value=="off" || value=="false") return FitPolicy::replicated;
    if (value=="1" || value=="on" || value=="true") return FitPolicy::distributed;
    throw std::invalid_argument("RIRS_DISTRIBUTED expects 0, 1 or auto");
}

inline bool distributed_fit(FitPolicy policy, bool supported, int n, int p, double available)
{
    if (policy==FitPolicy::replicated) return false;
    if (policy==FitPolicy::distributed && !supported)
        throw std::invalid_argument("distributed RI-RS requires cuBLASMp, cuSOLVERMp and 4 or 8 ranks");
    if (policy==FitPolicy::distributed) return true;
    // Dense products retain left, right and output buffers. Bound them by
    // the larger dimension, including the metric eigensolver workspace.
    const double width=std::max(n,p);
    const double bytes=3.*sizeof(double)*width*width;
    return supported && bytes>available;
}
} // namespace rirs
#endif
