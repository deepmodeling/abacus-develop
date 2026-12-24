#ifndef RIRS_EXCHANGE_CONFIRMATION_H
#define RIRS_EXCHANGE_CONFIRMATION_H

namespace rirs
{
inline bool exchange_converged(int iter, double ediff, double threshold)
{
    return iter == 1 || ediff < threshold;
}

struct ExchangeConfirmation
{
    bool extrapolated=false;
    bool confirm=false;

    bool confirm_exchange(bool converged,int step,int limit)
    {
        confirm=(extrapolated && converged) || step+1==limit;
        return extrapolated;
    }

    bool consume()
    {
        if (!confirm) return false;
        confirm=false;
        extrapolated=false;
        return true;
    }
};
}
#endif
