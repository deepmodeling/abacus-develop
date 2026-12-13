#ifndef DEEPKS_MOCK_TDINFO_H
#define DEEPKS_MOCK_TDINFO_H

// Supplies TD linkage stubs for the LCAO operator used in DeePKS tests without a TD context.

#include "source_lcao/module_rt/td_info.h"

const ModuleBase::Vector3<double> &TD_info::endpoint_A() const
{
    static const ModuleBase::Vector3<double> value(0.0, 0.0, 0.0);
    return value;
}

int elecstate::TDFieldManager::gauge() const { return gauge_; }

#endif
