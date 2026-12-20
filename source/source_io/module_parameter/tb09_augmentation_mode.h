#ifndef ABACUS_TB09_AUGMENTATION_MODE_H
#define ABACUS_TB09_AUGMENTATION_MODE_H

#include <string>

namespace TB09
{
inline bool has_one_center(const std::string &mode) { return mode == "full" || mode == "atom" || mode == "fit"; }
} // namespace TB09

#endif
