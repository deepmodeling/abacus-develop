#ifndef DFPT_DIAMOND_H
#define DFPT_DIAMOND_H

#include "source_base/matrix3.h"
#include "source_base/vector3.h"
#include "source_pw/module_dfpt/dfpt_symm.h"

#include <vector>

namespace dfpt_test
{
// Primitive diamond cell with unit cubic lattice constant.
struct Diamond
{
    const ModuleBase::Matrix3 lattice{0, 0.5, 0.5, 0.5, 0, 0.5, 0.5, 0.5, 0};
    const std::vector<ModuleBase::Vector3<double>> positions = {{0, 0, 0}, {0.25, 0.25, 0.25}};

    std::vector<ModuleDFPT::ModeOpImage> mode_images() const;
};
} // namespace dfpt_test

#endif
