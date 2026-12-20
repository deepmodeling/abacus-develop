#include "dfpt_test_tool.h"
#include "source_cell/module_symmetry/symmetry.h"

#include <cmath>
#include <vector>

std::vector<ModuleBase::Matrix3> dfpt_test::fcc_gmatrices()
{
    const int fcc_bravais = 3;
    ModuleSymmetry::Symmetry fcc;
    fcc.setgroup(fcc.symop, fcc.nop, fcc_bravais, nullptr);
    ModuleBase::Matrix3 *const end_ops = fcc.symop + fcc.nop;
    return std::vector<ModuleBase::Matrix3>(fcc.symop, end_ops);
}

ModuleBase::Matrix3 dfpt_test::hex_c6() { return {1, 1, 0, -1, 0, 0, 0, 0, 1}; }

namespace
{

bool is_cell_shift(const ModuleBase::Vector3<double> &shift)
{
    const double tolerance = 1.0e-12;
    const double dx = shift.x - std::round(shift.x);
    const double dy = shift.y - std::round(shift.y);
    const double dz = shift.z - std::round(shift.z);
    const bool cell_x = std::abs(dx) < tolerance;
    const bool cell_y = std::abs(dy) < tolerance;
    const bool cell_z = std::abs(dz) < tolerance;
    return cell_x && cell_y && cell_z;
}

} // namespace

std::vector<ModuleDFPT::ModeOpImage> dfpt_test::Diamond::mode_images() const
{
    const std::vector<ModuleBase::Matrix3> rotations = fcc_gmatrices();
    const int nops = static_cast<int>(rotations.size());
    const int nat = static_cast<int>(positions.size());
    const ModuleBase::Vector3<double> &tau = positions[1];
    const std::vector<int> fixed_sites{0, 1};
    std::vector<std::vector<int>> atom_images(nops, fixed_sites);
    std::vector<ModuleBase::Vector3<double>> translations(nops);
    int swap_count = 0;
    for (int iop = 0; iop < nops; ++iop)
    {
        // In diamond, tau S is either tau or -tau modulo the FCC lattice.
        const ModuleBase::Vector3<double> rotated_tau = tau * rotations[iop];
        const ModuleBase::Vector3<double> site_shift = rotated_tau - tau;
        if (!is_cell_shift(site_shift))
        {
            const ModuleBase::Vector3<double> swap_shift = rotated_tau + tau;
            const bool swaps_sites = is_cell_shift(swap_shift);
            EXPECT_TRUE(swaps_sites);
            translations[iop] = tau;
            atom_images[iop] = {1, 0};
            ++swap_count;
        }
    }
    EXPECT_EQ(swap_count, 24);
    const ModuleBase::Matrix3 *direct_ops = rotations.data();
    const ModuleBase::Vector3<double> *shifts = translations.data();
    return ModuleDFPT::build_mode_images(lattice, direct_ops, shifts, atom_images, nops, nat);
}
