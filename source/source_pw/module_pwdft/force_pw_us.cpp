#include "force_pw.h"

#include "elecstate_pw.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "uspp_response.h"
#include "vnl_pw_qrad.h"

#include <vector>

// For fixed projector occupations the atom enters the augmentation energy
// through exp(-i G.R). Taking -dE/dR gives -Omega Im sum_G G V* B Q exp(-i G.R).
template <typename FPTYPE, typename Device>
void Forces<FPTYPE, Device>::cal_force_us(
    ModuleBase::matrix &forcenl,
    const ModulePW::PW_Basis *const rho_basis,
    const pseudopot_cell_vnl &nlpp,
    const elecstate::ElecState &elec,
    const UnitCell &ucell)
{
    ModuleBase::TITLE("Forces", "cal_force_us");
    ModuleBase::timer::start("Forces", "cal_force_us");

    const std::vector<double> *const weights = elecstate::get_becsum<Device>(elec);
    if (weights == nullptr)
    {
        ModuleBase::WARNING_QUIT("cal_force_us", "Missing USPP projector occupations.");
    }
    const ModuleBase::matrix &veff = elec.pot->get_eff_v();
    const ModuleBase::ComplexMatrix potential = pw::uspp::weighted_fourier_potential(*rho_basis, veff);
    const pw::uspp::AugmentationGrid grid(nlpp, rho_basis->npw, ucell.tpiba, rho_basis->gcar);
    pw::uspp::AugmentationResponse response(*weights, ucell.nat, nlpp.nhm, potential);
    ModuleBase::matrix contribution(ucell.nat, 3);
    const double scale = -ucell.omega * ucell.tpiba;

    for (int itype = 0; itype < ucell.ntype; ++itype)
    {
        const Atom &species = ucell.atoms[itype];
        if (!species.ncpp.tvanp || grid.npw == 0)
        {
            continue;
        }
        const int nh = species.ncpp.nh;
        const int pairs = nh * (nh + 1) / 2;
        ModuleBase::ComplexMatrix qg(pairs, grid.npw);
        grid.transform_pairs(nlpp, itype, nh, qg);
        for (int site = 0; site < species.na; ++site)
        {
            const int atom = ucell.itia2iat(itype, site);
            const pw::uspp::Moment moment = response.moment(atom, species.tau[site], grid.gcar, qg);
            for (int axis = 0; axis < 3; ++axis)
            {
                contribution(atom, axis) = scale * moment[axis].imag();
            }
        }
    }

    const int components = 3 * ucell.nat;
    Parallel_Reduce::reduce_all(contribution.c, components);
    forcenl += contribution;
    ModuleBase::timer::end("Forces", "cal_force_us");
}

template class Forces<double, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class Forces<double, base_device::DEVICE_GPU>;
#endif
