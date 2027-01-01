#include "stress_pw.h"

#include "elecstate_pw.h"
#include "source_base/module_math/module_ylm/ylm_batch.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "uspp_response.h"
#include "vnl_pw_qrad.h"

#include <complex>
#include <vector>

// At fixed fractional coordinates G.R is strain invariant. The reciprocal
// vector transforms contravariantly, giving G_row dQ/dG_column in the
// stress. Q already contains the inverse cell volume.
template <typename FPTYPE, typename Device>
void Stress_PW<FPTYPE, Device>::stress_us(
    ModuleBase::matrix &sigma,
    ModulePW::PW_Basis *rho_basis,
    const pseudopot_cell_vnl &nlpp,
    const UnitCell &ucell)
{
    ModuleBase::TITLE("Stress", "stress_us");
    ModuleBase::timer::start("Stress", "stress_us");

    const std::vector<double> *const weights = elecstate::get_becsum<Device>(*this->pelec);
    if (weights == nullptr)
    {
        ModuleBase::WARNING_QUIT("stress_us", "Missing USPP projector occupations.");
    }
    const ModuleBase::matrix &veff = this->pelec->pot->get_eff_v();
    const ModuleBase::ComplexMatrix potential = pw::uspp::weighted_fourier_potential(*rho_basis, veff);
    const pw::uspp::AugmentationGrid grid(nlpp, rho_basis->npw, ucell.tpiba, rho_basis->gcar);
    pw::uspp::AugmentationResponse response(*weights, ucell.nat, nlpp.nhm, potential);
    ModuleBase::matrix contribution(3, 3);
    const int harmonics = grid.ylm.nr;
    ModuleBase::matrix dylm(harmonics, grid.npw);
    const double *const qnorm = grid.qnorm.data();
    const double *const coordinates = reinterpret_cast<const double *>(grid.gcar);
    for (int column = 0; column < 3 && grid.npw > 0; ++column)
    {
        ModuleBase::YlmReal::grad_sph_harm(harmonics, grid.npw, coordinates, dylm.c, column);
        for (int itype = 0; itype < ucell.ntype; ++itype)
        {
            const Atom &species = ucell.atoms[itype];
            if (!species.ncpp.tvanp)
            {
                continue;
            }
            const int nh = species.ncpp.nh;
            const int pairs = nh * (nh + 1) / 2;
            ModuleBase::ComplexMatrix dqg(pairs, grid.npw);
            int ijh = 0;
            for (int ih = 0; ih < nh; ++ih)
            {
                for (int jh = ih; jh < nh; ++jh)
                {
                    std::complex<double> *const dqg_ij = &dqg(ijh, 0);
                    this->dqvan2(
                        nlpp, ih, jh, itype, column, grid.npw, grid.gcar, qnorm, grid.tpiba, grid.ylm, dylm,
                        dqg_ij);
                    ++ijh;
                }
            }
            for (int site = 0; site < species.na; ++site)
            {
                const int atom = ucell.itia2iat(itype, site);
                const pw::uspp::Moment moment = response.moment(atom, species.tau[site], grid.gcar, dqg);
                for (int row = 0; row <= column; ++row)
                {
                    contribution(row, column) += grid.tpiba * moment[row].real();
                }
            }
        }
    }
    Parallel_Reduce::reduce_all(contribution.c, 9);
    for (int row = 0; row < 3; ++row)
    {
        for (int column = 0; column < row; ++column)
        {
            contribution(row, column) = contribution(column, row);
        }
    }
    sigma += contribution;
    ModuleBase::timer::end("Stress", "stress_us");
}

template <typename FPTYPE, typename Device>
void Stress_Func<FPTYPE, Device>::dqvan2(
    const pseudopot_cell_vnl &nlpp,
    const int ih,
    const int jh,
    const int itype,
    const int ipol,
    const int ng,
    const ModuleBase::Vector3<FPTYPE> *gcar,
    const FPTYPE *qnorm,
    const FPTYPE &tpiba,
    const ModuleBase::matrix &ylmk0,
    const ModuleBase::matrix &dylmk0,
    std::complex<FPTYPE> *dqg)
{
    pw::uspp::grad_qg(nlpp, itype, ih, jh, ipol, ng, gcar, qnorm, tpiba, ylmk0, dylmk0, dqg);
}

template class Stress_PW<double, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class Stress_PW<double, base_device::DEVICE_GPU>;
#endif
