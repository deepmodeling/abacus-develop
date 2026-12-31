#include "stress_pw.h"

#include "elecstate_pw.h"
#include "nonlocal_maths.h"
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
    const int harmonics = grid.harmonics.nr;
    ModuleBase::matrix dy(harmonics, grid.npw);
    const double *const lengths = grid.lengths.data();
    const double *const coordinates = reinterpret_cast<const double *>(grid.g);
    for (int column = 0; column < 3 && grid.npw > 0; ++column)
    {
        hamilt::Nonlocal_maths<FPTYPE, Device>::dylmr2(harmonics, grid.npw, coordinates, dy.c, column);
        for (int type = 0; type < ucell.ntype; ++type)
        {
            const Atom &species = ucell.atoms[type];
            if (!species.ncpp.tvanp)
            {
                continue;
            }
            const int nh = species.ncpp.nh;
            const int pairs = nh * (nh + 1) / 2;
            ModuleBase::ComplexMatrix dq(pairs, grid.npw);
            int pair = 0;
            for (int i = 0; i < nh; ++i)
            {
                for (int j = i; j < nh; ++j)
                {
                    std::complex<double> *const derivative = &dq(pair, 0);
                    this->dqvan2(
                        nlpp, i, j, type, column, grid.npw, grid.g, lengths, grid.tpiba, grid.harmonics, dy,
                        derivative);
                    ++pair;
                }
            }
            for (int site = 0; site < species.na; ++site)
            {
                const int atom = ucell.itia2iat(type, site);
                const pw::uspp::Moment moment = response.moment(atom, species.tau[site], grid.g, dq);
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
    const ModuleBase::Vector3<FPTYPE> *g,
    const FPTYPE *qnorm,
    const FPTYPE &tpiba,
    const ModuleBase::matrix &ylmk0,
    const ModuleBase::matrix &dylmk0,
    std::complex<FPTYPE> *dqg)
{
    pw::uspp::gradient(nlpp, itype, ih, jh, ipol, ng, g, qnorm, tpiba, ylmk0, dylmk0, dqg);
}

template class Stress_PW<double, base_device::DEVICE_CPU>;
#if defined(__CUDA) || defined(__ROCM)
template class Stress_PW<double, base_device::DEVICE_GPU>;
#endif
