#include "source_estate/elecstate_lcao.h"
#include "source_estate/cal_dm.h"
#include "source_base/timer.h"
#include "source_estate/module_dm/dm_from_psi.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_io/module_parameter/parameter.h"

#include "source_hamilt/module_gint/gint_interface.h"

#include <vector>

namespace elecstate
{


template <>
void ElecStateLCAO<double>::dm2rho(std::vector<double*> pexsi_DM, 
		std::vector<double*> edm_pexsi,
		module_dm::DensityMatrix<double, double>* dm,
		const double omega)
{
    ModuleBase::timer::start("ElecStateLCAO", "dm2rho");

    const int nspin = PARAM.inp.nspin;
    const int dmk_channels = nspin == 4 ? 1 : nspin;

#ifdef __PEXSI
    dm->edm_pexsi = edm_pexsi;
#endif

    for (int is = 0; is < dmk_channels; is++)
    {
        dm->set_dmk_ptr(is, pexsi_DM[is]);
    }
    dm->cal_dmr(-1);

    for (int is = 0; is < nspin; is++)
    {
        ModuleBase::GlobalFunc::ZEROS(this->charge->rho[is],
                                      this->charge->nrxx); // mohan 2009-11-10
    }

    ModuleBase::GlobalFunc::NOTE("Calculate the charge on real space grid!");
    const std::vector<hamilt::HContainer<double> *> &dmr = dm->get_dmr_vec();
    if (XC_Functional::get_ked_flag())
    {
        for (int is = 0; is < nspin; is++)
        {
            ModuleBase::GlobalFunc::ZEROS(this->charge->kin_r[is], this->charge->nrxx);
        }
        ModuleGint::cal_gint_rho_tau(dmr, nspin, this->charge->rho, this->charge->kin_r);
    }
    else
    {
        ModuleGint::cal_gint_rho(dmr, nspin, this->charge->rho);
    }

    this->charge->renormalize_rho(PARAM.inp.nelec, omega);

    ModuleBase::timer::end("ElecStateLCAO", "dm2rho");
    return;
}

template <>
void ElecStateLCAO<std::complex<double>>::dm2rho(std::vector<std::complex<double>*> pexsi_DM,
		std::vector<std::complex<double>*> edm_pexsi,
		module_dm::DensityMatrix<std::complex<double>, double>* dm,
		const double omega)
{
    ModuleBase::WARNING_QUIT("ElecStateLCAO", "pexsi is not completed for multi-k case");
}


template class ElecStateLCAO<double>;               // Gamma_only case
template class ElecStateLCAO<std::complex<double>>; // multi-k case

} // namespace elecstate
