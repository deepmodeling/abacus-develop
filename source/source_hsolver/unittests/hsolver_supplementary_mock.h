#ifndef ABACUS_SOURCE_HSOLVER_TEST_HSOLVER_SUPPLEMENTARY_MOCK_H
#define ABACUS_SOURCE_HSOLVER_TEST_HSOLVER_SUPPLEMENTARY_MOCK_H

#include "source_estate/elecstate.h"

namespace elecstate
{

const double *ElecState::getRho(int spin) const
{
    // hamilt::MatrixBlock<double> temp{&(this->charge->rho[spin][0]), 1, this->charge->nrxx}; //
    // this->chr->get_nspin(), this->chr->get_nrxx()};
    return &(this->charge->rho[spin][0]);
}

void ElecState::init_nelec_spin() { return; }

void ElecState::init_ks(
    Charge *chg_in, // pointer for class Charge
    const K_Vectors *klist_in,
    int nk_in,
    const ModulePW::PW_Basis_Big *bigpw_in)
{
    return;
}

Potential::~Potential() {}

void Potential::cal_v_eff(const Charge *const chg, const UnitCell *const ucell, ModuleBase::matrix &v_eff) {}

void Potential::cal_fixed_v(double *vl_pseudo) {}

} // namespace elecstate

#include "source_cell/klist.h"

#endif // ABACUS_SOURCE_HSOLVER_TEST_HSOLVER_SUPPLEMENTARY_MOCK_H
