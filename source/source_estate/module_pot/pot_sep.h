#ifndef POTSEP_H
#define POTSEP_H

#include "pot_base.h"

#include <vector>

namespace elecstate
{

class PotSep : public PotBase
{
  public:
    PotSep(const ModulePW::PW_Basis* rho_basis_in, const std::vector<double>& vsep_r_in)
        : vsep_r_(vsep_r_in)
    {
        this->rho_basis_ = rho_basis_in;
        this->fixed_mode = true;
        this->dynamic_mode = false;
    }

    void cal_fixed_v(double* vl_pseudo) override;

  private:
    // Borrow the vector object so subsequent PW updates are visible, even after reallocation.
    const std::vector<double>& vsep_r_;
};

} // namespace elecstate

#endif /* ifndef POTSEP_H */
