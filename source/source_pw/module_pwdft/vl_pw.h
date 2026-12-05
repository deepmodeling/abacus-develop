#ifndef VL_IN_PW_H
#define VL_IN_PW_H

#include "source_base/global_function.h"
#include "source_base/matrix.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/unitcell.h"

#include <string>

class pseudopot_cell_vl
{
  public:
    pseudopot_cell_vl();
    ~pseudopot_cell_vl();

    /**
     * @brief init local potential
     *
     * @param rho_basis pw basis
     * @return this->vloc
     */
    void init_vloc(const UnitCell &ucell, const ModulePW::PW_Basis *rho_basis);

    /**
     * @brief print the local potential in G space to v_loc_g.dat
     *        for each element
     *
     * @param ucell unitcell
     * @param rho_basis pw basis
     * @param out_element_info whether to print the local potential
     * @param global_out_dir global output directory
     */
    void print_vloc(
        const UnitCell &ucell,
        const ModulePW::PW_Basis *rho_basis,
        const bool &out_element_info,
        const std::string &global_out_dir) const;

    ModuleBase::matrix vloc; //(ntype,ngl),the local potential for each atom type(ntype,ngl)
    bool *numeric = nullptr; //[ntype], =true

  private:
    void allocate(const UnitCell &ucell, const int ngg);
};

#endif // VL_IN_PW
