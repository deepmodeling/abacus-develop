#include "vl_pw.h"
#include "local_potential.h"
#include "source_base/timer.h"
#include "source_io/module_parameter/parameter.h"

pseudopot_cell_vl::pseudopot_cell_vl() { numeric = nullptr; }

pseudopot_cell_vl::~pseudopot_cell_vl() { delete[] numeric; }

// This routine computes the fourier coefficient of the local
// potential vloc(ig,it) for each type of atom
void pseudopot_cell_vl::init_vloc(const UnitCell &ucell, const ModulePW::PW_Basis *rho_basis)
{
    ModuleBase::TITLE("pseudopot_cell_vl", "init_vloc");
    ModuleBase::timer::start("ppcell_vl", "init_vloc");

    this->allocate(ucell, rho_basis->ngg);
    const bool starts_at_zero = rho_basis->ngg > 0 && rho_basis->gg_uniq[0] < 1.0e-8;
    const pw::ReciprocalShells shells{rho_basis->ngg, rho_basis->gg_uniq, ucell.tpiba2, starts_at_zero};

    for (int it = 0; it < ucell.ntype && shells.count > 0; ++it)
    {
        const Atom *atom = &ucell.atoms[it];
        const double charge = atom->ncpp.zv;
        double *species_vloc = &this->vloc(it, 0);

        // compute V_loc(G) for a given type of atom
        if (atom->coulomb_potential)
        {
            pw::vloc_coulomb(charge, shells, ucell.omega, species_vloc);
        }
        else if (numeric[it] == true)
        {
            pw::vloc_of_g(
                atom->ncpp.msh, atom->ncpp.rab.data(), atom->ncpp.r.data(), atom->ncpp.vloc_at.data(), charge,
                shells, ucell.omega, species_vloc);
        }
        else
        {
            ModuleBase::WARNING_QUIT("init_vloc", "not available now.");
        }
    }

    ModuleBase::timer::end("ppcell_vl", "init_vloc");
    return;
}

void pseudopot_cell_vl::allocate(const UnitCell &ucell, const int ngg)
{
    ModuleBase::TITLE("pseudopot_cell_vl", "allocate");

    this->vloc.create(ucell.ntype, ngg);

    delete[] numeric;
    this->numeric = new bool[ucell.ntype];
    ModuleBase::GlobalFunc::ZEROS(numeric, ucell.ntype);

    for (int it = 0; it < ucell.ntype; it++)
    {
        this->numeric[it] = true;
    }

    return;
}

void pseudopot_cell_vl::print_vloc(
    const UnitCell &ucell,
    const ModulePW::PW_Basis *rho_basis,
    const bool &out_element_info,
    const std::string &global_out_dir) const
{
    if (GlobalV::MY_RANK != 0)
    {
        return; // mohan fix bug 2011-10-13
    }

    bool check_vl = out_element_info;

    if (check_vl)
    {
        for (int it = 0; it < ucell.ntype; it++)
        {
            std::stringstream ss;
            ss << global_out_dir << ucell.atoms[it].label << "/v_loc_g.txt";
            std::ofstream ofs_vg(ss.str().c_str());
            for (int ig = 0; ig < rho_basis->ngg; ig++)
            {
                ofs_vg << std::setw(15) << rho_basis->gg_uniq[ig] * ucell.tpiba2 << std::setw(15) << this->vloc(it, ig)
                       << std::endl;
            }
            ofs_vg.close();
        }
    }
    return;
}
