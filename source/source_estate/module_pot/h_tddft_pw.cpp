#include "h_tddft_pw.h"

#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_estate/module_charge/charge.h"
#include "td_field_manager.h"

namespace elecstate
{

H_TDDFT_pw::H_TDDFT_pw(
    const ModulePW::PW_Basis *rho_basis_in, const UnitCell *ucell_in,
    const std::shared_ptr<TDFieldManager> &field_manager)
    : ucell_(ucell_in), field_manager_(field_manager)
{
    this->dynamic_mode = false;
    this->fixed_mode = true;
    this->rho_basis_ = rho_basis_in;

    if (!field_manager_)
    {
        ModuleBase::WARNING_QUIT("H_TDDFT_pw", "RT-TDDFT field manager is not initialized.");
    }
}

void H_TDDFT_pw::cal_fixed_v(double *vl_pseudo) { add_field_pot(vl_pseudo); }

void H_TDDFT_pw::add_field_pot(double *vl_pseudo) const
{
    ModuleBase::TITLE("H_TDDFT_pw", "add_field_pot");
    ModuleBase::timer::start("H_TDDFT_pw", "add_field_pot");
    if (field_manager_->gauge() != 0)
    {
        ModuleBase::timer::end("H_TDDFT_pw", "add_field_pot");
        return;
    }

    if (!field_manager_->active())
    {
        ModuleBase::timer::end("H_TDDFT_pw", "add_field_pot");
        return;
    }

    const std::vector<TDField> &fields = field_manager_->fields();
    const std::vector<double> &field_values = field_manager_->field_vals_ha();
    for (std::size_t field_index = 0; field_index < fields.size(); ++field_index)
    {
        std::vector<double> vext_space(this->rho_basis_->nrxx, 0.0);
        const double field_value = 2.0 * field_values[field_index]; // Scalar potential is stored in Rydberg.

        const int direction = fields[field_index].direction() + 1;
        cal_v_space_length(vext_space, direction);
        for (std::size_t ir = 0; ir < static_cast<std::size_t>(this->rho_basis_->nrxx); ++ir)
        {
            vl_pseudo[ir] += vext_space[ir] * field_value;
        }
    }
    ModuleBase::timer::end("H_TDDFT_pw", "add_field_pot");
}

void H_TDDFT_pw::field_energy(const Charge &charge, double *electronic_out, double *ionic_out) const
{
    ModuleBase::timer::start("H_TDDFT_pw", "field_energy");
    double &electronic = *electronic_out;
    double &ionic = *ionic_out;
    electronic = 0.0;
    ionic = 0.0;
    if (field_manager_->gauge() != 0 || !field_manager_->active())
    {
        ModuleBase::timer::end("H_TDDFT_pw", "field_energy");
        return;
    }
    std::vector<double> potential(this->rho_basis_->nrxx, 0.0);
    add_field_pot(potential.data());
    const int density_spins = charge.nspin == 2 ? 2 : 1;
    for (int spin = 0; spin < density_spins; ++spin)
    {
        for (int ir = 0; ir < this->rho_basis_->nrxx; ++ir)
        {
            electronic += charge.rho[spin][ir] * potential[ir];
        }
    }
    Parallel_Reduce::reduce_pool(electronic);
    electronic *= this->ucell_->omega / this->rho_basis_->nxyz;
    const ModuleBase::Vector3<double> &electric = field_manager_->efield_ha();
    for (int type = 0; type < this->ucell_->ntype; ++type)
    {
        const Atom &atoms = this->ucell_->atoms[type];
        for (int atom = 0; atom < atoms.na; ++atom)
        {
            ModuleBase::Vector3<double> position;
            for (int d = 0; d < 3; ++d)
            {
                position[d] = cal_v_space_length_potential(atoms.taud[atom][d]);
            }
            const ModuleBase::Vector3<double> cartesian = position * this->ucell_->latvec;
            ionic -= 2.0 * atoms.ncpp.zv * (electric * cartesian);
        }
    }
    ModuleBase::timer::end("H_TDDFT_pw", "field_energy");
}

void H_TDDFT_pw::cal_v_space_length(std::vector<double> &vext_space, const int direction) const
{
    ModuleBase::TITLE("H_TDDFT_pw", "cal_v_space_length");
    ModuleBase::timer::start("H_TDDFT_pw", "cal_v_space_length");

    for (int ir = 0; ir < this->rho_basis_->nrxx; ++ir)
    {
        const int i = ir / (this->rho_basis_->ny * this->rho_basis_->nplane);
        const int j = ir / this->rho_basis_->nplane - i * this->rho_basis_->ny;
        const int k = ir % this->rho_basis_->nplane + this->rho_basis_->startz_current;
        const double x = static_cast<double>(i) / this->rho_basis_->nx;
        const double y = static_cast<double>(j) / this->rho_basis_->ny;
        const double z = static_cast<double>(k) / this->rho_basis_->nz;

        if (direction == 1)
        {
            vext_space[ir] = cal_v_space_length_potential(x) * this->ucell_->latvec.e11 +
                             cal_v_space_length_potential(y) * this->ucell_->latvec.e21 +
                             cal_v_space_length_potential(z) * this->ucell_->latvec.e31;
        }
        else if (direction == 2)
        {
            vext_space[ir] = cal_v_space_length_potential(x) * this->ucell_->latvec.e12 +
                             cal_v_space_length_potential(y) * this->ucell_->latvec.e22 +
                             cal_v_space_length_potential(z) * this->ucell_->latvec.e32;
        }
        else
        {
            vext_space[ir] = cal_v_space_length_potential(x) * this->ucell_->latvec.e13 +
                             cal_v_space_length_potential(y) * this->ucell_->latvec.e23 +
                             cal_v_space_length_potential(z) * this->ucell_->latvec.e33;
        }
    }

    ModuleBase::timer::end("H_TDDFT_pw", "cal_v_space_length");
}

double H_TDDFT_pw::cal_v_space_length_potential(const double coordinate) const
{
    const double lower_cut = field_manager_->length_cut1();
    const double upper_cut = field_manager_->length_cut2();
    if (lower_cut == 0.0 && upper_cut == 1.0)
    {
        return coordinate * this->ucell_->lat0;
    }
    if (coordinate < lower_cut)
    {
        return -((coordinate - lower_cut) * (upper_cut - lower_cut) / (lower_cut + 1.0 - upper_cut) - lower_cut) *
               this->ucell_->lat0;
    }
    if (coordinate < upper_cut)
    {
        return coordinate * this->ucell_->lat0;
    }
    return -((coordinate - upper_cut) * (upper_cut - lower_cut) / (lower_cut + 1.0 - upper_cut) - upper_cut) *
           this->ucell_->lat0;
}

void H_TDDFT_pw::add_field_force(const UnitCell &cell, ModuleBase::matrix *force) const
{
    // Convert Z * electric from Hartree/Bohr to Ry/Bohr: 1 Hartree = 2 Ry.
    const ModuleBase::Vector3<double> field = field_manager_->efield_ha() * 2.0;
    int atom_index = 0;
    for (int type = 0; type < cell.ntype; ++type)
    {
        for (int atom = 0; atom < cell.atoms[type].na; ++atom)
        {
            for (int direction = 0; direction < 3; ++direction)
            {
                (*force)(atom_index, direction) += field[direction] * cell.atoms[type].ncpp.zv;
            }
            ++atom_index;
        }
    }
}

} // namespace elecstate
