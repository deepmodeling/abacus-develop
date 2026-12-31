#include "pot_mt.h"

#include "mt_kernel.h"
#include "source_base/constants.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"

#include <cmath>
#include <sstream>

namespace elecstate
{
namespace
{
// A Gaussian form factor suppresses ringing from truncating a point ion.
// Its second-moment contribution is removed analytically in update_charge.
const double width = 0.25; // Bohr^2

std::complex<double> ion_factor(const unitcell::AtomData& ion, const ModuleBase::Vector3<double>& g)
{
    const double phase = -(g * ion.position);
    return std::polar(ion.valence_charge, phase);
}
} // namespace

PotMt::PotMt(const ModulePW::PW_Basis* basis, Dimension dimension, int open_axis, Density density)
    : dimension_(dimension), open_axis_(open_axis), density_(density)
{
    rho_basis_ = basis;
    dynamic_mode = true;
}

void PotMt::prepare_screen(const UnitCell& cell)
{
    const ModulePW::PW_Basis& basis = *rho_basis_;
    if (dimension_ == Dimension::molecule)
    {
        if (!unitcell::make_orthogonal_cell(cell.latvec, cell.lat0, 1.0e-10, box_))
        {
            ModuleBase::WARNING_QUIT("PotMt", "mt_0d requires three mutually perpendicular lattice vectors");
        }
        mt::molecular_screen(basis, box_, cell.omega, cell.tpiba, screen_);
    }
    else
    {
        if (!unitcell::make_slab_cell(cell.latvec, cell.lat0, open_axis_, 1.0e-10, slab_))
        {
            ModuleBase::WARNING_QUIT("PotMt", "mt_2d requires the open vector perpendicular to the periodic plane");
        }
        screen_.resize(basis.npw);
        for (int ig = 0; ig < basis.npw; ++ig)
        {
            const ModuleBase::Vector3<double> g = basis.gcar[ig] * cell.tpiba;
            screen_[ig] = mt::slab_screen(g, slab_).value;
        }
    }
}

void PotMt::check_span(const std::vector<ModuleBase::Vector3<double>>& positions,
                       const ModuleBase::Vector3<double>& axis,
                       const double length) const
{
    const double span = unitcell::ionic_arc(positions, axis, length).span;
    if (2.0 * span > length + 1.0e-10)
    {
        std::ostringstream warning;
        warning << "MT requires L >= 2 D_sys along each open direction. L = " << length
                << " Bohr, minimum-image ionic span = " << span
                << " Bohr. Charge support includes the electron tails and can be wider. "
                << "Increase the vacuum to avoid interactions across the cutoff.";
        ModuleBase::WARNING("PotMt", warning.str());
    }
}

void PotMt::prepare_ions(const UnitCell& cell)
{
    if (dimension_ == Dimension::slab && !unitcell::slab_symmetry_valid(cell.symm, open_axis_))
    {
        ModuleBase::WARNING_QUIT("PotMt::prepare_ions",
                                 "MT 2D symmetry must preserve the open axis without fractional translations along it");
    }
    const ModulePW::PW_Basis& basis = *rho_basis_;
    const std::vector<unitcell::AtomData> atoms = unitcell::get_atom_data(cell.atoms, cell.ntype, cell.lat0);
    bool changed = atoms.size() != ions_.size() || ionic_.empty();
    for (size_t i = 0; !changed && i < atoms.size(); ++i)
    {
        const ModuleBase::Vector3<double> displacement = atoms[i].position - ions_[i].position;
        changed = displacement.norm2() != 0.0 || atoms[i].valence_charge != ions_[i].valence_charge;
    }
    if (!changed)
    {
        return;
    }
    ions_ = atoms;
    ionic_charge_ = 0.0;
    std::vector<ModuleBase::Vector3<double>> positions;
    for (const unitcell::AtomData& ion : ions_)
    {
        ionic_charge_ += ion.valence_charge;
        positions.push_back(ion.position);
    }
    if (dimension_ == Dimension::slab)
    {
        check_span(positions, slab_.normal, slab_.length);
    }
    else
    {
        for (int i = 0; i < 3; ++i)
        {
            check_span(positions, box_.axes[i], box_.lengths[i]);
        }
    }
    ionic_.resize(basis.npw);
    for (int ig = 0; ig < basis.npw; ++ig)
    {
        const ModuleBase::Vector3<double> g = basis.gcar[ig] * cell.tpiba;
        const double exponent = -width * g.norm2();
        std::complex<double> structure = 0.0;
        for (const unitcell::AtomData& ion : ions_)
        {
            structure += ion_factor(ion, g);
        }
        ionic_[ig] = structure * std::exp(exponent) / cell.omega;
    }
}

void PotMt::update_charge(const Charge& charge, const UnitCell& cell)
{
    const ModulePW::PW_Basis& basis = *rho_basis_;
    potential_.assign(basis.nrxx, 0.0);
    for (int spin = 0; spin < charge.nspin; ++spin)
    {
        for (int ir = 0; ir < basis.nrxx; ++ir)
        {
            potential_[ir] += charge.rho[spin][ir];
        }
    }
    total_.resize(basis.npw);
    basis.real2recip(potential_.data(), total_.data());
    std::vector<std::complex<double>> electron_g(basis.npw);
    energy_ = 0.0;
    for (int ig = 0; ig < basis.npw; ++ig)
    {
        total_[ig] = ionic_[ig] - total_[ig];
        electron_g[ig] = -screen_[ig] * total_[ig];
        energy_ += 0.5 * mt::multiplicity(basis, ig) * screen_[ig] * std::norm(total_[ig]);
    }
    // Inside the cutoff, Laplacian(K_MT - K_PBC) = -4 pi e^2 / Omega.
    // Convolving each ionic source with exp(width * Laplacian) therefore
    // shifts its potential by a constant. Undo it for all pairs, including
    // the finite image self term. dE/d(rho_e) has the opposite sign.
    const int zero = basis.ig_gge0;
    if (zero >= 0)
    {
        const double shift = ModuleBase::FOUR_PI * ModuleBase::e2 * width * ionic_charge_ / cell.omega;
        electron_g[zero] -= shift;
        energy_ += shift * total_[zero].real();
    }
    energy_ *= cell.omega;
#ifdef __MPI
    Parallel_Reduce::reduce_pool(energy_);
#endif
    basis.recip2real(electron_g.data(), potential_.data());
    // LCAO differentiates the unscaled real-space density through the
    // orbital gradients. Remove the affine density normalization term
    // included in the PW virial, also for the constant potential.
    if (dimension_ == Dimension::slab && density_ == Density::localized)
    {
        electronic_virial_ = 0.0;
        for (int spin = 0; spin < charge.nspin; ++spin)
        {
            for (int ir = 0; ir < basis.nrxx; ++ir)
            {
                electronic_virial_ += charge.rho[spin][ir] * potential_[ir];
            }
        }
        electronic_virial_ *= cell.omega / basis.nxyz;
    }
}

void PotMt::cal_v_eff(const Charge* charge, const UnitCell* cell, ModuleBase::matrix& potential)
{
    ModuleBase::timer::start("PotMt", "cal_v_eff");
    if (screen_.empty())
    {
        prepare_screen(*cell);
    }
    prepare_ions(*cell);
    update_charge(*charge, *cell);
    for (int spin = 0; spin < charge->nspin; ++spin)
    {
        for (int ir = 0; ir < rho_basis_->nrxx; ++ir)
        {
            potential(spin, ir) += potential_[ir];
        }
    }
    ModuleBase::timer::end("PotMt", "cal_v_eff");
}

void PotMt::add_force(const UnitCell& cell, ModuleBase::matrix& force) const
{
    ModuleBase::timer::start("PotMt", "add_force");
    const ModulePW::PW_Basis& basis = *rho_basis_;
    ModuleBase::matrix correction(cell.nat, 3);
    for (int ig = 0; ig < basis.npw; ++ig)
    {
        const ModuleBase::Vector3<double> g = basis.gcar[ig] * cell.tpiba;
        const double exponent = -width * g.norm2();
        const double factor = mt::multiplicity(basis, ig) * screen_[ig] * std::exp(exponent);
        for (int ia = 0; ia < cell.nat; ++ia)
        {
            const std::complex<double> pair = total_[ig] * std::conj(ion_factor(ions_[ia], g));
            for (int i = 0; i < 3; ++i)
            {
                correction(ia, i) += g[i] * factor * pair.imag();
            }
        }
    }
#ifdef __MPI
    const int count = 3 * cell.nat;
    Parallel_Reduce::reduce_pool(correction.c, count);
#endif
    force += correction;
    ModuleBase::timer::end("PotMt", "add_force");
}

void PotMt::correct_stress(ModuleBase::matrix& stress) const
{
    if (dimension_ != Dimension::slab)
    {
        return;
    }
    const ModulePW::PW_Basis& basis = *rho_basis_;
    ModuleBase::matrix derivative(3, 3);
    for (int ig = 0; ig < basis.npw; ++ig)
    {
        const ModuleBase::Vector3<double> g = basis.gcar[ig] * basis.tpiba;
        const ModuleBase::Vector3<double> k = g - slab_.normal * (g * slab_.normal);
        const double dkernel = mt::slab_screen(g, slab_).strain_factor;
        // Affine phases are fixed. Only the Gaussian form factor changes.
        const std::complex<double> cross = std::conj(total_[ig]) * ionic_[ig];
        const double radial = 0.5 * dkernel * std::norm(total_[ig]) + 2.0 * width * screen_[ig] * cross.real();
        const double factor = mt::multiplicity(basis, ig) * radial;
        for (int i = 0; i < 3; ++i)
        {
            for (int j = 0; j < 3; ++j)
            {
                derivative(i, j) += factor * k[i] * k[j];
            }
        }
    }
    double electronic = electronic_virial_;
#ifdef __MPI
    Parallel_Reduce::reduce_pool(derivative.c, 9);
    Parallel_Reduce::reduce_pool(electronic);
#endif
    // Stress = -dE/d(strain)/Omega. E includes the G=0 and width terms.
    for (int i = 0; i < 3; ++i)
    {
        stress(i, i) += (energy_ - electronic) / basis.omega;
    }
    stress -= derivative;
    project_stress(stress);
}

void PotMt::project_stress(ModuleBase::matrix& stress) const
{
    if (dimension_ == Dimension::slab)
    {
        mt::project_stress(slab_.normal, stress);
    }
}
} // namespace elecstate
