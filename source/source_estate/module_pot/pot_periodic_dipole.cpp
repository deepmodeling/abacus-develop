#include "source_estate/module_pot/pot_periodic_dipole.h"

#include "source_base/constants.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"

#include <cmath>
#include <complex>

namespace elecstate
{
namespace
{

// Fourier coefficient of the electronic potential (Ry per e*Bohr).
std::complex<double> dipole_coefficient(
    const PeriodicDipole &source,
    int axis,
    const UnitCell &cell,
    const ModulePW::PW_Basis &basis,
    int ig)
{
    const ModuleBase::Vector3<double> &n = basis.gdirect[ig];
    // Suppress G=0 and unpaired Nyquist planes on even meshes.
    if (basis.gg[ig] == 0.0 || 2 * std::abs(n.x) == basis.nx || 2 * std::abs(n.y) == basis.ny ||
        2 * std::abs(n.z) == basis.nz)
    {
        return {};
    }
    const ModuleBase::Vector3<double> g = basis.gcar[ig] * cell.tpiba;
    const double g2 = basis.gg[ig] * cell.tpiba2;
    const double phase = g * source.position;
    const double exponent = -0.5 * source.width * source.width * g2;
    const double scale = 2.0 * ModuleBase::FOUR_PI * g[axis] * std::exp(exponent) / (cell.omega * g2);
    return {scale * std::sin(phase), scale * std::cos(phase)};
}

} // namespace

PeriodicDipoleGrid::PeriodicDipoleGrid(
    const ModulePW::PW_Basis &basis, const UnitCell &cell, const TDFieldManager &fields)
{
    dv_ = cell.omega / basis.nxyz;
    gdirect_.resize(basis.npw);
    gcart_.resize(basis.npw);
    weights_.resize(basis.npw);
    const int half_axis = basis.xprime ? 0 : 1;
    for (int ig = 0; ig < basis.npw; ++ig)
    {
        gdirect_[ig] = basis.gdirect[ig];
        gcart_[ig] = basis.gcar[ig] * cell.tpiba;
        weights_[ig] = basis.gamma_only && basis.gdirect[ig][half_axis] != 0.0 ? 2.0 : 1.0;
    }
    const std::vector<TDField> &sources = fields.fields();
    dipole_space_.resize(sources.size());
    dipole_g_.resize(sources.size());
    for (std::size_t i = 0; i < sources.size(); ++i)
    {
        const PeriodicDipole &source = *sources[i].periodic_dipole();
        const int axis = sources[i].direction();
        std::vector<std::complex<double>> &coefficients = dipole_g_[i];
        coefficients.resize(basis.npw);
        for (int ig = 0; ig < basis.npw; ++ig)
        {
            coefficients[ig] = dipole_coefficient(source, axis, cell, basis, ig);
        }
        dipole_space_[i].resize(basis.nrxx);
        basis.recip2real(coefficients.data(), dipole_space_[i].data());
    }
}

void PeriodicDipoleGrid::add_to(double *potential, const std::vector<double> &moments) const
{
    for (std::size_t i = 0; i < moments.size(); ++i)
    {
        for (std::size_t ir = 0; ir < dipole_space_[i].size(); ++ir)
        {
            potential[ir] += moments[i] * dipole_space_[i][ir];
        }
    }
}

double PeriodicDipoleGrid::elec_energy(const Charge &charge, const std::vector<double> &moments) const
{
    double energy = 0.0;
    const int density_spins = charge.nspin == 2 ? 2 : 1;
    for (std::size_t i = 0; i < moments.size(); ++i)
    {
        double integral = 0.0;
        for (int spin = 0; spin < density_spins; ++spin)
        {
            for (std::size_t ir = 0; ir < dipole_space_[i].size(); ++ir)
            {
                integral += charge.rho[spin][ir] * dipole_space_[i][ir];
            }
        }
        energy += moments[i] * integral;
    }
#ifdef __MPI
    Parallel_Reduce::reduce_pool(energy);
#endif
    return energy * dv_;
}

double PeriodicDipoleGrid::ion_coupling(
    const UnitCell &cell, const std::vector<double> &moments, ModuleBase::matrix *force) const
{
    double energy = 0.0;
    const int count = force != nullptr ? 3 * cell.nat : 0;
    std::vector<double> gradients(count, 0.0);
    for (std::size_t ig = 0; ig < gdirect_.size(); ++ig)
    {
        std::complex<double> coefficient{0.0, 0.0};
        for (std::size_t i = 0; i < moments.size(); ++i)
        {
            coefficient += moments[i] * dipole_g_[i][ig];
        }
        coefficient *= weights_[ig];
        int iat = 0;
        for (int it = 0; it < cell.ntype; ++it)
        {
            const Atom &atoms = cell.atoms[it];
            for (int ia = 0; ia < atoms.na; ++ia, ++iat)
            {
                const double phase = ModuleBase::TWO_PI * (gdirect_[ig] * atoms.taud[ia]);
                const double cosine = std::cos(phase);
                const double sine = std::sin(phase);
                energy -= atoms.ncpp.zv * (coefficient.real() * cosine - coefficient.imag() * sine);
                if (force != nullptr)
                {
                    // The positive ion feels +Z grad(V_e), in Ry/Bohr.
                    const double derivative =
                        -atoms.ncpp.zv * (coefficient.real() * sine + coefficient.imag() * cosine);
                    for (int d = 0; d < 3; ++d)
                    {
                        gradients[3 * iat + d] += derivative * gcart_[ig][d];
                    }
                }
            }
        }
    }
#ifdef __MPI
    Parallel_Reduce::reduce_pool(energy);
#endif
    if (force != nullptr)
    {
#ifdef __MPI
        Parallel_Reduce::reduce_pool(gradients.data(), count);
#endif
        for (int ia = 0; ia < cell.nat; ++ia)
        {
            for (int d = 0; d < 3; ++d)
            {
                (*force)(ia, d) += gradients[3 * ia + d];
            }
        }
    }
    return energy;
}

PotPeriodicDipole::PotPeriodicDipole(
    const UnitCell &cell, const std::shared_ptr<const PeriodicDipoleGrid> &grid,
    const std::shared_ptr<TDFieldManager> &fields)
    : cell_(cell), fields_(fields), grid_(grid)
{
    fixed_mode = true;
}

void PotPeriodicDipole::cal_fixed_v(double *potential)
{
    if (fields_->active())
    {
        const std::vector<double> &moments = fields_->field_vals_ha();
        grid_->add_to(potential, moments);
    }
}

void PotPeriodicDipole::field_energy(const Charge &charge, double *electronic, double *ionic) const
{
    ModuleBase::timer::start("PotPeriodicDipole", "field_energy");
    *electronic = 0.0;
    *ionic = 0.0;
    if (fields_->active())
    {
        const std::vector<double> &moments = fields_->field_vals_ha();
        *electronic = grid_->elec_energy(charge, moments);
        *ionic = grid_->ion_coupling(cell_, moments, nullptr);
    }
    ModuleBase::timer::end("PotPeriodicDipole", "field_energy");
}

void PotPeriodicDipole::add_field_force(const UnitCell &cell, ModuleBase::matrix *force) const
{
    ModuleBase::timer::start("PotPeriodicDipole", "add_field_force");
    if (fields_->active())
    {
        const std::vector<double> &moments = fields_->field_vals_ha();
        grid_->ion_coupling(cell, moments, force);
    }
    ModuleBase::timer::end("PotPeriodicDipole", "add_field_force");
}

} // namespace elecstate
