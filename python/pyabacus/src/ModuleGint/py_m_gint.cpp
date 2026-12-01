#include "source_basis/module_nao/radial_collection.h"
#include "source_hamilt/module_gint/gint_atom.h"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>

namespace py = pybind11;

namespace
{
// An owned, atom-local Gint evaluator. The full-grid routines also need geometry,
// whereas set_phi and set_phi_dphi take coordinates relative to one centre.
class GridOrbitals
{
  public:
    GridOrbitals(const RadialCollection& collection, int species)
    {
        if (species < 0 || species >= collection.ntype())
        {
            throw py::value_error("species index outside the radial collection");
        }
        const RadialSet& radial = collection(species);
        if (radial.nzeta(0) == 0 || radial.nchi() > 500)
        {
            throw py::value_error("grid orbitals require an s channel and at most 500 radial functions per species");
        }
        atom_.nwl = radial.lmax();
        for (int l = 0; l <= atom_.nwl; ++l)
        {
            const int nzeta = radial.nzeta(l);
            atom_.l_nchi.push_back(nzeta);
            atom_.nw += (2 * l + 1) * nzeta;
            for (int n = 0; n < nzeta; ++n)
            {
                const NumericalRadial& chi = radial.chi(l, n);
                if (!chi.rgrid() || !chi.rvalue() || chi.nr() < 3 || chi.pr() != 0 || chi.rgrid()[0] != 0.0)
                {
                    throw py::value_error("grid orbitals require real-space radial values on a mesh starting at zero");
                }
                const double dr = chi.rgrid()[1];
                const double* r = chi.rgrid();
                if (!std::isfinite(dr) || dr <= 0.0 || chi.rcut() <= 0.0 || chi.rcut() != radial.rcut_max())
                {
                    throw py::value_error("ABACUS grid orbitals must have a common positive cutoff per species");
                }
                for (int ir = 1; ir < chi.nr(); ++ir)
                {
                    const double expected = ir * dr;
                    if (!std::isfinite(r[ir]) || std::abs(r[ir] - expected) > 1e-12 * std::max(1.0, expected))
                    {
                        throw py::value_error("ABACUS grid orbitals require uniformly spaced radial samples");
                    }
                }
            }
        }
        atom_.set_index();
        // Only the real-space spline tables are used by GintAtom. The legacy
        // conversion also builds a k table; three is its minimum legal odd mesh.
        radial.to_numerical_orbital(orb_, 3, 0.01, false, false);
        const ModuleGint::Vec3i zero_index;
        const ModuleGint::Vec3d origin;
        evaluator_.reset(new ModuleGint::GintAtom(&atom_, species, 0, 0, zero_index, zero_index, origin, &orb_, nullptr));
    }

    int size() const { return atom_.nw; }
    double cutoff() const { return orb_.getRcut(); }

    py::tuple evaluate(py::array_t<double, py::array::c_style | py::array::forcecast> offsets, bool gradients) const
    {
        if (offsets.ndim() != 2 || offsets.shape(1) != 3)
        {
            throw py::value_error("offsets must have shape (npoints, 3)");
        }
        const py::ssize_t npoints = offsets.shape(0);
        if (npoints > std::numeric_limits<int>::max() / atom_.nw)
        {
            throw py::value_error("grid block exceeds the Gint indexing range");
        }
        const double* data = offsets.data();
        std::vector<ModuleGint::Vec3d> coords;
        coords.reserve(npoints);
        for (py::ssize_t i = 0; i < npoints; ++i)
        {
            const double x = data[3 * i];
            const double y = data[3 * i + 1];
            const double z = data[3 * i + 2];
            if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
            {
                throw py::value_error("offsets must be finite");
            }
            coords.emplace_back(x, y, z);
        }
        const std::vector<py::ssize_t> shape = {npoints, atom_.nw};
        py::array_t<double> values(shape);
        evaluator_->set_phi(coords, atom_.nw, values.mutable_data());
        if (!gradients)
        {
            return py::make_tuple(values, py::none());
        }
        const std::vector<py::ssize_t> grad_shape = {3, npoints, atom_.nw};
        py::array_t<double> grad(grad_shape);
        const py::ssize_t plane = npoints * atom_.nw;
        double* x = grad.mutable_data();
        double* y = x + plane;
        double* z = y + plane;
        // Match production's potential/density values (set_phi) and derivative
        // convention (set_phi_dphi). Their radial interpolation differs slightly.
        evaluator_->set_phi_dphi<double>(coords, atom_.nw, nullptr, x, y, z);
        return py::make_tuple(values, grad);
    }

  private:
    Atom atom_;
    Numerical_Orbital orb_;
    std::unique_ptr<ModuleGint::GintAtom> evaluator_;
};
} // namespace

PYBIND11_MODULE(_gint_pack, m)
{
    py::class_<GridOrbitals>(m, "_GridOrbitals")
        .def(py::init<const RadialCollection&, int>())
        .def_property_readonly("size", &GridOrbitals::size)
        .def_property_readonly("cutoff", &GridOrbitals::cutoff)
        .def("evaluate", &GridOrbitals::evaluate);
}
