#include "native_grid.h"
#include "source_pw/module_pwdft/local_potential.h"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <cmath>
#include <limits>
#include <vector>

namespace py = pybind11;

namespace
{
using pyabacus::NativeGrid;
using RealArray = py::array_t<double, py::array::c_style | py::array::forcecast>;

py::array_t<double> local_form_factors(
    const RealArray &r,
    const RealArray &rab,
    const RealArray &vloc,
    double charge,
    const RealArray &g2,
    double volume)
{
    if (r.ndim() != 1 || r.size() < 3 || r.size() % 2 == 0 || r.size() > std::numeric_limits<int>::max() ||
        rab.ndim() != 1 || vloc.ndim() != 1 || rab.size() != r.size() || vloc.size() != r.size() || g2.ndim() != 1 ||
        g2.size() == 0 || g2.size() > std::numeric_limits<int>::max())
    {
        throw py::value_error("expected an odd radial mesh and a nonempty list of squared shells");
    }
    const bool starts_at_zero = g2.data()[0] == 0.0;
    const int nshell = static_cast<int>(g2.size());
    const int msh = static_cast<int>(r.size());
    const pw::ReciprocalShells shells{nshell, g2.data(), 1.0, starts_at_zero};
    py::array_t<double> output(nshell);
    {
        py::gil_scoped_release release;
        pw::vloc_of_g(msh, rab.data(), r.data(), vloc.data(), charge, shells, volume, output.mutable_data());
    }
    return output;
}

std::unique_ptr<NativeGrid> make_grid(
    const std::array<double, 9> &lattice,
    const RealArray &fractional_positions,
    const std::vector<int> &species,
    const RadialCollection &orbitals,
    const std::array<int, 3> &mesh,
    bool use_gpu,
    const std::array<int, 3> &origin,
    const std::array<int, 3> &extent)
{
    if (fractional_positions.ndim() != 2 || fractional_positions.shape(1) != 3)
    {
        throw py::value_error("positions must have shape (natoms, 3)");
    }
    const py::ssize_t nat = fractional_positions.shape(0);
    const double *coords = fractional_positions.data();
    std::vector<ModuleGint::Vec3d> sites;
    sites.reserve(nat);
    for (py::ssize_t i = 0; i < nat; ++i)
    {
        sites.emplace_back(coords[0], coords[1], coords[2]);
        coords += 3;
    }
    return std::unique_ptr<NativeGrid>(new NativeGrid(lattice, sites, species, orbitals, mesh, use_gpu, origin, extent));
}

py::tuple layout(const NativeGrid &grid)
{
    const std::vector<pyabacus::GridBlock> &blocks = grid.blocks();
    py::tuple result(blocks.size());
    for (std::size_t i = 0; i < blocks.size(); ++i)
    {
        const pyabacus::GridBlock &block = blocks[i];
        const ModuleGint::Vec3i &r = block.translation;
        const py::tuple translation = py::make_tuple(r.x, r.y, r.z);
        result[i] = py::make_tuple(block.i, block.j, translation, block.offset, block.rows, block.cols);
    }
    return result;
}

void check_field(const NativeGrid &grid, const RealArray &field, int leading_axes)
{
    const std::array<int, 3> &mesh = grid.mesh();
    if (field.ndim() != leading_axes + 3 || field.shape(leading_axes) != mesh[0]
        || field.shape(leading_axes + 1) != mesh[1] || field.shape(leading_axes + 2) != mesh[2])
    {
        throw py::value_error("potential must have the grid mesh shape");
    }
}

py::array_t<double> cal_gint_vl(NativeGrid &grid, const RealArray &field, bool gamma)
{
    check_field(grid, field, 0);
    if (gamma)
    {
        const int n = grid.nao();
        py::array_t<double> values({n, n});
        grid.gamma_vl(field.data(), values.mutable_data());
        return values;
    }
    py::array_t<double> values(grid.size());
    grid.vl(field.data(), values.mutable_data());
    return values;
}

py::array_t<double> cal_gint_rho(
    NativeGrid &grid,
    const RealArray &values,
    bool symmetric,
    bool gamma)
{
    const std::array<int, 3> &mesh = grid.mesh();
    py::array_t<double> result({mesh[0], mesh[1], mesh[2]});
    if (gamma)
    {
        const int n = grid.nao();
        if (values.ndim() != 2 || values.shape(0) != n || values.shape(1) != n)
        {
            throw py::value_error("Gamma density matrix must have shape (nao, nao)");
        }
        grid.gamma_rho(values.data(), result.mutable_data(), symmetric);
    }
    else
    {
        if (values.ndim() != 1 || static_cast<std::size_t>(values.size()) != grid.size())
        {
            throw py::value_error("density matrix must have the packed grid layout shape");
        }
        grid.rho(values.data(), result.mutable_data(), symmetric);
    }
    return result;
}

py::array_t<double> cal_gint_dvlocal(const NativeGrid &grid, const RealArray &field)
{
    check_field(grid, field, 0);
    const std::vector<py::ssize_t> shape = {3, static_cast<py::ssize_t>(grid.size())};
    py::array_t<double> values(shape);
    grid.dvlocal(field.data(), values.mutable_data());
    return values;
}

py::array_t<double> cal_gint_fvl(NativeGrid &grid, const RealArray &field, const RealArray &values)
{
    check_field(grid, field, 1);
    const py::ssize_t nspin = field.shape(0);
    if (nspin != 1 && nspin != 2)
    {
        throw py::value_error("local forces require one or two spin channels");
    }
    if (values.ndim() != 2 || values.shape(0) != nspin || static_cast<std::size_t>(values.shape(1)) != grid.size())
    {
        throw py::value_error("density matrix must have matching (spin, packed size) shape");
    }
    const int nat = grid.nat();
    py::array_t<double> forces({nat, 3});
    grid.fvl(field.data(), values.data(), static_cast<int>(nspin), forces.mutable_data());
    return forces;
}

py::tuple sampling_images(const py::object &owner)
{
    const NativeGrid &grid = owner.cast<const NativeGrid &>();
    const NativeGrid::ImageMap images = grid.sampling_images();
    py::tuple result(images.size());
    std::size_t pos = 0;
    for (const NativeGrid::ImageMap::value_type &entry : images)
    {
        const ModuleGint::Vec3i &r = entry.first.second;
        const py::tuple translation = py::make_tuple(r.x, r.y, r.z);
        const py::object atom = py::cast(entry.second, py::return_value_policy::reference_internal, owner);
        result[pos++] = py::make_tuple(entry.first.first, translation, atom);
    }
    return result;
}

py::tuple evaluate(
    const ModuleGint::GintAtom &atom,
    const RealArray &offsets,
    bool gradients)
{
    if (offsets.ndim() != 2 || offsets.shape(1) != 3)
    {
        throw py::value_error("offsets must have shape (npoints, 3)");
    }
    const py::ssize_t npoints = offsets.shape(0);
    const int nw = atom.get_nw();
    if (npoints > std::numeric_limits<int>::max() / nw)
    {
        throw py::value_error("grid block exceeds the Gint indexing range");
    }
    const double *data = offsets.data();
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
    const std::vector<py::ssize_t> shape = {npoints, nw};
    py::array_t<double> values(shape);
    atom.set_phi(coords, nw, values.mutable_data());
    if (!gradients)
    {
        return py::make_tuple(values, py::none());
    }
    const std::vector<py::ssize_t> grad_shape = {3, npoints, nw};
    py::array_t<double> grad(grad_shape);
    const py::ssize_t plane = npoints * nw;
    double *x = grad.mutable_data();
    double *y = x + plane;
    double *z = y + plane;
    // Match production's potential/density values (set_phi) and derivative
    // convention (set_phi_dphi). Their radial interpolation differs slightly.
    atom.set_phi_dphi<double>(coords, nw, nullptr, x, y, z);
    return py::make_tuple(values, grad);
}

} // namespace

PYBIND11_MODULE(_gint_pack, m)
{
    m.def("_local_form_factors", &local_form_factors);
    m.def("cuda_available", &pyabacus::gint_cuda_available);
    py::class_<ModuleGint::GintAtom>(m, "_OrbitalImage")
        .def_property_readonly("cutoff", &ModuleGint::GintAtom::get_rcut)
        .def("evaluate", &evaluate);
    py::class_<NativeGrid>(m, "_NativeGrid")
        .def(py::init(&make_grid))
        .def_property_readonly("size", &NativeGrid::size)
        .def_property_readonly("layout", &layout)
        .def("sampled_blocks", &NativeGrid::sampled_blocks)
        .def_property_readonly("ao_offsets", &NativeGrid::ao_offsets)
        .def("sampling_images", &sampling_images)
        .def("cal_gint_vl", &cal_gint_vl)
        .def("cal_gint_rho", &cal_gint_rho)
        .def("cal_gint_dvlocal", &cal_gint_dvlocal)
        .def("cal_gint_fvl", &cal_gint_fvl);
}
