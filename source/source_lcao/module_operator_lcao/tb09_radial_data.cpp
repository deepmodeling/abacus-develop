#include "tb09_radial_data.h"

#include "source_base/constants.h"
#include "source_base/module_math/math_integral.h"
#include "source_base/ylm.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/unitcell.h"
#include "source_io/module_parameter/tb09_augmentation_mode.h"
#include "tb09_spin_symmetry.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <numeric>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace hamilt
{
namespace tb09
{
namespace
{
using Vec = ModuleBase::Vector3<double>;
using Wave = std::array<double, 3>;   // radial value, derivative, and full spherical Laplacian factor
using Fields = std::array<double, 4>; // n, radial derivative of n, Laplacian of n, tau
struct RadialPoint
{
    double radius;
    double weight;
    std::array<Fields, 2> core;
    std::array<std::vector<Wave>, 2> waves;
};

std::string fingerprint(const std::string &path)
{
    std::ifstream input(path, std::ios::binary);
    if (!input)
    {
        throw std::runtime_error("Cannot read " + path);
    }
    std::uint64_t hash = 14695981039346656037ULL;
    char byte;
    while (input.get(byte))
    {
        hash ^= static_cast<unsigned char>(byte);
        hash *= 1099511628211ULL;
    }
    if (!input.eof() || input.bad())
    {
        throw std::runtime_error("Failed reading " + path);
    }
    std::ostringstream out;
    out << std::hex << hash;
    const std::string value = out.str();
    return std::string(16 - value.size(), '0') + value;
}

double read_number(std::istream &input, const std::string &path)
{
    double value;
    if (!(input >> value) || !std::isfinite(value))
    {
        throw std::runtime_error("Invalid radial numeric data in " + path);
    }
    return value;
}

void make_spheres(const std::vector<RadialPoint> &radial, ElementData &data, int axes)
{
    const int lmax = *std::max_element(data.l.begin(), data.l.end());
    const int polar_count = std::max(10, 2 * lmax + 5);
    const int azimuth_count = 2 * polar_count;
    const int harmonics = (lmax + 1) * (lmax + 1);
    std::vector<double> polar(polar_count);
    std::vector<double> weights(polar_count);
    ModuleBase::Integral::Gauss_Legendre_grid_and_weight(polar_count, polar.data(), weights.data());
    const double azimuth_step = ModuleBase::TWO_PI / azimuth_count;
    std::vector<double> ylm(harmonics);
    std::vector<double> d_ylm(3 * harmonics);
    const std::size_t count = radial.size() * polar_count * azimuth_count * axes;
    for (Sphere &sphere : data.spheres)
    {
        sphere.core.reserve(count);
        sphere.phi.reserve(count * data.nproj);
        sphere.grad.reserve(count * data.nproj);
        sphere.lapl.reserve(count * data.nproj);
    }
    for (int ip = 0; ip < polar_count; ++ip)
    {
        const double costheta = polar[ip];
        const double sintheta = std::sqrt(1 - costheta * costheta);
        for (int ia = 0; ia < azimuth_count; ++ia)
        {
            const double azimuth = azimuth_step * ia;
            const Vec basis(sintheta * std::cos(azimuth), sintheta * std::sin(azimuth), costheta);
            // Completing the product rule over the cyclic axes restores cubic-point-group
            // invariance of the quadrature, without imposing any symmetry on the density.
            for (int ax = 0; ax < axes; ++ax)
            {
                const Vec direction(basis[ax], basis[(ax + 1) % 3], basis[(ax + 2) % 3]);
                ModuleBase::Ylm::grad_rl_sph_harm(
                    lmax, direction.x, direction.y, direction.z, ylm.data(), d_ylm.data());
                const double angular_weight = weights[ip] * azimuth_step / axes;
                for (const RadialPoint &point : radial)
                {
                    for (int part = 0; part < 2; ++part)
                    {
                        Sphere &sphere = data.spheres[part];
                        const Fields &core = point.core[part];
                        const double weight = point.weight * angular_weight;
                        sphere.core.push_back({weight, core[0], direction * core[1], core[2], core[3]});
                        for (std::size_t p = 0; p < data.l.size(); ++p)
                        {
                            const int l = data.l[p];
                            const Wave &wave = point.waves[part][p];
                            for (int m = 0; m < 2 * l + 1; ++m)
                            {
                                const int k = l * l + m;
                                const double y = ylm[k];
                                const Vec grad_solid(d_ylm[3 * k], d_ylm[3 * k + 1], d_ylm[3 * k + 2]);
                                const Vec grad_surface = grad_solid - direction * (l * y);
                                sphere.phi.push_back(wave[0] * y);
                                sphere.grad.push_back(
                                    direction * (wave[1] * y) + grad_surface * (wave[0] / point.radius));
                                sphere.lapl.push_back(wave[2] * y);
                            }
                        }
                    }
                }
            }
        }
    }
}

std::vector<int> read_projector_map(
    std::istream &input,
    int count,
    std::vector<bool> &used,
    const std::string &path)
{
    std::vector<int> map(count);
    for (int &index : map)
    {
        if (!(input >> index) || index < 0 || index >= static_cast<int>(used.size()) || used[index])
        {
            throw std::runtime_error("Invalid or repeated XC projector in " + path);
        }
        used[index] = true;
    }
    return map;
}
int wrap(int i, int period)
{
    const int remainder = i % period;
    return remainder < 0 ? remainder + period : remainder;
}
} // namespace

std::string pseudo_path(const std::string &dir, const std::string &file)
{
    if (dir.empty() || (!file.empty() && file[0] == '/'))
    {
        return file;
    }
    return dir + (dir.back() == '/' ? "" : "/") + file;
}

ElementData read_element(
    const std::string &pseudo,
    const Atom &atom,
    const std::string &mode,
    std::ostream &log)
{
    const std::string path = pseudo + ".tb09";
    std::ifstream input(path);
    std::string magic;
    std::string hash;
    std::string element;
    int projectors;
    int smooth_points;
    int radial_points;
    input >> magic >> hash >> element >> projectors >> smooth_points >> radial_points;
    const bool native_scalar = magic == "ABACUS_TB09_NC_V1";
    const bool dual_map = magic == "ABACUS_TB09_NC_SPIN_V3" || magic == "ABACUS_TB09_NC_SCALAR_V3";
    const bool spin_table = magic == "ABACUS_TB09_NC_SPIN_V2" || magic == "ABACUS_TB09_NC_SPIN_V3";
    const bool mapped = dual_map || spin_table || magic == "ABACUS_TB09_NC_SCALAR_V2";
    if (!input || (!native_scalar && !mapped) || element != atom.ncpp.psd || projectors <= 0 ||
        projectors > atom.ncpp.nbeta || smooth_points < 2 || radial_points < 2 || !atom.ncpp.nlcc)
    {
        throw std::runtime_error("Missing or incompatible NC/TB09 dataset " + path);
    }
    if (hash != fingerprint(pseudo))
    {
        throw std::runtime_error("UPF does not match its TB09 dataset " + path);
    }
    ElementData data;
    // snap() groups ket functions by l. Equal-l projectors retain their UPF order (zeta).
    std::vector<int> ket_order(atom.ncpp.nbeta);
    std::iota(ket_order.begin(), ket_order.end(), 0);
    std::stable_sort(ket_order.begin(), ket_order.end(), [&atom](int lhs, int rhs) {
        return atom.ncpp.lll[lhs] < atom.ncpp.lll[rhs];
    });
    std::vector<int> starts(atom.ncpp.nbeta);
    for (int j : ket_order)
    {
        starts[j] = data.raw_harmonics;
        data.raw_harmonics += 2 * atom.ncpp.lll[j] + 1;
    }
    std::vector<int> atomic(projectors);
    std::vector<int> fitted;
    if (native_scalar)
    {
        if (projectors != atom.ncpp.nbeta || atom.ncpp.has_so)
        {
            throw std::runtime_error("Expected scalar NC/TB09 data in " + path);
        }
        for (int j = 0; j < projectors; ++j)
        {
            atomic[j] = j;
        }
    }
    else
    {
        int raw;
        if (!(input >> raw) || raw != atom.ncpp.nbeta || atom.ncpp.has_so != spin_table)
        {
            throw std::runtime_error("Incompatible XC projector table in " + path);
        }
        std::vector<bool> used(raw, false);
        atomic = read_projector_map(input, projectors, used, path);
        if (dual_map)
        {
            fitted = read_projector_map(input, projectors, used, path);
            for (const int index : fitted)
            {
                for (int k = 0; k < raw; ++k)
                {
                    if (atom.ncpp.dion(index, k) != 0.0 || atom.ncpp.dion(k, index) != 0.0)
                    {
                        throw std::runtime_error("Fitted XC projector carries ionic strength in " + path);
                    }
                }
            }
        }
    }
    if (!dual_map && (mode == "fit" || (mode == "atom" && !native_scalar)))
    {
        throw std::runtime_error(
            "Explicit projector selection needs a dual-map dataset here. "
            "Run prepare_sphere_projectors.py on the original matched atomic pair for " +
            element);
    }
    const std::vector<int> &selected = mode == "fit" ? fitted : atomic;
    for (int p = 0; p < projectors; ++p)
    {
        int l;
        if (!(input >> l) || l < 0 || l != atom.ncpp.lll[atomic[p]] || (dual_map && l != atom.ncpp.lll[fitted[p]]))
        {
            throw std::runtime_error("Incompatible projector angular momenta in " + path);
        }
        for (int m = 0; m < 2 * l + 1; ++m)
        {
            data.beta_harmonics.push_back(starts[selected[p]] + m);
        }
        data.l.push_back(l);
        data.nproj += 2 * l + 1;
    }
    for (int i = 0; i < smooth_points; ++i)
    {
        const double r = read_number(input, path);
        const double tau = read_number(input, path);
        if (tau < 0 || (i == 0 && r != 0) || (i > 0 && r <= data.radii.back()))
        {
            throw std::runtime_error("Invalid smooth core profile in " + path);
        }
        data.radii.push_back(r);
        data.tau.push_back(tau);
    }
    if (TB09::has_one_center(mode))
    {
        const std::string map_label = (mode == "fit" ? "fit" : (dual_map || native_scalar ? "atom" : "legacy"));
        log << " TB09 XC projectors " << element << " = " << map_label << " (UPF indices, zero based)";
        for (const int index : selected)
        {
            log << ' ' << index;
        }
        log << '\n';
        std::vector<RadialPoint> points;
        for (int i = 0; i < radial_points; ++i)
        {
            RadialPoint point;
            point.radius = read_number(input, path);
            point.weight = read_number(input, path);
            if (point.radius <= 0 || point.weight <= 0 || (i > 0 && point.radius <= points.back().radius))
            {
                throw std::runtime_error("Invalid radial quadrature in " + path);
            }
            for (Fields &fields : point.core)
            {
                for (double &field : fields)
                {
                    field = read_number(input, path);
                }
                if (fields[0] < 0 || fields[3] < 0)
                {
                    throw std::runtime_error("Invalid core density on the sphere in " + path);
                }
            }
            for (int p = 0; p < projectors; ++p)
            {
                for (std::vector<Wave> &waves : point.waves)
                {
                    Wave wave;
                    for (double &field : wave)
                    {
                        field = read_number(input, path);
                    }
                    waves.push_back(wave);
                }
            }
            points.push_back(std::move(point));
        }
        const char *setting = std::getenv("TB09_SPHERE_AXES");
        const std::string axes = setting ? setting : "1";
        if (axes != "1" && axes != "3")
        {
            throw std::runtime_error("TB09_SPHERE_AXES accepts 1 (V4) or 3 (cyclic average)");
        }
        const int axis_count = axes == "3" ? 3 : 1;
        make_spheres(points, data, axis_count);
        log << " TB09 angular quadrature axes = " << axes << '\n';
    }
    const std::string message = " TB09 NC augmentation read " + path;
    std::cout << message << '\n';
    log << message << '\n';
    return data;
}

void add_core_tau(
    const UnitCell &cell,
    const ModulePW::PW_Basis &grid,
    const Vec &center,
    const ElementData &element,
    std::vector<double> &field)
{
    const double cutoff = element.radii.back();
    const ModuleBase::Matrix3 reciprocal = cell.latvec.Inverse();
    const Vec a(reciprocal.e11, reciprocal.e21, reciprocal.e31);
    const Vec b(reciprocal.e12, reciprocal.e22, reciprocal.e32);
    const Vec c(reciprocal.e13, reciprocal.e23, reciprocal.e33);
    const Vec extent(a.norm() * cutoff / cell.lat0, b.norm() * cutoff / cell.lat0, c.norm() * cutoff / cell.lat0);
    const std::array<int, 3> mesh = {{grid.nx, grid.ny, grid.nz}};
    std::array<int, 3> start;
    std::array<int, 3> stop;
    for (int i = 0; i < 3; ++i)
    {
        start[i] = std::ceil((center[i] - extent[i]) * mesh[i]);
        stop[i] = std::floor((center[i] + extent[i]) * mesh[i]);
    }
    for (int iz = start[2]; iz <= stop[2]; ++iz)
    {
        const int local_z = wrap(iz, grid.nz) - grid.startz_current;
        if (local_z < 0 || local_z >= grid.nplane)
        {
            continue;
        }
        for (int ix = start[0]; ix <= stop[0]; ++ix)
        {
            const int gx = wrap(ix, grid.nx);
            for (int iy = start[1]; iy <= stop[1]; ++iy)
            {
                const Vec frac(double(ix) / grid.nx, double(iy) / grid.ny, double(iz) / grid.nz);
                const Vec cart = (frac - center) * cell.latvec;
                const double radius = cart.norm() * cell.lat0;
                if (radius >= cutoff)
                {
                    continue;
                }
                const std::vector<double>::const_iterator upper =
                    std::upper_bound(element.radii.begin(), element.radii.end(), radius);
                const std::ptrdiff_t i = upper - element.radii.begin() - 1;
                const double t = (radius - element.radii[i]) / (element.radii[i + 1] - element.radii[i]);
                const double tau = element.tau[i] + t * (element.tau[i + 1] - element.tau[i]);
                const int gy = wrap(iy, grid.ny);
                field[(gx * grid.ny + gy) * grid.nplane + local_z] += tau;
            }
        }
    }
}
} // namespace tb09
} // namespace hamilt
