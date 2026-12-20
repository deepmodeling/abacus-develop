#include "tb09_augmentation.h"
#include "source_io/module_parameter/tb09_augmentation_mode.h"
#include "tb09_sphere.h"
#include "tb09_spin_projectors.h"

#include "source_base/constants.h"
#include "source_base/math_integral.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/parallel_comm.h"
#include "source_base/parallel_common.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/ylm.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/charge.h"
#include "source_estate/module_charge/chg_mix.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "tb09_blas_matrix.h"
#include "tb09_spin_symmetry.h"
#include <cstddef>
#include <limits>
#include <vector>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace hamilt
{
namespace
{
using Vec = ModuleBase::Vector3<double>;
using Wave = std::array<double, 3>;   // radial value, derivative, and full spherical Laplacian factor
using Fields = std::array<double, 4>; // n, radial derivative of n, Laplacian of n, tau
using tb09::ElementData;
using tb09::multiply;
using tb09::Neighbor;
using tb09::PairEntry;
using tb09::Site;
using tb09::Sphere;
using tb09::Tb09SiteOperation;

struct RadialPoint
{
    double radius;
    double weight;
    std::array<Fields, 2> core;
    std::array<std::vector<Wave>, 2> waves;
};

std::string pseudo_path(const std::string &dir, const std::string &file)
{
    if (dir.empty() || (!file.empty() && file[0] == '/'))
    {
        return file;
    }
    return dir + (dir.back() == '/' ? "" : "/") + file;
}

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
    std::vector<int> starts(atom.ncpp.nbeta);
    for (int j = 0; j < atom.ncpp.nbeta; ++j)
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
        make_spheres(points, data, axes == "3" ? 3 : 1);
        log << " TB09 angular quadrature axes = " << axes << '\n';
    }
    const std::string message = " TB09 NC augmentation read " + path;
    std::cout << message << '\n';
    log << message << '\n';
    return data;
}

int wrap(int i, int period)
{
    const int remainder = i % period;
    return remainder < 0 ? remainder + period : remainder;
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

Neighbor make_neighbor(
    const UnitCell &cell,
    const Parallel_Orbitals &orbitals,
    const TwoCenterIntegrator &integrator,
    const AdjacentAtomInfo &nearby,
    int neighbor,
    int center,
    int type,
    const ElementData &element)
{
    const int near_type = nearby.ntype[neighbor];
    const int near_atom = cell.itia2iat(near_type, nearby.natom[neighbor]);
    const Atom &atom = cell.atoms[near_type];
    const Vec delta = (cell.get_tau(center) - nearby.adjacent_tau[neighbor]) * cell.lat0;
    Neighbor out{near_atom, nearby.box[neighbor], {}, {}, {}, {}};
    const int npol = cell.get_npol();
    const std::vector<int> &row = orbitals.get_indexes_row(near_atom);
    const std::vector<int> &col = orbitals.get_indexes_col(near_atom);
    std::vector<int> indexes = row;
    indexes.insert(indexes.end(), col.begin(), col.end());
    for (int &slot : indexes)
    {
        slot /= npol;
    }
    std::sort(indexes.begin(), indexes.end());
    indexes.erase(std::unique(indexes.begin(), indexes.end()), indexes.end());
    std::vector<std::vector<double>> overlaps(atom.nw);
    for (const int ao : indexes)
    {
        std::vector<std::vector<double>> values;
        const int m = atom.iw2m[ao];
        const int signed_m = m % 2 == 0 ? -m / 2 : (m + 1) / 2;
        integrator.snap(near_type, atom.iw2l[ao], atom.iw2n[ao], signed_m, type, delta, false, values);
        if (values.empty() || values[0].size() != static_cast<std::size_t>(element.raw_harmonics))
        {
            throw std::runtime_error("LCAO and TB09 projector dimensions disagree");
        }
        for (int j : element.beta_harmonics)
        {
            overlaps[ao].push_back(values[0][j]);
        }
    }
    for (const int ao : row)
    {
        out.row.insert(out.row.end(), overlaps[ao / npol].begin(), overlaps[ao / npol].end());
        out.row_spin.push_back(ao % npol);
    }
    for (const int ao : col)
    {
        out.col.insert(out.col.end(), overlaps[ao / npol].begin(), overlaps[ao / npol].end());
        out.col_spin.push_back(ao % npol);
    }
    return out;
}

// Density and Hamiltonian containers have separate layouts. Offsets refer only
// to a fixed-geometry, contiguous wrapper; without one, resolve blocks live.
struct BlockPlan
{
    const HContainer<double> *owner = nullptr;
    const double *wrapper = nullptr;
    size_t pairs = 0;
    std::vector<std::vector<std::vector<PairEntry>>> rows;
    void prepare(const HContainer<double> &container, const std::vector<Site> &sites)
    {
        if (owner == &container && wrapper == container.get_wrapper() && pairs == container.size_atom_pairs() &&
            wrapper != nullptr)
        {
            return;
        }
        owner = &container;
        wrapper = container.get_wrapper();
        pairs = container.size_atom_pairs();
        rows.clear();
        rows.resize(sites.size());
        for (size_t a = 0; a < sites.size(); ++a)
        {
            const std::vector<Neighbor> &neighbors = sites[a].neighbors;
            rows[a].resize(neighbors.size());
            for (size_t i = 0; i < neighbors.size(); ++i)
            {
                if (neighbors[i].row.empty())
                {
                    continue;
                }
                for (size_t j = 0; j < neighbors.size(); ++j)
                {
                    if (neighbors[j].col.empty())
                    {
                        continue;
                    }
                    const ModuleBase::Vector3<int> translation = neighbors[j].cell - neighbors[i].cell;
                    const BaseMatrix<double> *matrix_block =
                        container.find_matrix(neighbors[i].atom, neighbors[j].atom, translation);
                    if (matrix_block == nullptr)
                    {
                        continue;
                    }
                    const std::ptrdiff_t block_offset = wrapper ? matrix_block->get_pointer() - wrapper : 0;
                    rows[a][i].push_back({j, block_offset});
                }
            }
        }
    }
};

void project_density(
    const HContainer<double> &density,
    const Site &site,
    int np,
    const std::vector<std::vector<PairEntry>> &pairs_by_row,
    double *projected_density,
    std::vector<double> &density_times_projectors)
{
    for (size_t i = 0; i < pairs_by_row.size(); ++i)
    {
        if (pairs_by_row[i].empty())
        {
            continue;
        }
        const Neighbor &row = site.neighbors[i];
        const int nr = row.row.size() / np;
        density_times_projectors.assign(nr * np, 0.0);
        for (const PairEntry &pair_entry : pairs_by_row[i])
        {
            const Neighbor &col = site.neighbors[pair_entry.col];
            const ModuleBase::Vector3<int> translation = col.cell - row.cell;
            const double *base = density.get_wrapper();
            const double *density_block =
                base ? base + pair_entry.offset : density.find_matrix(row.atom, col.atom, translation)->get_pointer();
            const int nc = col.col.size() / np;
            multiply('N', 'N', nr, np, nc, density_block, nc, col.col.data(), np, 1.0, density_times_projectors.data());
        }
        multiply('T', 'N', np, np, nr, row.row.data(), np, density_times_projectors.data(), np, 1.0, projected_density);
    }
}

void add_projector_matrix(
    const Site &site,
    const double *correction,
    int np,
    HContainer<double> &h,
    const std::vector<std::vector<PairEntry>> &pairs_by_row,
    std::vector<double> &projectors_times_correction)
{
    for (size_t i = 0; i < pairs_by_row.size(); ++i)
    {
        if (pairs_by_row[i].empty())
        {
            continue;
        }
        const Neighbor &row = site.neighbors[i];
        const int nr = row.row.size() / np;
        projectors_times_correction.resize(nr * np);
        multiply('N', 'N', nr, np, np, row.row.data(), np, correction, np, 0.0, projectors_times_correction.data());
        for (const PairEntry &pair_entry : pairs_by_row[i])
        {
            const Neighbor &col = site.neighbors[pair_entry.col];
            const ModuleBase::Vector3<int> translation = col.cell - row.cell;
            double *base = h.get_wrapper();
            double *hamiltonian_block =
                base ? base + pair_entry.offset : h.find_matrix(row.atom, col.atom, translation)->get_pointer();
            const int nc = col.col.size() / np;
            multiply(
                'N', 'T', nr, nc, np, projectors_times_correction.data(), np, col.col.data(), np, 1.0,
                hamiltonian_block);
        }
    }
}
} // namespace

struct TB09Augmentation::Impl
{
    Charge *charge = nullptr;
    bool transverse = false;
    std::vector<ElementData> elements;
    std::vector<Site> sites;
    std::vector<Tb09SiteOperation> magnetic_group;

    int rank = 0;
    int ranks = 1;
    std::vector<size_t> offsets{0};
    std::vector<double> projection_buffer;
    std::vector<double> packed_site_fields;
    BlockPlan hamiltonian_blocks;
    BlockPlan density_blocks;
    BlockPlan spin_down_blocks;
    std::vector<double> previous_projector_residual;
    Base_Mixing::Mixing_Data collinear_history;
    bool positive_spin_occupations(const std::vector<double> &projected) const
    {
        // For an occupied density operator each B^T D_spin B is positive
        // semidefinite, including linearly dependent local projectors.
        std::vector<double> block;
        for (size_t a = 0; a < sites.size(); ++a)
        {
            const int n = elements[sites[a].type].nproj;
            for (int s = 0; s < 2; ++s)
            {
                const std::vector<double>::const_iterator first = projected.begin() + offsets[a] + s * n * n;
                block.assign(first, first + n * n);
                double scale = 1.0;
                for (double x : block)
                {
                    if (!std::isfinite(x))
                    {
                        return false;
                    }
                    scale = std::max(scale, std::abs(x));
                }
                const double tol = 64.0 * n * std::numeric_limits<double>::epsilon() * scale;
                for (int i = 0; i < n; ++i)
                {
                    block[i * n + i] += tol;
                }
                int info = 0;
                dpotrf_("L", &n, block.data(), &n, &info);
                if (info != 0)
                {
                    return false;
                }
            }
        }
        return true;
    }
    // The scalar and magnetic residuals have different response functions. All
    // three Cartesian spin components share one rotationally invariant step.
    struct Relaxation
    {
        double previous_step = 0.0;
        double previous_norm = std::numeric_limits<double>::infinity();
        int decreasing = 0;
        double step(
            double input,
            double norm,
            double dot,
            double delta2,
            double old2)
        {
            const bool shrinking = norm > 0.0 && norm < previous_norm && old2 + dot > 0.0;
            decreasing = shrinking ? decreasing + 1 : 0;
            double mixing_step = input;
            if (decreasing >= 3 && input > 0.0 && input < 1.0 && delta2 > std::numeric_limits<double>::epsilon() * old2)
            {
                const double upper = std::min(0.8, 4 * input);
                const double candidate = -previous_step * dot / delta2;
                mixing_step = std::max(input, std::min(upper, candidate));
            }
            previous_step = mixing_step;
            previous_norm = norm;
            return mixing_step;
        }
    };
    std::array<Relaxation, 2> relaxation;
    double integrated_c = std::numeric_limits<double>::quiet_NaN();

    void project_all(const HContainer<double> &density, const HContainer<double> *down)
    {
        ModuleBase::timer::start("TB09Aug", "project_all");
        density_blocks.prepare(density, sites);
        if (charge->nspin == 2 && !down)
        {
            throw std::runtime_error("Missing spin-down density matrix");
        }
        if (down)
        {
            spin_down_blocks.prepare(*down, sites);
        }
        packed_site_fields.assign(offsets.back(), 0.0);
        for (size_t a = 0; a < sites.size(); ++a)
        {
            const Site &site = sites[a];
            const int np = elements[site.type].nproj;
            double *destination = packed_site_fields.data() + offsets[a];
            if (charge->nspin == 4)
            {
                tb09::project_pauli(
                    density, site.neighbors, np, density_blocks.rows[a], destination, projection_buffer);
                // Match the spin components kept by the grid for collinear-density SOC.
                if (!transverse)
                {
                    std::fill(destination + np * np, destination + 3 * np * np, 0.0);
                }
            }
            else
            {
                project_density(density, site, np, density_blocks.rows[a], destination, projection_buffer);
                if (down)
                {
                    project_density(
                        *down, site, np, spin_down_blocks.rows[a], destination + np * np, projection_buffer);
                }
            }
        }
        ModuleBase::timer::end("TB09Aug", "project_all");
    }
    void reduce_packed()
    {
        ModuleBase::timer::start("TB09Aug", "reduce_packed");
        const int count = static_cast<int>(packed_site_fields.size());
        Parallel_Reduce::reduce_all(packed_site_fields.data(), count);
        ModuleBase::timer::end("TB09Aug", "reduce_packed");
    }
    void integrate_owned()
    {
        ModuleBase::timer::start("TB09Aug", "integrate_owned");
#ifdef __LIBXC
        std::vector<double> matrix;
        for (size_t a = rank; a < sites.size(); a += ranks)
        {
            const Site &site = sites[a];
            const ElementData &element = elements[site.type];
            matrix.assign(charge->nspin * element.nproj * element.nproj, 0.0);
            try
            {
                tb09::add_sphere_correction(
                    element.spheres[0], element.spheres[1], site.occupation, element.nproj, charge->nspin,
                    charge->tb09_applied_c, matrix);
                std::copy(matrix.begin(), matrix.end(), packed_site_fields.begin() + offsets[a]);
            }
            catch (const std::exception &err)
            {
                std::cerr << "TB09 sphere " << a << ": " << err.what() << std::endl;
                packed_site_fields[offsets[a]] = std::numeric_limits<double>::quiet_NaN();
            }
        }
#endif
        ModuleBase::timer::end("TB09Aug", "integrate_owned");
    }
    double one_center_gradient() const
    {
        double integral = 0.0;
#ifdef __LIBXC
        // Each site's occupation has already been summed over all MPI ranks.
        for (size_t a = rank; a < sites.size(); a += ranks)
        {
            const Site &site = sites[a];
            const ElementData &element = elements[site.type];
            const int plane = element.nproj * element.nproj;
            std::vector<double> total(site.occupation.begin(), site.occupation.begin() + plane);
            if (charge->nspin == 2)
            {
                for (int k = 0; k < plane; ++k)
                {
                    total[k] += site.occupation[plane + k];
                }
            }
            // In the four-component representation the first plane is already the charge.
            integral += tb09::sphere_gradient_correction(element.spheres[0], element.spheres[1], total, element.nproj);
        }
        Parallel_Reduce::reduce_all(integral);
#endif
        return integral;
    }
    void scatter_all(HContainer<double> &h, int spin)
    {
        ModuleBase::timer::start("TB09Aug", "scatter_all");
        hamiltonian_blocks.prepare(h, sites);
        for (size_t a = 0; a < sites.size(); ++a)
        {
            const Site &site = sites[a];
            const int np = elements[site.type].nproj;
            add_projector_matrix(
                site, packed_site_fields.data() + offsets[a] + spin * np * np, np, h, hamiltonian_blocks.rows[a],
                projection_buffer);
        }
        ModuleBase::timer::end("TB09Aug", "scatter_all");
    }
    void scatter_all(HContainer<std::complex<double>> &h, int)
    {
        for (size_t a = 0; a < sites.size(); ++a)
        {
            const Site &site = sites[a];
            const double *correction = packed_site_fields.data() + offsets[a];
            const int np = elements[site.type].nproj;
            tb09::add_spinor_matrix(site.neighbors, correction, np, h);
        }
    }
    template <class T>
    void contribute(HContainer<T> &h, int spin)
    {
        if (sites.empty())
        {
            return;
        }
        // packed_site_fields holds both collinear spin Hamiltonians until project_all
        // overwrites it on the next occupation update. The c check also covers
        // rebuilding the potential at fixed occupations.
        if (charge->nspin != 2 || integrated_c != charge->tb09_applied_c)
        {
            packed_site_fields.assign(offsets.back(), 0.0);
            integrate_owned();
            reduce_packed();
            if (!std::all_of(
                    packed_site_fields.begin(), packed_site_fields.end(), [](double x) { return std::isfinite(x); }))
            {
                throw std::runtime_error("Nonfinite TB09 sphere correction");
            }
            tb09::symmetrize_site_fields(magnetic_group, sites, elements, offsets, charge->nspin, packed_site_fields);
            integrated_c = charge->tb09_applied_c;
        }
        scatter_all(h, spin);
    }
};

TB09Augmentation::TB09Augmentation(
    const UnitCell &cell,
    const std::string &pseudo_dir,
    const std::string &mode,
    bool transverse,
    const std::vector<AdjacentAtomInfo> &neighbors,
    const TwoCenterIntegrator &integrator,
    const Parallel_Orbitals &orbitals,
    Charge &charge,
    std::ostream &log)
{
    const bool one_center = TB09::has_one_center(mode);
    impl_.reset(new Impl);
    impl_->charge = &charge;
    impl_->transverse = transverse;
#ifdef __MPI
    MPICommGroup world(MPI_COMM_WORLD);
    impl_->rank = world.grank;
    impl_->ranks = world.gsize;
#endif
    charge.tb09_core_tau.assign(charge.rhopw->nrxx, 0.0);
    charge.tb09_projector_residual = 0.0;
    charge.tb09_one_center_gradient = 0.0;
    try
    {
        for (int type = 0; type < cell.ntype; ++type)
        {
            const std::string path = pseudo_path(pseudo_dir, cell.pseudo_fn[type]);
            impl_->elements.push_back(read_element(path, cell.atoms[type], mode, log));
        }
        for (int center = 0; center < cell.nat; ++center)
        {
            int type;
            int atom;
            cell.iat2iait(center, &atom, &type);
            const ElementData &element = impl_->elements[type];
            std::vector<double> &tau = charge.tb09_core_tau;
            add_core_tau(cell, *charge.rhopw, cell.atoms[type].taud[atom], element, tau);
            if (one_center)
            {
                Site site{type, {}, {}};
                const AdjacentAtomInfo &nearby = neighbors[center];
                for (int index = 0; index <= nearby.adj_num; ++index)
                {
                    site.neighbors.push_back(
                        make_neighbor(cell, orbitals, integrator, nearby, index, center, type, element));
                }
                impl_->sites.push_back(std::move(site));
                impl_->offsets.push_back(impl_->offsets.back() + charge.nspin * element.nproj * element.nproj);
                if (impl_->offsets.back() > std::numeric_limits<int>::max())
                {
                    throw std::runtime_error("TB09 packed_site_fields projector count exceeds collective limit");
                }
            }
        }
        if (one_center && charge.nspin > 1 && ModuleSymmetry::Symmetry::symm_flag == 1)
        {
            impl_->magnetic_group = tb09::tb09_magnetic_operations(cell, impl_->elements, charge.nspin);
            log << " TB09 onsite magnetic symmetry operations = " << impl_->magnetic_group.size() << '\n';
        }
    }
    catch (const std::exception &error)
    {
        ModuleBase::WARNING_QUIT("TB09Augmentation", error.what());
    }
}

TB09Augmentation::~TB09Augmentation() = default;

void TB09Augmentation::update_density(
    const HContainer<double> &density,
    const HContainer<double> *down,
    double mixing,
    double magnetic_mixing,
    bool use_history)
{
    if (impl_->sites.empty())
    {
        return;
    }
    impl_->integrated_c = std::numeric_limits<double>::quiet_NaN();
    impl_->project_all(density, down);
    impl_->reduce_packed();
    const int nspin = impl_->charge->nspin;
    tb09::symmetrize_site_fields(
        impl_->magnetic_group, impl_->sites, impl_->elements, impl_->offsets, nspin, impl_->packed_site_fields);
    std::vector<double> &previous = impl_->previous_projector_residual;
    if (previous.empty())
    {
        previous.assign(impl_->packed_site_fields.size(), 0.0);
    }
    std::array<double, 2> norm{};
    std::array<double, 2> dot{};
    std::array<double, 2> delta2{};
    std::array<double, 2> old2{};
    double residual = 0.0;
    for (size_t a = 0; a < impl_->sites.size(); ++a)
    {
        Site &site = impl_->sites[a];
        const int np = impl_->elements[site.type].nproj;
        const int plane = np * np;
        double *next = impl_->packed_site_fields.data() + impl_->offsets[a];
        for (int s = 0; s < nspin; ++s)
        {
            for (int p = 0; p < np; ++p)
            {
                for (int q = 0; q < p; ++q)
                {
                    double &pq = next[s * plane + p * np + q];
                    double &qp = next[s * plane + q * np + p];
                    pq = qp = 0.5 * (pq + qp);
                }
            }
        }
        if (site.occupation.empty())
        {
            site.occupation.assign(next, next + nspin * plane);
        }
        for (int k = 0; k < plane; ++k)
        {
            std::array<double, 4> r{};
            for (int s = 0; s < nspin; ++s)
            {
                r[s] = next[s * plane + k] - site.occupation[s * plane + k];
                residual = std::max(residual, std::abs(r[s]));
            }
            if (nspin == 2)
            {
                const double up = r[0];
                r[0] = 0.5 * (up + r[1]);
                r[1] = up - r[0];
            }
            norm[0] = std::max(norm[0], std::abs(r[0]));
            const double spin_norm = std::sqrt(r[1] * r[1] + r[2] * r[2] + r[3] * r[3]);
            norm[1] = std::max(norm[1], spin_norm);
            for (int s = 0; s < nspin; ++s)
            {
                const int group = s == 0 ? 0 : 1;
                double &old = previous[impl_->offsets[a] + s * plane + k];
                const double change = r[s] - old;
                dot[group] += old * change;
                delta2[group] += change * change;
                old2[group] += old * old;
                old = r[s];
            }
        }
    }
    double beta = mixing;
    double beta_m = magnetic_mixing;
    if (use_history)
    {
        beta = impl_->relaxation[0].step(mixing, norm[0], dot[0], delta2[0], old2[0]);
        beta_m = impl_->relaxation[1].step(magnetic_mixing, norm[1], dot[1], delta2[1], old2[1]);
    }
    for (size_t a = 0; a < impl_->sites.size(); ++a)
    {
        std::vector<double> &occ = impl_->sites[a].occupation;
        const size_t plane = occ.size() / nspin;
        const double *r = previous.data() + impl_->offsets[a];
        for (size_t k = 0; k < plane; ++k)
        {
            if (nspin == 2)
            {
                occ[k] += beta * r[k] + beta_m * r[plane + k];
                occ[plane + k] += beta * r[k] - beta_m * r[plane + k];
            }
            else
            {
                occ[k] += beta * r[k];
                for (int s = 1; s < nspin; ++s)
                {
                    occ[s * plane + k] += beta_m * r[s * plane + k];
                }
            }
        }
    }
    if (impl_->rank == 0 && nspin > 1)
    {
        std::cout << " TB09 projected residual charge " << norm[0] << " spin " << norm[1] << " mixing " << beta << ' '
                  << beta_m << '\n';
    }
    impl_->charge->tb09_projector_residual = residual;
    if (beta != 0.0 || beta_m != 0.0)
    {
        impl_->charge->tb09_one_center_gradient = impl_->one_center_gradient();
    }
}

void TB09Augmentation::mix_collinear_density(Charge_Mixing &charge_mixer, int history_before)
{
    // packed_site_fields still contains the unmixed output of project_all. Use the actual
    // charge mixer's affine weights before the new local potential is built.
    Impl &state = *impl_;
    std::string mixing_error;
    if (state.rank == 0)
    {
        try
        {
            const int step = charge_mixer.charge_history_length();
            if (step != history_before)
            {
                Base_Mixing::Mixing_Data &history = state.collinear_history;
                const MixingConfig &config = charge_mixer.get_mixing_config();
                Base_Mixing::Mixing &mixer = *charge_mixer.get_mixing();
                const int size = static_cast<int>(state.packed_site_fields.size());
                if (!history.data)
                {
                    mixer.init_mixing_data(history, size, sizeof(double));
                }
                if (step == 1)
                {
                    history.reset();
                }
                if (history.ndim_history + 1 != step)
                {
                    throw std::runtime_error("Charge and projector histories are out of sync.");
                }
                // Save a convex spin-density step in case extrapolation leaves
                // the cone of physical density matrices.
                std::vector<double> feasible(size);
                const double beta = std::max(0.0, std::min({1.0, config.mixing_beta, config.mixing_beta_mag}));
                for (size_t a = 0; a < state.sites.size(); ++a)
                {
                    const std::vector<double> &input = state.sites[a].occupation;
                    const size_t plane = input.size() / 2;
                    const size_t offset = state.offsets[a];
                    for (size_t k = 0; k < plane; ++k)
                    {
                        const double q = state.previous_projector_residual[offset + k];
                        const double m = state.previous_projector_residual[offset + plane + k];
                        const double charge_step = config.mixing_beta * q;
                        const double spin_step = config.mixing_beta_mag * m;
                        state.packed_site_fields[offset + k] = input[k] + charge_step + spin_step;
                        state.packed_site_fields[offset + plane + k] = input[plane + k] + charge_step - spin_step;
                        feasible[offset + k] = input[k] + beta * (q + m);
                        feasible[offset + plane + k] = input[plane + k] + beta * (q - m);
                    }
                }
                history.push(state.packed_site_fields.data());
                mixer.mix_data(history, state.packed_site_fields.data());
                if (!state.positive_spin_occupations(state.packed_site_fields))
                {
                    if (!state.positive_spin_occupations(feasible))
                    {
                        throw std::runtime_error("Projected input and output have no physical linear mixing step.");
                    }
                    double fraction = 1.0;
                    while (!state.positive_spin_occupations(state.packed_site_fields) && fraction > 1e-12)
                    {
                        fraction *= 0.5;
                        for (int k = 0; k < size; ++k)
                        {
                            state.packed_site_fields[k] = 0.5 * (state.packed_site_fields[k] + feasible[k]);
                        }
                    }
                    if (!state.positive_spin_occupations(state.packed_site_fields))
                    {
                        state.packed_site_fields = feasible;
                    }
                    std::cout << " TB09 onsite density positivity line search, fraction " << fraction << '\n';
                }
                if (step == 1)
                {
                    std::cout << " TB09 collinear onsite occupations share charge-mixing history.\n";
                }
            }
        }
        catch (const std::exception &error)
        {
            mixing_error = error.what();
        }
    }
#ifdef __MPI
    // All ranks must learn of a root-side failure before the data broadcast.
    Parallel_Common::bcast_string(mixing_error);
#endif
    if (!mixing_error.empty())
    {
        ModuleBase::WARNING_QUIT("TB09 collinear mixing", mixing_error);
        return;
    }
#ifdef __MPI
    const int packed_size = static_cast<int>(state.packed_site_fields.size());
    Parallel_Common::bcast_double(state.packed_site_fields.data(), packed_size);
#endif
    for (size_t a = 0; a < state.sites.size(); ++a)
    {
        std::copy(
            state.packed_site_fields.begin() + state.offsets[a],
            state.packed_site_fields.begin() + state.offsets[a + 1], state.sites[a].occupation.begin());
    }
    state.charge->tb09_one_center_gradient = state.one_center_gradient();
}

void TB09Augmentation::contribute(HContainer<double> &hamiltonian, int spin) const
{
    try
    {
        impl_->contribute(hamiltonian, spin);
    }
    catch (const std::exception &error)
    {
        ModuleBase::WARNING_QUIT("TB09Augmentation", error.what());
    }
}

void TB09Augmentation::contribute(HContainer<std::complex<double>> &hamiltonian, int spin) const
{
    try
    {
        impl_->contribute(hamiltonian, spin);
    }
    catch (const std::exception &error)
    {
        ModuleBase::WARNING_QUIT("TB09Augmentation", error.what());
    }
}
} // namespace hamilt
