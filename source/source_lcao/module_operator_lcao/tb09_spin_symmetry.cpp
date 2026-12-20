#include "tb09_spin_symmetry.h"
#include "source_base/constants.h"
#include "source_base/math_integral.h"
#include "source_base/ylm.h"
#include "source_cell/module_symmetry/symm_rot_spin.h"
#include "source_cell/unitcell.h"
#include "tb09_blas_matrix.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace hamilt
{
namespace tb09
{
namespace
{
using Vec = ModuleBase::Vector3<double>;
// Active spatial rotation on V4 real harmonics: Y(R*u)=T(R)Y(u).
// A Gauss/product rule exactly integrates the products of two harmonics up to lmax.
std::vector<double> projector_rotation(const ElementData &element, const ModuleBase::Matrix3 &spatial)
{
    const int lmax = *std::max_element(element.l.begin(), element.l.end());
    const int ntheta = std::max(4, lmax + 2);
    const int nphi = 4 * ntheta;
    std::vector<double> z(ntheta), w(ntheta), harmonics, rotated_harmonics;
    ModuleBase::Integral::Gauss_Legendre_grid_and_weight(ntheta, z.data(), w.data());
    const int projector_count = element.nproj;
    std::vector<double> transform(projector_count * projector_count, 0.0);
    for (int i = 0; i < ntheta; ++i)
    {
        for (int j = 0; j < nphi; ++j)
        {
            const double azimuth = ModuleBase::TWO_PI * j / nphi;
            const double s = std::sqrt(1. - z[i] * z[i]);
            const Vec u(s * std::cos(azimuth), s * std::sin(azimuth), z[i]);
            const Vec v = u * spatial;
            ModuleBase::Ylm::rl_sph_harm(lmax, u.x, u.y, u.z, harmonics);
            ModuleBase::Ylm::rl_sph_harm(lmax, v.x, v.y, v.z, rotated_harmonics);
            int start = 0;
            for (int l : element.l)
            {
                const int dim = 2 * l + 1;
                for (int m = 0; m < dim; ++m)
                {
                    for (int n = 0; n < dim; ++n)
                    {
                        transform[(start + m) * projector_count + start + n] +=
                            (w[i] * ModuleBase::TWO_PI / nphi) * rotated_harmonics[l * l + m] * harmonics[l * l + n];
                    }
                }
                start += dim;
            }
        }
    }
    std::vector<double> orthogonality_check(projector_count * projector_count);
    multiply(
        'N', 'T', projector_count, projector_count, projector_count, transform.data(), projector_count,
        transform.data(), projector_count, 0.0, orthogonality_check.data());
    for (int i = 0; i < projector_count; ++i)
    {
        for (int j = 0; j < projector_count; ++j)
        {
            if (std::abs(orthogonality_check[i * projector_count + j] - double(i == j)) > 2.e-8)
            {
                throw std::runtime_error("Nonorthogonal real-harmonic symmetry transformation");
            }
        }
    }
    return transform;
}

} // namespace

std::vector<Tb09SiteOperation> tb09_magnetic_operations(
    const UnitCell &cell, const std::vector<ElementData> &elements, int nspin)
{
    const ModuleSymmetry::Symmetry &sym = cell.symm;
    const int operation_count = sym.nrotk + (nspin == 4 && sym.magnetic_nspin4 ? sym.nrotk_anti : 0);
    if (operation_count < 1)
    {
        throw std::runtime_error("Empty onsite magnetic symmetry group");
    }
    std::vector<Tb09SiteOperation> operations;
    for (int g = 0; g < operation_count; ++g)
    {
        const bool antiunitary = g >= sym.nrotk;
        const ModuleBase::Matrix3 &lattice_rotation = antiunitary ? sym.gmatrix_anti[g - sym.nrotk] : sym.gmatrix[g];
        ModuleBase::Matrix3 cartesian_rotation = cell.latvec.Inverse() * lattice_rotation * cell.latvec;
        // A rounded lattice can pass the space-group tolerance with a small
        // metric defect. Harmonics and axial spins require an orthogonal map.
        const ModuleBase::Matrix3 rotation_metric = cartesian_rotation * cartesian_rotation.Transpose();
        const double defect = std::max(
            {std::abs(rotation_metric.e11 - 1.), std::abs(rotation_metric.e22 - 1.), std::abs(rotation_metric.e33 - 1.),
                std::abs(rotation_metric.e12), std::abs(rotation_metric.e13), std::abs(rotation_metric.e23)});
        if (defect > std::max(1.e-12, 10. * sym.epsilon))
        {
            throw std::runtime_error("Lattice rotation exceeds the detected space-group tolerance");
        }
        for (int step = 0; step < 3; ++step)
        {
            cartesian_rotation = (cartesian_rotation + cartesian_rotation.Inverse().Transpose()) * 0.5;
        }
        Tb09SiteOperation operation;
        operation.spin[0][0] = 1.;
        if (nspin == 2)
        {
            // The collinear magnetic group preserves the initial signed sublattices.
            // Without SOC, each spin channel is a spatial scalar on that group.
            operation.spin[1][1] = 1.;
        }
        else
        {
            const ModuleBase::Matrix3 axial = ModuleSymmetry::SpinRotation::spin_so3(cartesian_rotation);
            for (int j = 0; j < 3; ++j)
            {
                Vec e;
                e[j] = 1.;
                const Vec direction = (axial * e) * (antiunitary ? -1. : 1.);
                for (int i = 0; i < 3; ++i)
                {
                    operation.spin[i + 1][j + 1] = direction[i];
                }
            }
        }
        for (int i = 0; i < cell.nat; ++i)
        {
            const int mapped_atom =
                antiunitary ? sym.get_rotated_atom_anti(g - sym.nrotk, i) : sym.get_rotated_atom(g, i);
            if (mapped_atom < 0 || mapped_atom >= cell.nat || cell.iat2it[i] != cell.iat2it[mapped_atom])
            {
                throw std::runtime_error("Invalid atom map in the onsite magnetic symmetry group");
            }
            operation.target.push_back(mapped_atom);
        }
        for (const ElementData &element : elements)
        {
            operation.orbital.push_back(projector_rotation(element, cartesian_rotation));
        }
        operations.push_back(std::move(operation));
    }
    return operations;
}

// Use the same orbital and spin representation for densities and potentials.
void symmetrize_site_fields(
    const std::vector<Tb09SiteOperation> &group,
    const std::vector<Site> &sites,
    const std::vector<ElementData> &elements,
    const std::vector<size_t> &offsets,
    int nspin,
    std::vector<double> &field)
{
    if (group.empty())
    {
        return;
    }
    std::vector<double> symmetrized_field(field.size(), 0.), left_product, rotated;
    for (const Tb09SiteOperation &operation : group)
    {
        for (size_t atom = 0; atom < sites.size(); ++atom)
        {
            const int type = sites[atom].type;
            const int projector_count = elements[type].nproj;
            const size_t count = projector_count * projector_count;
            left_product.resize(count);
            rotated.resize(count);
            const std::vector<double> &orbital_rotation = operation.orbital[type];
            double *target = symmetrized_field.data() + offsets[operation.target[atom]];
            for (int s = 0; s < nspin; ++s)
            {
                multiply(
                    'N', 'N', projector_count, projector_count, projector_count, orbital_rotation.data(),
                    projector_count, field.data() + offsets[atom] + s * count, projector_count, 0.,
                    left_product.data());
                multiply(
                    'N', 'T', projector_count, projector_count, projector_count, left_product.data(), projector_count,
                    orbital_rotation.data(), projector_count, 0., rotated.data());
                for (int d = 0; d < nspin; ++d)
                {
                    const double factor = operation.spin[d][s] / group.size();
                    if (factor == 0.)
                    {
                        continue;
                    }
                    for (size_t k = 0; k < count; ++k)
                    {
                        target[d * count + k] += factor * rotated[k];
                    }
                }
            }
        }
    }
    field.swap(symmetrized_field);
}
} // namespace tb09
} // namespace hamilt
