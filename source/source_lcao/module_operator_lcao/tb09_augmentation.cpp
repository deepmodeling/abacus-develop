#include "tb09_augmentation_internal.h"
#include "tb09_radial_data.h"

#include "source_base/parallel_comm.h"
#include "source_base/tool_quit.h"
#include "source_basis/module_ao/parallel_orbitals.h"
#include "source_basis/module_nao/two_center_integrator.h"
#include "source_basis/module_pw/pw_basis.h"
#include "source_cell/module_neighbor/sltk_grid_driver.h"
#include "source_cell/unitcell.h"
#include "source_estate/module_charge/charge.h"
#include "source_io/module_parameter/tb09_augmentation_mode.h"

#include <algorithm>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <utility>

namespace hamilt
{
namespace
{
using Vec = ModuleBase::Vector3<double>;
using tb09::Neighbor;

Neighbor make_neighbor(
    const UnitCell &cell,
    const Parallel_Orbitals &orbitals,
    const TwoCenterIntegrator &integrator,
    const AdjacentAtomInfo &nearby,
    int neighbor,
    int center,
    int type,
    const tb09::ElementData &element)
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
} // namespace

using tb09::ElementData;
using tb09::Site;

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
            const std::string path = tb09::pseudo_path(pseudo_dir, cell.pseudo_fn[type]);
            impl_->elements.push_back(tb09::read_element(path, cell.atoms[type], mode, log));
        }
        for (int center = 0; center < cell.nat; ++center)
        {
            int type;
            int atom;
            cell.iat2iait(center, &atom, &type);
            const ElementData &element = impl_->elements[type];
            std::vector<double> &tau = charge.tb09_core_tau;
            tb09::add_core_tau(cell, *charge.rhopw, cell.atoms[type].taud[atom], element, tau);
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

} // namespace hamilt
