#include "../utils/integral_cell.h"

#include "source_base/sph_bessel_recursive.h"
#include "source_basis/module_nao/two_center_bundle.h"
#include "source_lcao/module_ri/exx_abfs_ctor_orbs.h"
#include "source_lcao/module_ri/exx_abfs_io.h"
#include "source_lcao/module_ri/lri_cv.h"
#include "source_lcao/module_ri/lri_cv_tools.h"
#include "source_lcao/module_ri/ri_util.h"

#include <RI/distribute/Divide_Atoms.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <memory>
#include <numeric>
#include <valarray>
#include <stdexcept>

namespace py = pybind11;

namespace
{
using Point = std::array<double, 3>;
using Image = std::array<int, 3>;
using CellImage = ModuleBase::Vector3<int>;
using Site = std::pair<int, Image>;
using Tensor = RI::Tensor<double>;
template <class Block>
using Blocks = std::map<int, std::map<Site, Block>>;

// The fit indexes atoms in the input order and auxiliary bases in orbital-file order.
std::vector<CellImage> init_ri_sites(
    UnitCell &cell,
    const std::vector<Point> &positions,
    const std::vector<Point> &fractional,
    const std::vector<int> &species)
{
    if (positions.size() != species.size() || fractional.size() != positions.size())
    {
        throw std::invalid_argument("expected a species and a position for each RI site");
    }
    std::vector<CellImage> images(positions.size());
    cell.iat2it = species;
    for (std::size_t i = 0; i < positions.size(); ++i)
    {
        const int it = species[i];
        if (it < 0 || it >= cell.ntype)
        {
            throw std::invalid_argument("species index outside the orbital files");
        }
        Atom &atom = cell.atoms[it];
        cell.iat2ia.push_back(atom.na++);
        const auto direct = RI_Util::array3_to_Vector3(fractional[i]);
        images[i] = pyabacus::lattice_image(direct);
        const auto cartesian = RI_Util::array3_to_Vector3(positions[i]);
        // Subtract the actual lattice translation in Bohr to retain in-cell precision.
        const auto wrapped = cartesian - images[i] * cell.latvec;
        atom.tau.push_back(wrapped);
    }
    return images;
}

py::array tensor_view(const Tensor &tensor)
{
    // The capsule's payload is the storage owner only, independent of LibRI's tensor shape ABI.
    // pylri recognizes this versioned name only for a compatible pybind11/C++ runtime.
    using Storage = std::shared_ptr<std::valarray<double>>;
    static const char name[] = "pyabacus.ri.valarray.f64.v1." PYBIND11_INTERNALS_ID;
    auto owner = std::unique_ptr<Storage>(new Storage(tensor.data));
    py::capsule base(owner.get(), name, [](void *p) { delete static_cast<Storage *>(p); });
    owner.release();
    std::vector<py::ssize_t> shape(tensor.shape.begin(), tensor.shape.end());
    auto view = py::array_t<double>(shape, tensor.ptr(), base);
    view.attr("setflags")(false);
    return view;
}

py::tuple block_key(int i, const Site &site, const std::vector<CellImage> &images)
{
    const auto native_translation = RI_Util::array3_to_Vector3(site.second);
    const CellImage key = pyabacus::input_translation(native_translation, images.at(i), images.at(site.first));
    return py::make_tuple(i, site.first, py::make_tuple(key.x, key.y, key.z));
}

py::dict views(const Blocks<Tensor> &blocks, const std::vector<CellImage> &images)
{
    py::dict result;
    for (const auto &atom : blocks)
    {
        for (const auto &site : atom.second)
        {
            result[block_key(atom.first, site.first, images)] = tensor_view(site.second);
        }
    }
    return result;
}

py::tuple gradients(const Blocks<std::array<Tensor, 3>> &blocks, const std::vector<CellImage> &images)
{
    std::array<py::dict, 3> result;
    for (const auto &atom : blocks)
    {
        for (const auto &site : atom.second)
        {
            const auto key = block_key(atom.first, site.first, images);
            for (int axis = 0; axis < 3; ++axis)
            {
                result[axis][key] = tensor_view(site.second[axis]);
            }
        }
    }
    return py::make_tuple(result[0], result[1], result[2]);
}

py::tuple generate(
    const std::array<double, 9> &lattice,
    const std::vector<Point> &positions,
    const std::vector<int> &species,
    const std::vector<Point> &fractional,
    const std::vector<std::string> &orbitals,
    const std::vector<std::string> &extra_aux,
    bool screened,
    double omega,
    const std::string &correction,
    double ecut,
    double dk,
    double dr,
    double rmax,
    double kmesh_times,
    double rmesh_times,
    double pca_threshold,
    double cs_inv_thr,
    bool derivatives,
    int rank,
    int size)
{
    if (rank < 0 || rank >= size)
    {
        throw std::invalid_argument("RI partition requires 0 <= rank < size");
    }
    using Ctor = Exx_Abfs::Construct_Orbs;
    std::vector<Atom> atoms(orbitals.size());
    UnitCell cell;
    pyabacus::init_integral_cell(cell, atoms, positions.size(), lattice);
    const auto images = init_ri_sites(cell, positions, fractional, species);

    TwoCenterBundle bundle;
    bundle.build_orb(cell.ntype, orbitals.data(), "");
    LCAO_Orbitals orb;
    bundle.to_LCAO_Orbitals(orb, ecut, dk, dr, rmax, false, derivatives);
    auto lcaos = Ctor::change_orbs(orb, kmesh_times);
    Ctor::filter_empty_orbs(lcaos);
    auto abfs = Ctor::abfs_same_atom(cell, orb, lcaos, kmesh_times, pca_threshold);
    if (!extra_aux.empty())
    {
        abfs = Exx_Abfs::IO::construct_abfs(abfs, orb, extra_aux, kmesh_times);
    }
    Ctor::filter_empty_orbs(abfs);
    using Type = Conv_Coulomb_Pot_K::Coulomb_Type;
    const Type type = screened ? Type::Erfc : Type::Fock;
    CoulombParam params;
    params[type] = {
        {{"alpha", "1"}, {"singularity_correction", correction}, {"omega", ModuleBase::GlobalFunc::TO_STRING(omega)}}};
    if (correction == "spencer")
    {
        const double cutoff = RI_Util::spencer_cutoff(cell.omega, 1);
        params[type].front()["Rcut"] = ModuleBase::GlobalFunc::TO_STRING(cutoff);
    }
    auto convolved = Conv_Coulomb_Pot_K::cal_orbs_ccp(abfs, params, rmesh_times);
    Exx_Info_RI info;
    info.Cs_inv_thr = cs_inv_thr;
    LRI_CV<double> cv;
    cv.set_info_ri(&info);
    auto gaunt = std::make_shared<ORB_gaunt_table>();
    cv.set_orbitals(cell, orb, lcaos, abfs, convolved, kmesh_times, gaunt, true, false);
    // The radial tables now contain all values needed by the fit.
    for (auto &table : ModuleBase::Sph_Bessel_Recursive_Pool::D2::sb_pool)
    {
        table.release_workspace();
    }
    std::vector<int> centers(cell.nat);
    std::iota(centers.begin(), centers.end(), 0);
    const double v_range = 1 + rmesh_times;
    const auto cutoffs = orb.cutoffs();
    const auto v_period = LRI_CV_Tools::cal_latvec_range<int>(v_range, cell, cutoffs);
    const auto local_centers = RI::Divide_Atoms::divide_atoms(rank, size, centers);
    const auto v_sites = RI::Divide_Atoms::divide_atoms(0, 1, centers, v_period);
    auto vs = cv.cal_Vs(cell, local_centers, v_sites, {{"writable_Vws", true}});
    Blocks<std::array<Tensor, 3>> dvs;
    if (derivatives)
    {
        dvs = cv.cal_dVs(cell, local_centers, v_sites, {{"writable_dVws", true}});
    }
    const auto c_period = LRI_CV_Tools::cal_latvec_range<int>(2, cell, cutoffs);
    const auto c_sites = RI::Divide_Atoms::divide_atoms(0, 1, centers, c_period);
    const std::map<std::string, bool> flags = {{"cal_dC", derivatives}, {"writable_Cws", true}, {"writable_dCws", true},
        {"writable_Vws", false}, {"writable_dVws", false}};
    auto cs = cv.cal_Cs_dCs(cell, local_centers, c_sites, flags);
    return py::make_tuple(
        views(cs.first, images), views(vs, images), gradients(cs.second, images), gradients(dvs, images));
}
} // namespace

PYBIND11_MODULE(_ri, module) { module.def("_generate", &generate); }
