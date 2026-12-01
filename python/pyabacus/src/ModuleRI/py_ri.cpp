#include "source_base/sph_bessel_recursive.h"
#include "source_basis/module_nao/two_center_bundle.h"
#include "source_lcao/module_ri/exx_abfs_ctor_orbs.h"
#include "source_lcao/module_ri/exx_abfs_io.h"
#include "source_lcao/module_ri/lri_cv.h"
#include "source_lcao/module_ri/lri_cv_tools.h"
#include "source_lcao/module_ri/ri_util.h"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <numeric>

namespace py = pybind11;

namespace
{
using Point = std::array<double, 3>;
using Image = std::array<int, 3>;
using Site = std::pair<int, Image>;
using Tensor = RI::Tensor<double>;
template <class Block>
using Blocks = std::map<int, std::map<Site, Block>>;

void init_cell(
    UnitCell &cell,
    std::vector<Atom> &atoms,
    const std::array<Point, 3> &a,
    const std::vector<Point> &positions,
    const std::vector<int> &species)
{
    cell.ntype = atoms.size();
    cell.nat = positions.size();
    cell.atoms = atoms.data();
    cell.lat0 = 1;
    cell.latvec = ModuleBase::Matrix3(a[0][0], a[0][1], a[0][2], a[1][0], a[1][1], a[1][2], a[2][0], a[2][1], a[2][2]);
    cell.a1 = {a[0][0], a[0][1], a[0][2]};
    cell.a2 = {a[1][0], a[1][1], a[1][2]};
    cell.a3 = {a[2][0], a[2][1], a[2][2]};
    cell.omega = std::abs(cell.latvec.Det());
    cell.iat2it = species;
    for (std::size_t i = 0; i < positions.size(); ++i)
    {
        Atom &atom = atoms.at(species.at(i));
        cell.iat2ia.push_back(atom.na++);
        const Point &p = positions[i];
        atom.tau.emplace_back(p[0], p[1], p[2]);
    }
}

std::vector<Site> neighbor_sites(const UnitCell &cell, const LCAO_Orbitals &orb, double cutoff_factor)
{
    const auto period = LRI_CV_Tools::cal_latvec_range<int>(cutoff_factor, cell, orb.cutoffs());
    std::vector<Site> sites;
    for (int i = 0; i < cell.nat; ++i)
    {
        for (int x = -period[0] / 2; x <= period[0] / 2; ++x)
        {
            for (int y = -period[1] / 2; y <= period[1] / 2; ++y)
            {
                for (int z = -period[2] / 2; z <= period[2] / 2; ++z)
                {
                    sites.emplace_back(i, Image{x, y, z});
                }
            }
        }
    }
    return sites;
}

py::array tensor_view(const Tensor &tensor)
{
    // LibRI Tensor copies share storage. Keep it alive after the native fit object is gone.
    auto owner = std::unique_ptr<Tensor>(new Tensor(tensor));
    py::capsule base(owner.get(), [](void *p) { delete static_cast<Tensor *>(p); });
    owner.release();
    std::vector<py::ssize_t> shape(tensor.shape.begin(), tensor.shape.end());
    auto view = py::array_t<double>(shape, tensor.ptr(), base);
    view.attr("setflags")(false);
    return view;
}

py::tuple block_key(int i, const Site &site, const std::vector<Image> &images)
{
    Image r = site.second;
    for (int axis = 0; axis < 3; ++axis)
    {
        r[axis] += images.at(i)[axis] - images.at(site.first)[axis];
    }
    return py::make_tuple(i, site.first, py::make_tuple(r[0], r[1], r[2]));
}

py::dict views(const Blocks<Tensor> &blocks, const std::vector<Image> &images)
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

py::tuple gradients(const Blocks<std::array<Tensor, 3>> &blocks, const std::vector<Image> &images)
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
    const std::array<Point, 3> &lattice,
    const std::vector<Point> &positions,
    const std::vector<int> &species,
    const std::vector<Image> &images,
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
    bool derivatives)
{
    using Ctor = Exx_Abfs::Construct_Orbs;
    std::vector<Atom> atoms(orbitals.size());
    UnitCell cell;
    init_cell(cell, atoms, lattice, positions, species);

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
    const auto v_sites = neighbor_sites(cell, orb, v_range);
    auto vs = cv.cal_Vs(cell, centers, v_sites, {{"writable_Vws", true}});
    Blocks<std::array<Tensor, 3>> dvs;
    if (derivatives)
    {
        dvs = cv.cal_dVs(cell, centers, v_sites, {{"writable_dVws", true}});
    }
    const auto c_sites = neighbor_sites(cell, orb, 2);
    const std::map<std::string, bool> flags = {{"cal_dC", derivatives}, {"writable_Cws", true}, {"writable_dCws", true},
        {"writable_Vws", false}, {"writable_dVws", false}};
    auto cs = cv.cal_Cs_dCs(cell, centers, c_sites, flags);
    return py::make_tuple(
        views(cs.first, images), views(vs, images), gradients(cs.second, images), gradients(dvs, images));
}
} // namespace

PYBIND11_MODULE(_ri, module) { module.def("_generate", &generate); }
