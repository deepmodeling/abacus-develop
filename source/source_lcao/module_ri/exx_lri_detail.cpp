//=======================
// AUTHOR : Huanjing Gong
// DATE :   2026-03-17
//=======================


#include "exx_lri_detail.h"
#include "smooth_cut_coulomb.h"
#ifdef __MPI
#include <RI/global/MPI_Wrapper.h>
#endif
#include <iostream>
#include <sstream>

#include "ri_util.h"
#include "source_cell/klist.h"
#include "source_cell/unitcell.h"
#include "source_base/global_function.h"

namespace ExxLriDetail
{

bool IonCache::reusable(const std::vector<double>& candidate, bool write_cv, MPI_Comm comm) const
{
    // Writing CVs needs the original maps released after distribution.
    int reuse = !exposed_ && !write_cv && candidate == signature_;
#ifdef __MPI
    // Redistribution is collective even if only one rank invalidated its packs.
    RI::MPI_Wrapper::mpi_allreduce(reuse, MPI_MIN, comm);
#endif
    return reuse != 0;
}

std::vector<double> IonCache::signature(const UnitCell& ucell, const K_Vectors& kv, int nspin,
                                  bool calculate_force, bool calculate_stress, bool unfolded_td)
{
    const ModuleBase::Matrix3& lat = ucell.latvec;
    std::vector<double> values{ucell.lat0, ucell.omega, lat.e11, lat.e12, lat.e13,
                               lat.e21, lat.e22, lat.e23, lat.e31, lat.e32, lat.e33,
                               double(nspin), double(calculate_force), double(calculate_stress), double(unfolded_td),
                               double(kv.nmp[0]), double(kv.nmp[1]), double(kv.nmp[2]), double(ucell.nat)};
    const std::size_t size = values.size() + 4 * ucell.nat + 3 * kv.kvec_c_full.size();
    values.reserve(size);
    for (int iat = 0; iat < ucell.nat; ++iat)
    {
        const int type = ucell.iat2it[iat];
        const ModuleBase::Vector3<double>& tau = ucell.atoms[type].tau[ucell.iat2ia[iat]];
        values.insert(values.end(), {double(type), tau.x, tau.y, tau.z});
    }
    for (const ModuleBase::Vector3<double>& k : kv.kvec_c_full)
    {
        values.insert(values.end(), {k.x, k.y, k.z});
    }
    return values;
}

double default_spencer_rcut(const UnitCell& ucell, const K_Vectors& kv)
{
    return std::pow(0.75 * kv.get_nkstot_nospin() * ucell.omega / (ModuleBase::PI), 1.0 / 3.0);
}

CoulombParam build_center2_cut_coulomb_param(const CoulombParam& coulomb_param,
                                             const UnitCell& ucell,
                                             const K_Vectors& kv,
                                             bool* synthesized_rcut)
{
    CoulombParam center2_param = RI_Util::update_coulomb_param(coulomb_param, ucell, &kv);
    const double fallback_rcut = default_spencer_rcut(ucell, kv);
    bool used_fallback_rcut = false;

    for (std::pair<const Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string, std::string>>>& param_list: center2_param)
    {
        if (param_list.first != Conv_Coulomb_Pot_K::Coulomb_Type::Fock)
        {
            continue;
        }
        for (std::map<std::string, std::string>& param: param_list.second)
        {
            const std::map<std::string, std::string>::iterator cut_radius_policy = param.find("rpa_cut_radius");
            if (cut_radius_policy != param.end() && cut_radius_policy->second == "inscribed")
            {
                const std::array<std::array<double, 3>, 3> cut_bvk_lattice = {{
                    {{ucell.lat0 * kv.nmp[0] * ucell.a1.x, ucell.lat0 * kv.nmp[0] * ucell.a1.y, ucell.lat0 * kv.nmp[0] * ucell.a1.z}},
                    {{ucell.lat0 * kv.nmp[1] * ucell.a2.x, ucell.lat0 * kv.nmp[1] * ucell.a2.y, ucell.lat0 * kv.nmp[1] * ucell.a2.z}},
                    {{ucell.lat0 * kv.nmp[2] * ucell.a3.x, ucell.lat0 * kv.nmp[2] * ucell.a3.y, ucell.lat0 * kv.nmp[2] * ucell.a3.z}}
                }};
                std::ostringstream cut_radius_text;
                cut_radius_text.precision(17);
                cut_radius_text << Conv_Coulomb_Pot_K::bvk_inscribed_radius(cut_bvk_lattice);
                param["Rcut"] = cut_radius_text.str();
            }
            std::map<std::string, std::string>::iterator rcut_it = param.find("Rcut");
            if (rcut_it == param.end() || rcut_it->second.empty())
            {
                param["Rcut"] = ModuleBase::GlobalFunc::TO_STRING(fallback_rcut);
                used_fallback_rcut = true;
            }
            const std::map<std::string, std::string>::iterator cut_mode = param.find("rpa_cut_coulomb");
            if (cut_mode != param.end())
            {
                std::cout << "RPA cut Coulomb: mode=" << cut_mode->second
                          << " radius=" << param.at("rpa_cut_radius")
                          << " Rcut_bohr=" << param.at("Rcut")
                          << " width=" << param.at("rpa_cut_width") << std::endl;
            }
        }
    }

    if (synthesized_rcut != nullptr)
    {
        *synthesized_rcut = used_fallback_rcut;
    }
    return center2_param;
}
}
