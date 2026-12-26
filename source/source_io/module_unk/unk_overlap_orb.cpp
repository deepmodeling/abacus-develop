#include "unk_overlap_lcao.h"

#include <algorithm>

void unkOverlap_lcao::init_orbitals(const LCAO_Orbitals& orb, const bool cal_force)
{
    const int ntype = orb.get_ntype();
    int lmax = -1;
    double cutoff = 0.0;
    rcut_orb_.resize(ntype);
    for (int it = 0; it < ntype; ++it)
    {
        lmax = std::max(lmax, orb.Phi[it].getLmax());
        rcut_orb_[it] = orb.Phi[it].getRcut();
        cutoff = std::max(cutoff, rcut_orb_[it]);
    }

    const double dr = orb.get_dR();
    const double dk = orb.get_dk();
    const int kmesh = orb.get_kmesh() * 4 + 1;
    const double pair_cutoff = 2 * cutoff;
    const double rmax = std::max(orb.get_Rmax(), pair_cutoff);
    // The position operator contributes one additional angular momentum.
    const int gaunt_lmax = lmax + 1;
    const int pair_lmax = 2 * lmax + 1;
    const Center2_Orb::RadialBesselTable bessel_table
        = Center2_Orb::init_Table_Spherical_Bessel(pair_lmax, dr, dk, kmesh, rmax);
    ModuleBase::Ylm::set_coefficients();
    MGT.init_Gaunt_CH(gaunt_lmax);
    MGT.init_Gaunt(gaunt_lmax);

    const int atom_type_index = 0;
    const int s_orbital_l = 0;
    const int first_chi = 0;
    const Numerical_Orbital_Lm& mesh = orb.Phi[atom_type_index].PhiLN(s_orbital_l, first_chi);
    const int position_l = 1;
    const int position_chi = 1;
    const bool plot_orbital = false;
    const bool use_bessel_pool = true;
    orb_r.set_orbital_info(mesh.getLabel(),
                           atom_type_index,
                           position_l,
                           position_chi,
                           mesh.getNr(),
                           mesh.getRab(),
                           mesh.getRadial(),
                           Numerical_Orbital_Lm::Psi_Type::Psi,
                           mesh.getRadial(),
                           mesh.getNk(),
                           mesh.getDk(),
                           mesh.getDruniform(),
                           plot_orbital,
                           use_bessel_pool,
                           cal_force);

    center2_orb11.clear();
    center2_orb21_r.clear();
    for (int ta = 0; ta < ntype; ++ta)
    {
        for (int tb = 0; tb < ntype; ++tb)
        {
            for (int la = 0; la <= orb.Phi[ta].getLmax(); ++la)
            {
                for (int na = 0; na < orb.Phi[ta].getNchi(la); ++na)
                {
                    const Numerical_Orbital_Lm& a = orb.Phi[ta].PhiLN(la, na);
                    for (int lb = 0; lb <= orb.Phi[tb].getLmax(); ++lb)
                    {
                        for (int nb = 0; nb < orb.Phi[tb].getNchi(lb); ++nb)
                        {
                            const Numerical_Orbital_Lm& b = orb.Phi[tb].PhiLN(lb, nb);
                            Center2_Orb::Orb11 overlap(a, b, bessel_table, MGT);
                            Center2_Orb::Orb21 position(a, orb_r, b, bessel_table, MGT);
                            overlap.init_radial_table();
                            position.init_radial_table();
                            center2_orb11[ta][tb][la][na][lb].emplace(nb, std::move(overlap));
                            center2_orb21_r[ta][tb][la][na][lb].emplace(nb, std::move(position));
                        }
                    }
                }
            }
        }
    }
}
