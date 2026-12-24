//=======================
// AUTHOR : Peize Lin
// DATE :   2022-08-17
//=======================

#include "matrix_orbs11.h"

#include "exx_abfs_ctor_orbs.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"

void Matrix_Orbs11::init(
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& orb_A,
    const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& orb_B,
    const UnitCell& ucell,
    const LCAO_Orbitals& orb,
    const double kmesh_times)
{
    ModuleBase::TITLE("Matrix_Orbs11", "init");
    ModuleBase::timer::start("Matrix_Orbs11", "init");

    this->lat0 = &ucell.lat0;

    const int Lmax = std::max({ Exx_Abfs::Construct_Orbs::get_Lmax(orb_A), Exx_Abfs::Construct_Orbs::get_Lmax(orb_B) });
    const int Lmax_used = Exx_Abfs::Construct_Orbs::get_Lmax(orb_A) + Exx_Abfs::Construct_Orbs::get_Lmax(orb_B);

    //=========================================
    // (3) make Gaunt coefficients table
    //=========================================
    if(!this->MGT)
        { this->MGT = std::make_shared<ORB_gaunt_table>(); }
    if(this->MGT->get_Lmax_Gaunt_CH() < Lmax)
        { this->MGT->init_Gaunt_CH(Lmax); }
    if(this->MGT->get_Lmax_Gaunt_Coefficients() < Lmax)
        { this->MGT->init_Gaunt(Lmax); }

    const double dr = orb.get_dR();
    const double dk = orb.get_dk();
    const int kmesh = orb.get_kmesh() * kmesh_times + 1;
    const double rmax
        = Exx_Abfs::Construct_Orbs::get_Rmax(orb_A)
        + Exx_Abfs::Construct_Orbs::get_Rmax(orb_B);
    // The radial tables of the orbital pairs are read up to
    // Center2_Orb::get_rmesh, so the Bessel table must have that length.
    const int Rmesh = Center2_Orb::get_bessel_table_length(rmax, dr);
    Center2_Orb::init_Table_Spherical_Bessel(Lmax_used,
                                             dr,
                                             dk,
                                             kmesh,
                                             Rmesh,
                                             psb_);

    for (size_t TA = 0; TA != orb_A.size(); ++TA) {
        for (size_t TB = 0; TB != orb_B.size(); ++TB) {
            for (int LA = 0; LA != orb_A[TA].size(); ++LA) {
                for (size_t NA = 0; NA != orb_A[TA][LA].size(); ++NA) {
                    for (int LB = 0; LB != orb_B[TB].size(); ++LB) {
                        for (size_t NB = 0; NB != orb_B[TB][LB].size(); ++NB) {
                            center2_orb11_s[TA][TB][LA][NA][LB].insert(std::make_pair(
                                NB,
                                Center2_Orb::Orb11(orb_A[TA][LA][NA], orb_B[TB][LB][NB], psb_, *this->MGT)));
    }}}}}}

    ModuleBase::timer::end("Matrix_Orbs11", "init");
}

/*
void Matrix_Orbs11::init_radial(const LCAO_Orbitals& orb_A, const LCAO_Orbitals& orb_B)
{
    ModuleBase::TITLE("Matrix_Orbs11", "init_radial");
    ModuleBase::timer::start("Matrix_Orbs11", "init_radial");
    for (size_t TA = 0; TA != orb_A.get_ntype(); ++TA) {
        for (size_t TB = 0; TB != orb_B.get_ntype(); ++TB) {
            for (int LA = 0; LA <= orb_A.Phi[TA].getLmax(); ++LA) {
                for (size_t NA = 0; NA != orb_A.Phi[TA].getNchi(LA); ++NA) {
                    for (int LB = 0; LB <= orb_B.Phi[TB].getLmax(); ++LB) {
                        for (size_t NB = 0; NB != orb_B.Phi[TB].getNchi(LB); ++NB) {
                            center2_orb11_s[TA][TB][LA][NA][LB].insert(
                                std::make_pair(NB,
                                               Center2_Orb::Orb11(orb_A.Phi[TA].PhiLN(LA, NA),
                                                                  orb_B.Phi[TB].PhiLN(LB, NB),
                                                                  psb_,
                                                                  *this->MGT)));
                        }
                    }
                }
            }
        }
    }
    ModuleBase::timer::end("Matrix_Orbs11", "init_radial");
}
*/

void Matrix_Orbs11::init_radial_table() { this->init_radial_table(false); }

void Matrix_Orbs11::init_radial_table(const bool use_gpu)
{
    const Parallel_Common::SharedMemoryContext private_storage;
    this->init_radial_table(use_gpu, private_storage);
}

void Matrix_Orbs11::init_radial_table(const bool use_gpu, const Parallel_Common::SharedMemoryContext& sharing)
{
    ModuleBase::TITLE("Matrix_Orbs11", "init_radial_table");
    ModuleBase::timer::start("Matrix_Orbs11", "init_radial_table");
    std::vector<Center2_Orb::Orb11 *> orbitals;
    for (auto& coA: center2_orb11_s) {
        for (auto& coB: coA.second) {
            for (std::pair<const int, std::map<std::size_t, std::map<int, std::map<std::size_t, Center2_Orb::Orb11>>>>& coC: coB.second) {
                for (std::pair<const std::size_t, std::map<int, std::map<std::size_t, Center2_Orb::Orb11>>>& coD: coC.second) {
                    for (std::pair<const int, std::map<std::size_t, Center2_Orb::Orb11>>& coE: coD.second) {
                        for (std::pair<const std::size_t, Center2_Orb::Orb11>& coF: coE.second) {
                            orbitals.push_back(&coF.second);
                        }
                    }
                }
            }
        }
    }
    Center2_Orb::Orb11::init_radial_table(orbitals, use_gpu, sharing);
    ModuleBase::timer::end("Matrix_Orbs11", "init_radial_table");
}

void Matrix_Orbs11::init_radial_table(const std::map<size_t, std::map<size_t, std::set<double>>>& Rs)
{
    ModuleBase::TITLE("Matrix_Orbs11", "init_radial_table_Rs");
    ModuleBase::timer::start("Matrix_Orbs11", "init_radial_table");
    const double lat0 = *this->lat0;
    for (const std::pair<const std::size_t, std::map<std::size_t, std::set<double>>>& RsA: Rs) {
        for (const std::pair<const std::size_t, std::set<double>>& RsB: RsA.second)
        {
            if (std::map<int, std::map<size_t, std::map<int, std::map<size_t, Center2_Orb::Orb11>>>>* const center2_orb11_sAB = static_cast<
                    std::map<int, std::map<size_t, std::map<int, std::map<size_t, Center2_Orb::Orb11>>>>* const>(
                    ModuleBase::GlobalFunc::MAP_EXIST(center2_orb11_s, RsA.first, RsB.first)))
            {
                std::set<size_t> radials;
                for (const double& R: RsB.second)
                {
                    const double position = R * lat0 / lcao_dr_;
                    const size_t iq = static_cast<size_t>(position);
                    for (size_t i = 0; i != 4; ++i) {
                        radials.insert(iq + i);
                    }
                }
                for (std::pair<const int, std::map<std::size_t, std::map<int, std::map<std::size_t, Center2_Orb::Orb11>>>>& coC: *center2_orb11_sAB) {
                    for (std::pair<const std::size_t, std::map<int, std::map<std::size_t, Center2_Orb::Orb11>>>& coD: coC.second) {
                        for (std::pair<const int, std::map<std::size_t, Center2_Orb::Orb11>>& coE: coD.second) {
                            for (std::pair<const std::size_t, Center2_Orb::Orb11>& coF: coE.second) {
                                coF.second.init_radial_table(radials);
                            }
                        }
                    }
                }
            }
        }
}
    ModuleBase::timer::end("Matrix_Orbs11", "init_radial_table");
}
