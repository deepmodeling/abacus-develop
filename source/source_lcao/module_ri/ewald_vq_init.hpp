#ifndef EWALD_VQ_INIT_HPP
#define EWALD_VQ_INIT_HPP

//=======================
// AUTHOR : jiyy
// DATE :   2024-03-08
//=======================

// Initialisation of Ewald_Vq: the orbitals, the distribution of the atoms,
// the auxiliary basis and its Gaussian images.
// Ewald_Vq is a template, so its members are defined in headers.

#include "ewald_vq.h"
#include "lri_cv_tools.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include <RI/distribute/Distribute_Equally.h>

#include "exx_abfs_ctor_orbs.h"
#include "singular_value.h"
#include "source_basis/module_ao/elem_basis_idx_orb.h"
#include "source_base/element_basis_index.h"
#include "source_base/module_math/math_integral.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include "ewald_gamma_g0.h"
#include "ewald_tail_utils.h"

template<typename Tdata>
Ewald_Vq<Tdata>::Ewald_Vq(){}

template <typename Tdata>
void Ewald_Vq<Tdata>::init(const UnitCell& ucell,
                           const LCAO_Orbitals& orb,
                           const MPI_Comm& mpi_comm_in,
                           const K_Vectors* kv_in,
                           std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& lcaos_in,
                           std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& abfs_in,
                           const std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string,std::string>>> &coulomb_param_in,
                           std::shared_ptr<ORB_gaunt_table> MGT_in,
                           const double &ccp_rmesh_times_in,
                           const double &kmesh_times_in,
                           const int abfs_Lmax_in,
                           const Exx_Info_RI& info)
{
    ModuleBase::TITLE("Ewald_Vq", "init");
    ModuleBase::timer::start("Ewald_Vq", "init");

    this->mpi_comm = mpi_comm_in;
    this->p_kv = kv_in;
    this->nks0 = this->p_kv->get_nkstot_nospin();
    this->kvec_c.resize(this->nks0);
    this->ccp_rmesh_times = ccp_rmesh_times_in;
    this->abfs_Lmax = abfs_Lmax_in;
    this->coulomb_param = coulomb_param_in;
    // The width of the Gaussian and the mode of the tail check are set by the
    // exchange term and by the fixed settings of the check.
    this->ewald_lambda = info.ewald_lambda;
    this->ewald_dimension = info.ewald_dimension;
    this->tail_mode_ = EwaldVqDetail::parse_tail_mode(EwaldVqDetail::tail_settings().mode);
    this->p_info_ri = &info;
    this->abfs = abfs_in;
    this->abfs_rcut = Exx_Abfs::Construct_Orbs::get_Rcut(abfs_in);
    // The sum of the Fock alpha scales the analytic multipole blocks.
    this->bare_multipole_scale = EwaldVqDetail::fock_alpha_sum(this->coulomb_param);

    this->g_lcaos = this->init_gauss(lcaos_in);
    this->g_abfs = this->init_gauss(abfs_in);
    // In the adaptive modes the exact radial mesh of the auxiliary basis is
    // enlarged so that the bare and the Gaussian pair ranges coincide.
    double exact_ccp_rmesh_times = this->ccp_rmesh_times;
    if (EwaldVqDetail::uses_adaptive_realspace_range(this->tail_mode_))
    {
        exact_ccp_rmesh_times = EwaldVqDetail::adaptive_exact_rmesh_times(this->ccp_rmesh_times,
                                                                           Exx_Abfs::Construct_Orbs::get_Rcut(lcaos_in),
                                                                           Exx_Abfs::Construct_Orbs::get_Rcut(abfs_in));
    }
    this->g_abfs_ccp = Conv_Coulomb_Pot_K::cal_orbs_ccp(this->g_abfs,
                                                        this->coulomb_param,
                                                        exact_ccp_rmesh_times);
    this->multipole = Exx_Abfs::Construct_Orbs::get_multipole(abfs_in);
    this->s_second_moment.clear();
    this->s_second_moment.resize(abfs_in.size());
    for (std::size_t type = 0; type != abfs_in.size(); ++type)
    {
        if (abfs_in[type].empty())
        {
            continue;
        }
        this->s_second_moment[type].resize(abfs_in[type][0].size(), 0.0);
        for (std::size_t n = 0; n != abfs_in[type][0].size(); ++n)
        {
            const Numerical_Orbital_Lm& orb_lm = abfs_in[type][0][n];
            const int nr = orb_lm.getNr();
            std::vector<double> integrand(static_cast<std::size_t>(nr), 0.0);
            for (int ir = 0; ir != nr; ++ir)
            {
                const double r = orb_lm.getRadial(ir);
                integrand[static_cast<std::size_t>(ir)] = orb_lm.getPsi(ir) * r * r * r * r;
            }
            ModuleBase::Integral::Simpson_Integral(nr,
                                                   integrand.data(),
                                                   orb_lm.getRab(),
                                                   this->s_second_moment[type][n]);
        }
    }
    this->lcaos_rcut = Exx_Abfs::Construct_Orbs::get_Rcut(lcaos_in);
    this->g_lcaos_rcut = Exx_Abfs::Construct_Orbs::get_Rcut(this->g_lcaos);
    this->g_abfs_rcut = Exx_Abfs::Construct_Orbs::get_Rcut(this->g_abfs);
    this->g_abfs_ccp_rcut = Exx_Abfs::Construct_Orbs::get_Rcut(this->g_abfs_ccp);

    const ModuleBase::Element_Basis_Index::Range range_abfs = ModuleBase::Element_Basis_Index::construct_range(abfs_in);
    this->index_abfs = ModuleBase::Element_Basis_Index::construct_index(range_abfs);

    this->cv.set_orbitals(
        ucell,
        orb,
        this->g_lcaos,
        this->g_abfs,
        this->g_abfs_ccp,
        kmesh_times_in,
        MGT_in,
        false,
        false);
    this->gaunt.create(MGT_in->Gaunt_Coefficients.getBound1(),
                       MGT_in->Gaunt_Coefficients.getBound2(),
                       MGT_in->Gaunt_Coefficients.getBound3());
    this->gaunt = MGT_in->Gaunt_Coefficients;

    this->atoms_vec.resize(ucell.nat);
    std::iota(this->atoms_vec.begin(), this->atoms_vec.end(), 0);
    this->nmp = {this->p_kv->nmp[0], this->p_kv->nmp[1], this->p_kv->nmp[2]};

    if (this->ewald_dimension != 3)
    {
        this->check_slab(ucell);
    }

    ModuleBase::timer::end("Ewald_Vq", "init");
}

template <typename Tdata>
void Ewald_Vq<Tdata>::check_slab(const UnitCell& ucell) const
{
    if (this->ewald_dimension != 2)
    {
        ModuleBase::WARNING_QUIT("Ewald_Vq::init", "exx_ewald_dim must be 2 or 3");
    }
    const double eps = 1e-10;
    const ModuleBase::Vector3<double>& a1 = ucell.a1;
    const ModuleBase::Vector3<double>& a2 = ucell.a2;
    const ModuleBase::Vector3<double>& a3 = ucell.a3;
    const double a3_norm = a3.norm();
    // The slab sums assume that the periodic plane is the x-y plane and that
    // the non-periodic direction is z.
    if (this->nmp[2] != 1)
    {
        ModuleBase::WARNING_QUIT("Ewald_Vq::init", "exx_ewald_dim=2 needs a single k point along z");
    }
    // kvec_c_full holds Cartesian coordinates (in units of 2 pi / a0), so
    // convert them back to direct coordinates before comparing with the mesh.
    const ModuleBase::Matrix3 lattice_t = ucell.latvec.Transpose();
    for (const ModuleBase::Vector3<double>& kvec : this->p_kv->kvec_c_full)
    {
        const ModuleBase::Vector3<double> kd = kvec * lattice_t;
        if (std::abs(kd.z) > eps)
        {
            ModuleBase::WARNING_QUIT("Ewald_Vq::init", "exx_ewald_dim=2 needs k points without an offset along z");
        }
        // The two-dimensional Massidda correction assumes the Gamma-centered
        // Monkhorst-Pack mesh, whose k points are integer multiples of the
        // reciprocal vectors divided by the mesh. A shifted mesh has no
        // Gamma point, so its transfer grid needs a different treatment.
        const double kx = kd.x * this->nmp[0];
        const double ky = kd.y * this->nmp[1];
        if (std::abs(kx - std::round(kx)) > eps || std::abs(ky - std::round(ky)) > eps)
        {
            ModuleBase::WARNING_QUIT("Ewald_Vq::init",
                                     "exx_ewald_dim=2 needs a Gamma-centered Monkhorst-Pack mesh");
        }
    }
    if (std::abs(a1.z) > eps || std::abs(a2.z) > eps || std::abs(a3.x) > eps || std::abs(a3.y) > eps
        || std::abs(a1 * a3) > eps * a1.norm() * a3_norm || std::abs(a2 * a3) > eps * a2.norm() * a3_norm)
    {
        ModuleBase::WARNING_QUIT("Ewald_Vq::init",
                                 "exx_ewald_dim=2 needs the lattice vectors a1 and a2 in the x-y plane "
                                 "and a3 along z");
    }
}

template <typename Tdata>
void Ewald_Vq<Tdata>::init_ions(const UnitCell& ucell, const TC& period_Vs_NAO,
                               const ExxDistribution::Lists& partition)
{
    ModuleBase::TITLE("Ewald_Vq", "init_ions");
    ModuleBase::timer::start("Ewald_Vq", "init_ions");

    ExxDistribution::assign_ewald(partition, this->list_A0, this->list_A1);

    const std::array<int, 1> Nks = {this->nks0};
    const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA, TK>>>> list_As_Vq
        = RI::Distribute_Equally::distribute_atoms_periods(this->mpi_comm, this->atoms_vec, Nks, 2, false);
    this->list_A0_k = list_As_Vq.first;
    this->list_A1_k = list_As_Vq.second[0];

    const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA, TC>>>> list_As_Vs_atoms
        = RI::Distribute_Equally::distribute_atoms(this->mpi_comm, this->atoms_vec, period_Vs_NAO, 2, false);
    this->list_A0_pair_R = list_As_Vs_atoms.first;
    this->list_A1_pair_R = list_As_Vs_atoms.second[0];
    if (this->ewald_dimension == 2)
    {
        // A slab has no images along z, so the short-range sum runs over the
        // cells with R_z = 0 only.
        const std::vector<TAC> all_cells = this->list_A1_pair_R;
        this->list_A1_pair_R.clear();
        for (const TAC& jr : all_cells)
        {
            if (jr.second[2] == 0)
            {
                this->list_A1_pair_R.push_back(jr);
            }
        }
    }

    const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA, TC>>>> list_As_Vs_atoms_period
        = RI::Distribute_Equally::distribute_atoms(this->mpi_comm, this->atoms_vec, this->nmp, 2, false);
    this->list_A0_pair_R_period = list_As_Vs_atoms_period.first;
    this->list_A1_pair_R_period = list_As_Vs_atoms_period.second[0];

    const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA, TK>>>> list_As_Vq_atoms
        = RI::Distribute_Equally::distribute_atoms(this->mpi_comm, this->atoms_vec, Nks, 2, false);
    this->list_A0_pair_k = list_As_Vq_atoms.first;
    this->list_A1_pair_k = list_As_Vq_atoms.second[0];

    // The Fourier sum of the Ewald method runs over the full mesh, so the
    // table of k points must hold the complete mesh here.
    if (this->p_kv->kvec_c_full.size() < static_cast<std::size_t>(this->nks0))
    {
        ModuleBase::WARNING_QUIT("Ewald_Vq::init_ions",
                                 "The table of k points holds " + std::to_string(this->p_kv->kvec_c_full.size())
                                     + " k points, but the Ewald sum needs the full mesh of "
                                     + std::to_string(this->nks0) + " k points.");
    }
    for (size_t ik = 0; ik != this->nks0; ++ik)
        this->kvec_c[ik] = this->p_kv->kvec_c_full[ik];

    std::vector<ModuleBase::Vector3<double>> neg_kvec(this->nks0);
    std::transform(this->kvec_c.begin(),
                   this->kvec_c.end(),
                   neg_kvec.begin(),
                   [](ModuleBase::Vector3<double>& vec) -> ModuleBase::Vector3<double> { return -vec; });
    this->gaussian_abfs.set_slab_only(this->ewald_dimension == 2);
    this->gaussian_abfs.init(ucell, 2 * this->abfs_Lmax + 1, neg_kvec, ucell.G, this->ewald_lambda);

    ModuleBase::timer::end("Ewald_Vq", "init_ions");
}

template<typename Tdata>
Ewald_Vq<Tdata>::~Ewald_Vq(){}

template <typename Tdata>
double Ewald_Vq<Tdata>::get_singular_chi(const UnitCell& ucell, const std::vector<std::map<std::string,std::string>>& param_list,
                                        const double& qdiv, Gaussian_Abfs::Strain* dchi)
{
    ModuleBase::TITLE("Ewald_Vq", "get_singular_chi");
    ModuleBase::timer::start("Ewald_Vq", "get_singular_chi");

    double chi = 0.0;
    for(const std::map<std::string, std::string>& param : param_list)
    {
        if(param.at("singularity_correction") == "carrier")
        {
            if (this->ewald_dimension == 2)
            {
                ModuleBase::WARNING_QUIT("Ewald_Vq::get_singular_chi",
                                         "exx_ewald_dim=2 supports the massidda singularity correction only");
            }
            chi = Singular_Value::cal_carrier(ucell, this->kvec_c, qdiv, 100, 30, 1e-6, 3, dchi);
        }
        else if(param.at("singularity_correction") == "massidda")
        {
            if (this->ewald_dimension == 2)
            {
                if (dchi != nullptr)
                {
                    this->require_three_dimensions("get_singular_chi");
                }
                chi = Singular_Value::cal_massidda_2d(ucell, this->nmp, 1.0, 5, 1e-4);
            }
            else
            {
                chi = Singular_Value::cal_massidda(ucell, this->nmp, qdiv, 1, 5, 1e-4, dchi);
            }
        }
        else
        {            
            throw std::domain_error(std::string(__FILE__) + " line " + std::to_string(__LINE__)
                                    + ": singularity_correction must be carrier or massidda");
        }
    }

    ModuleBase::timer::end("Ewald_Vq", "get_singular_chi");
    return chi;
}

template <typename Tdata>
std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> Ewald_Vq<Tdata>::init_gauss(
    std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& orb_in)
{
    std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> gauss;
    gauss.resize(orb_in.size());
    for (size_t T = 0; T != orb_in.size(); ++T)
    {
        gauss[T].resize(orb_in[T].size());
        for (size_t L = 0; L != orb_in[T].size(); ++L)
        {
            gauss[T][L].resize(orb_in[T][L].size());
            for (size_t N = 0; N != orb_in[T][L].size(); ++N)
            {
                gauss[T][L][N] = this->gaussian_abfs.Gauss(orb_in[T][L][N], this->ewald_lambda);
            }
        }
    }

    return gauss;
}

#endif
