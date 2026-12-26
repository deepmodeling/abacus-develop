//=======================
// AUTHOR : Peize Lin
// DATE :   2022-08-17
//=======================

#ifndef EXX_LRI_H
#define EXX_LRI_H

#include "lri_cv.h"
#include "ewald_vq.h"
#include "exx_lri_detail.h"
#include "source_hamilt/module_xc/exx_info.h"
#include "source_basis/module_ao/orb_atomic_lm.h"
#include "source_base/matrix.h"
#include "source_base/tool_title.h"
#include "source_base/timer.h"
#include "source_io/module_parameter/input_parameter.h"
#include <RI/physics/Exx.h>

#include <vector>
#include <array>
#include <map>
#include <deque>
#include <mpi.h>

#include "module_exx_symmetry/symm_rotation.h"

    class Parallel_Orbitals;

    template<typename T, typename Tdata>
    class RPA_LRI;

    template<typename T, typename Tdata>
    class Exx_LRI_Interface;

    namespace LR
    {
        template<typename T>
        class OperatorLREXX;
    }

template<typename Tdata>
class Exx_Obj
{
    // match with Conv_Coulomb_Pot_K::Coulomb_Method
    public:
        LRI_CV<Tdata> cv;
        Ewald_Vq<Tdata> evq;
        std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> abfs_ccp;
};

template<typename Tdata>
class Exx_LRI
{
private:
    using TA = int;
    using Tcell = int;
    static constexpr std::size_t Ndim = 3;
    using TC = std::array<Tcell,Ndim>;
    using TAC = std::pair<TA,TC>;
    using TatomR = std::array<double,Ndim>;		// tmp

public:
    using CoulombSettings = std::map<Conv_Coulomb_Pot_K::Coulomb_Method,
                                    std::pair<bool,
                                              std::map<Conv_Coulomb_Pot_K::Coulomb_Type,
                                                       std::vector<std::map<std::string, std::string>>>>>;

    Exx_LRI(const Exx_Info_RI& info_in) :info(info_in) {}
    Exx_LRI operator=(const Exx_LRI&) = delete;
    Exx_LRI operator=(Exx_LRI&&);

    // accessors used by the LR-TDDFT analytical-gradient module
    RI::Exx<TA, Tcell, Ndim, Tdata>& get()
    {
        // A caller may keep this reference and replace geometry packs later.
        ion_cache_.expose();
        return this->exx_lri;
    }
    const Exx_Info_RI& get_info() const
    {
        return this->info;
    }
    const MPI_Comm& get_mpi_comm() const
    {
        return this->mpi_comm;
    }

    // Share read-only geometry tensors, but keep all electronic work buffers independent.
    std::shared_ptr<Exx_LRI<Tdata>> make_lr_workspace(const UnitCell& ucell,
                                                   const K_Vectors& kv,
                                                   const bool use_gpu) const;

    // Configure the independent LR exchange engine before using its geometry tensors.
    void configure_lr_contractions(const bool use_gpu);

    void init(
        const MPI_Comm &mpi_comm_in,
        const UnitCell &ucell,
        const K_Vectors &kv_in,
        const LCAO_Orbitals& orb,
        const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& abfs_in = {});
    void init(
        const MPI_Comm &mpi_comm_in,
        const UnitCell &ucell,
        const K_Vectors &kv_in,
        const LCAO_Orbitals &orb,
        const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> &abfs_in,
        const bool use_gpu);
    /// Refresh changed Coulomb kernels while retaining the initialized basis and Gaunt table.
    void refresh_coulomb(
        const UnitCell &ucell,
        const LCAO_Orbitals &orb,
        const CoulombSettings &settings,
        const bool use_gpu)
    {
        ModuleBase::TITLE("Exx_LRI", "refresh_coulomb");
        ModuleBase::timer::start("Exx_LRI", "refresh_coulomb");
        ion_cache_.clear();
        rebuild_coulomb(ucell, orb, settings, use_gpu);
        this->coulomb_settings = settings;
        ModuleBase::timer::end("Exx_LRI", "refresh_coulomb");
    }
    void init_spencer(const MPI_Comm& mpi_comm_in,
                      const UnitCell& ucell,
                      const K_Vectors& kv_in,
                      const LCAO_Orbitals& orb,
                      const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& abfs_in = {});
    void cal_exx_ions(const UnitCell& ucell, const Input_para& input, const bool write_cv)
    {
        const bool unfolded_td = this->info.unfold_hybrid_images && input.esolver_type == "tddft";
        std::vector<double> candidate = ExxLriDetail::IonCache::signature(
            ucell, *p_kv, input.nspin, input.cal_force, input.cal_stress, unfolded_td);
        if (ion_cache_.reusable(candidate, write_cv, mpi_comm))
        {
            return;
        }
        ion_cache_.clear();
        cal_exx_ions(ucell, write_cv, input.cal_force, input.cal_stress, unfolded_td);
        ion_cache_.commit(candidate);
    }
    void cal_cut_coulomb_cs(
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_cut_IJR,
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Cs,
        const UnitCell& ucell,
        const bool write_cv = false);
    void cal_ewald_coulomb(
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_full_IJR,
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Cs,
        const UnitCell& ucell,
        const bool write_cv = false);
    void cal_exx_elec(
        const std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>>& Ds,
        const UnitCell& ucell,
        const Parallel_Orbitals& pv,
        const ModuleSymmetry::Symmetry_rotation* p_symrot = nullptr);
    // (nspin=4) real-space symmetry EXX: the spinor H(R) rotation couples the 4 spin channels via
    // the SU(2) part U(isym), so the 4 channels must be rotated together (not one-per-outer-loop).
    // Gathers the irreducible Hs of all 4 channels, calls Symmetry_rotation::restore_HR_nspin4, then
    // finishes energy/gather per channel. Called from cal_exx_elec when p_symrot && nspin==4.
    void cal_exx_elec_soc(
        const std::vector<std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>>& Ds,
        const UnitCell& ucell,
        const std::vector<std::tuple<std::set<TA>, std::set<TA>>>& judge,
        const ModuleSymmetry::Symmetry_rotation* p_symrot);
    void cal_exx_force(const int& nat);
    void cal_exx_stress(const double& omega, const double& lat0);

    void reset_Cs(const std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Cs_in)
    {
        ion_cache_.clear();
        this->exx_lri.set_Cs(Cs_in, this->info.C_threshold);
    }
    void reset_Vs(const std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_in)
    {
        ion_cache_.clear();
        this->exx_lri.set_Vs(Vs_in, this->info.V_threshold);
    }
    //std::vector<std::vector<int>> get_abfs_nchis() const;

    std::vector< std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>> Hexxs;
    double Eexx = 0.0; // initialize: in the HexxR-restart branch (init_chg=file) Eexx is
                       // never computed, and OperatorEXX still reads get_Eexx() for the NSCF
                       // energy report; leaving it uninitialized leaked an indeterminate value.
    ModuleBase::matrix force_exx;
    ModuleBase::matrix stress_exx;

    void post_process_Hexx(std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Hexxs_io) const;
    double post_process_Eexx(const double& Eexx_in) const;

    int abfs_Lmax() const { return abfs_Lmax_; }
    const Exx_Info_RI& get_info_ri() const { return info; }
    void finish_cuda_pool() { cuda_pool_.release(true); }
    const std::array<int, 3>& hybrid_images_period() const { return hybrid_images_period_; }

private:
    friend class IonCacheTest;
    void rebuild_coulomb(const UnitCell& ucell, const LCAO_Orbitals& orb,
                         const CoulombSettings& settings, bool use_gpu);
    // The RI thresholds, radial mesh, real/complex and unfolded-image modes
    // are fixed for this instance. Basis/kernel initialization invalidates the snapshot.
    const Exx_Info_RI info;
    ExxLriDetail::IonCache ion_cache_;
    void cal_exx_ions(const UnitCell& ucell, bool write_cv, bool calculate_force, bool calculate_stress, bool unfolded_td);
    ExxLriDetail::CudaPool cuda_pool_;
    std::array<int, 3> hybrid_images_period_{{1, 1, 1}};
    int abfs_Lmax_ = 0;
    MPI_Comm mpi_comm;
    const K_Vectors *p_kv = nullptr;
    std::shared_ptr<ORB_gaunt_table> MGT;
    std::vector<double> orb_cutoff_;

    std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> lcaos;
    std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> abfs;
    //std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>> abfs_ccp;
    std::map<Conv_Coulomb_Pot_K::Coulomb_Method, Exx_Obj<Tdata>> exx_objs;
    //LRI_CV<Tdata> cv;
    RI::Exx<TA,Tcell,Ndim,Tdata> exx_lri;
    CoulombSettings coulomb_settings;

    friend class ExxLRWorkspaceTest;
    friend class RPA_LRI<double, Tdata>;
    friend class RPA_LRI<std::complex<double>, Tdata>;
    friend class Exx_LRI_Interface<double, Tdata>;
    friend class Exx_LRI_Interface<std::complex<double>, Tdata>;
    friend class LR::OperatorLREXX<double>;
    friend class LR::OperatorLREXX<std::complex<double>>;
};

#include "exx_lri.hpp"

#endif
