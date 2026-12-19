
#ifndef EXX_ROTATE_ABFS_H
#define EXX_ROTATE_ABFS_H

#include "lri_cv.h"
#include "source_hamilt/module_xc/exx_info_ri.h"
// #include "module_xc/exx_info.h"
// #include "module_basis/module_ao/orb_atomic_lm.h"
#include "exx_lri.h"
// #include "module_ri/exx_lri.h"
// #include <RI/physics/Exx.h>
#include <RI/ri/RI_Tools.h>
#include <array>
#include <map>
#include <mpi.h>
#include <vector>

template <typename Tdata>
class Moment_abfs
{
  private:
    using TA = int;
    using Tcell = int;
    static constexpr std::size_t Ndim = 3;
    using TC = std::array<Tcell, Ndim>;
    using Tq = std::array<double, Ndim>;
    using TAC = std::pair<TA, TC>;
    using TAq = std::pair<TA, Tq>;

  public:
    Moment_abfs(Exx_Info_RI& info_in) : info(info_in) {};
    ~Moment_abfs() {};
    void cal_VR(
        const UnitCell& ucell,
        const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& orb_in,
        const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA, std::array<Tcell, Ndim>>>>>& list_r,
        const std::vector<double>& orb_cutoff,
        const double Rc,
        LRI_CV<Tdata>& cv,
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_cut,
        // apply_cutoff: no, evaluate every block, whatever its distance.
        // write_vws: no, do not fill the Vws table of the LRI coefficients.
        // allow_insert: no, do not add blocks to Vs_cut.
        // value_scale multiplies every block.
        // ignore_upper_coulomb_cutoff: no, drop blocks beyond the Coulomb cutoff.
        const bool apply_cutoff,
        const bool write_vws,
        const bool allow_insert,
        const double value_scale,
        const bool ignore_upper_coulomb_cutoff); ///< no: drop blocks beyond the Coulomb cutoff
    void discard0_VR(
        const UnitCell& ucell,
        const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& orb_in,
        const std::pair<std::vector<TA>, std::vector<std::vector<std::pair<TA, std::array<Tcell, Ndim>>>>>& list_r,
        const std::vector<double>& orb_cutoff,
        const double Rc,
        LRI_CV<Tdata>& cv,
        std::map<TA, std::map<TAC, RI::Tensor<Tdata>>>& Vs_cut);
    void cal_multipole(const std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& orb_in);
    void rotate_abfs(std::vector<std::vector<std::vector<Numerical_Orbital_Lm>>>& orb_in);
    double sum_triple_Y_YLM_real(int l1,
                                 int m1, // real m1, not index
                                 int l2,
                                 int m2,                         // real m2, not index
                                 const std::vector<double>& rly, // real Y_LM(R)
                                 const ORB_gaunt_table& MGT,
                                 const double distance);
    double cal_cl1l2(int l1, int l2) const;
    /// double factorial
    double dfact(const int& l) const;
    int factorial(const int& n) const;
    double ln_factorial(int n) const;

    void out_pure_ri_tensor(const std::string fn, RI::Tensor<std::complex<double>>& olp, const double threshold);
    void out_pure_ri_tensor(const std::string fn, RI::Tensor<double>& olp, const double threshold);

    std::vector<std::vector<std::vector<double>>> multipole;

  private:
    // std::map<TA, std::map<TAC, RI::Tensor<Tdata>>> VR;
    // WARNING: reference to Exx_Info_RI.
    // Must not outlive the Exx_Info_RI passed to the constructor.
    Exx_Info_RI& info;
};
#include "exx_rotate_abfs.hpp"

#endif
