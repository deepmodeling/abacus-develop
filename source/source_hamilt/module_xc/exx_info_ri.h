#ifndef EXX_INFO_RI_H
#define EXX_INFO_RI_H

#include "coulomb_config.h"

#include <map>
#include <string>
#include <vector>

struct Exx_Info_RI
{
    std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string, std::string>>> coulomb_param;

    bool real_number = false;
    bool has_initial_dm = false; ///< Build the first Hexx from DM(k) or input wavefunctions.
    bool unfold_hybrid_images = false;
    bool coul_moment = false;
    bool rotate_abfs = false;

    double pca_threshold = 0;
    std::vector<std::string> files_abfs;
    std::vector<std::string> files_shrink_abfs;
    double C_threshold = 0;
    double V_threshold = 0;
    double dm_threshold = 0;
    double C_grad_threshold = 0;
    double V_grad_threshold = 0;
    double C_grad_R_threshold = 0;
    double V_grad_R_threshold = 0;
    double ccp_rmesh_times = 10;
    bool exx_symmetry_realspace = true;
    double kmesh_times = 4;
    double Cs_inv_thr = -1;

    double shrink_abfs_pca_thr = -1;
    double shrink_LU_inv_thr = 1e-6;
    double multip_moments_threshold = 1e-10;
    double exx_cs_inv_thr = -1;

    double ewald_lambda = 1.0;
    /// Number of periodic directions of the Ewald sums: 3 for a bulk
    /// cell and 2 for a slab periodic in the x-y plane.
    int ewald_dimension = 3;
    int abfs_Lmax = 0;
};

#endif
