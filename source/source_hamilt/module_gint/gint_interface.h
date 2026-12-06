#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_INTERFACE_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_INTERFACE_H

#include "gint_dm_layout.h"
#include "gint_type.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include <array>
#include <vector>

class Parallel_Orbitals;
class UnitCell;
class Grid_Driver;

namespace ModuleGint
{

class GintInfo;

// Overwrite caller-owned local buffers in the contiguous grid block layout.
void cal_gint_vl_local(const GintInfo &info, const double *vr_eff, const HContainer<double> &hr_layout,
                       double *hr_values);
void cal_gint_dvlocal_local(const GintInfo &info, const double *vr_eff, const HContainer<double> &hr_layout,
                            const std::array<double *, 3> &dhr_values, bool full_triangle);

// Project a scalar potential onto the AO blocks and add to hR.
void cal_gint_vl(const GintInfo &info, const double *vr_eff, HContainer<double> *hR);
void cal_gint_vl(const double *vr_eff, HContainer<double> *hR);

void cal_gint_vl(std::vector<const double *> vr_eff, HContainer<std::complex<double>> *hR);

void cal_gint_vl_metagga(const double *vr_eff, const double *vfork, HContainer<double> *hR);

void cal_gint_vl_metagga(
    std::vector<const double *> vr_eff, std::vector<const double *> vofk, HContainer<std::complex<double>> *hR);

// Contract the real AO density matrices onto the local grid (one output per spin).
void cal_gint_rho(
    const GintInfo &info,
    const std::vector<HContainer<double> *> &dm_vec,
    int nspin,
    double **rho,
    bool is_dm_symm);

void cal_gint_rho(
    const std::vector<HContainer<double> *> &dm_vec,
    const int nspin,
    double **rho,
    bool is_dm_symm = true);

// Each spin buffer uses the contiguous (atom pair, R) layout of info.get_hr<double>().
// Input storage is borrowed for the duration of the call.
void cal_gint_rho_local(const GintInfo &info, const GridDmLayout &dm_layout,
                        const std::vector<const double *> &dm_values, double **rho, bool is_dm_symm);

// Accumulate ABACUS kinetic density (sum of squared orbital gradients, without 1/2).
void cal_gint_tau_local(const GintInfo &info, const GridDmLayout &dm_layout,
                        const std::vector<const double *> &dm_values, double **tau, bool is_dm_symm);
void cal_gint_rho_tau_local(const GintInfo &info, const GridDmLayout &dm_layout,
                            const std::vector<const double *> &dm_values, double **rho, double **tau, bool is_dm_symm);

// gradient density on the grid:
//   [grad rho]_{x,y,z}[is](ir) += sum_{Kk,Ll} D[Kk,Ll] (grad phi_Kk) phi_Ll
// outputs are accumulated, so zero-initialize drho_{x,y,z}[is] (length nrxx) first.
void cal_gint_drho(
    const std::vector<HContainer<double> *> &dm_vec,
    const int nspin,
    double **drho_x,
    double **drho_y,
    double **drho_z);

// Ground-state rho and kinetic density from one redistribution of the symmetric DM.
void cal_gint_rho_tau(const std::vector<HContainer<double> *> &dm_vec, int nspin, double **rho, double **tau);

void cal_gint_tau(const std::vector<HContainer<double> *> &dm_vec, const int nspin, double **tau);

// Borrow each spin buffer in the contiguous grid layout for this call.
void cal_gint_fvl_local(const GintInfo &info, const GridDmLayout &dm_layout,
                        const std::vector<const double *> &vr_eff, const std::vector<const double *> &dm_values,
                        bool isforce, bool isstress, ModuleBase::matrix *fvl, ModuleBase::matrix *svl);

// Accumulate the local-potential force and/or the unnormalized upper stress triangle.
void cal_gint_fvl(
    const GintInfo &info,
    const int nspin,
    const std::vector<const double *> &vr_eff,
    const std::vector<HContainer<double> *> &dm_vec,
    const bool isforce,
    const bool isstress,
    ModuleBase::matrix *fvl,
    ModuleBase::matrix *svl);

void cal_gint_fvl(
    const int nspin,
    const std::vector<const double *> &vr_eff,
    const std::vector<HContainer<double> *> &dm_vec,
    const bool isforce,
    const bool isstress,
    ModuleBase::matrix *fvl,
    ModuleBase::matrix *svl);

void cal_gint_fvl_meta(
    const int nspin,
    const std::vector<const double *> &vr_eff,
    const std::vector<const double *> &vofk,
    const std::vector<HContainer<double> *> &dm_vec,
    const bool isforce,
    const bool isstress,
    ModuleBase::matrix *fvl,
    ModuleBase::matrix *svl);

} // namespace ModuleGint

#endif // ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_INTERFACE_H
