#include "source_pw/module_pwdft/dftu_base.h"

#include <algorithm>

#include "source_base/global_function.h"
#include "source_base/memory_recorder.h"
#include "source_base/parallel_global.h"
#include "source_base/timer.h"
#include "source_cell/unitcell.h"
#include "source_io/module_parameter/parameter.h"
#include "source_pw/module_pwdft/dftu_base_io.h"

#include <cstring>
#include <fstream>
#include <sstream>
#include <vector>

// local inline helpers for eigenvalue calculation (JacobiRotate, CalculateEigenvalues)
// have been migrated to dftu_base_io.cpp, where they are used by DFTU_BASE::write_occup_m.
// mohan refactored 2025-11-08
// All members are now non-static; default values are in the header.

Plus_U_Base::Plus_U_Base() {}

Plus_U_Base::~Plus_U_Base() {}

// init_base: base-only initialization shared by PW and LCAO paths.
// LCAO callers validate the paraV square-matrix invariant before calling.
void Plus_U_Base::init_base(
    UnitCell &cell,
    const int npol,
    const int nspin,
    const std::vector<int> &l_channel,
    const bool yukawa_potential,
    const double yukawa_lambda,
    const std::string &global_readin_dir,
    const std::string &global_out_dir,
    const std::string &init_chg,
    const std::string &device,
    const std::vector<double> &hubbard_u,
    const double uramping,
    const int init_occ_mat,
    const int mixing_dftu,
    const double mixing_beta,
    const DFTU_BASE::OccmatSocLayout &soc_layout)
{
    ModuleBase::TITLE("Plus_U_Base", "init_base");

#ifndef __MPI
    ModuleBase::WARNING_QUIT("Plus_U_Base::init_base", "DFT+U module is only accessible in MPI version");
#endif

    this->l_channel = l_channel;
    this->uramping = uramping;
    this->init_occ_mat = init_occ_mat;
    this->u_target = hubbard_u;
    this->u_current = hubbard_u;
    if (uramping > 0.0)
    {
        std::fill(this->u_current.begin(), this->u_current.end(), 0.0);
    }
    this->device = device;

    this->energy_u = 0.0;

    this->occmat_.init(cell, l_channel, nspin, npol);

    this->uterm_mat_index.resize(cell.nat);
    int pot_index = 0;

    int num_locale = 0;
    for (int it = 0; it < cell.ntype; ++it)
    {
        for (int ia = 0; ia < cell.atoms[it].na; ia++)
        {
            const int iat = cell.itia2iat(it, ia);

            const int target_l = this->l_channel[it];
            if (target_l == -1)
            {
                continue;
            }

            const int tlp1_npol = (target_l * 2 + 1) * npol;
            const int tlp1 = 2 * target_l + 1;
            const int elem_size = tlp1 * tlp1;
            if (nspin == 4)
            {
                this->uterm_mat_index[iat] = pot_index;
                pot_index += tlp1_npol * tlp1_npol;
            }
            else
            {
                this->uterm_mat_index[iat] = pot_index;
                pot_index += elem_size;
            }

            for (int l = 0; l <= cell.atoms[it].nwl; l++)
            {
                // only the first radial channel (n=0) of each l is stored
                if (nspin == 1 || nspin == 2)
                {
                    num_locale += (2 * l + 1) * (2 * l + 1) * 2;
                }
                else if (nspin == 4)
                {
                    num_locale += (2 * l + 1) * (2 * l + 1) * npol * npol;
                }
            }
        }
    }

    if (nspin == 2)
    {
        pot_index *= 2;
    }

    this->uterm_mat.resize(pot_index, 0.0);

    // construct the occupation-matrix mixer only when mixing is enabled
    if (mixing_dftu != 0)
    {
        this->occ_mixer_.reset(new OccMatMixer());
        this->occ_mixer_->init(&cell, &this->l_channel, &this->uterm_mat_index, nspin, pot_index, mixing_beta);
    }

    if (yukawa_potential)
    {
        this->yukawa_.reset(new YukawaScreening());
        this->yukawa_->init(cell, l_channel, yukawa_lambda);
    }
    if (init_occ_mat != 0)
    {
        // Try the user-prepared dm_onsite_ini.txt first, then fall back to
        // the compact occupation-matrix snapshot written by a previous
        // run (occ_mat.txt, or OCC/occ_mat.txt in out_app_flag=2 mode).
        // Legacy dm_onsite.txt input is not supported.
        const std::vector<std::string> candidates = {"dm_onsite_ini.txt", "occ_mat.txt", "OCC/occ_mat.txt"};
        const std::string readin_fn = DFTU_BASE::find_first_existing_file(global_readin_dir, candidates);
        if (readin_fn.empty())
        {
            ModuleBase::WARNING_QUIT(
                "Plus_U_Base::init_base", "init_occ_mat is set but no occupation-matrix file found in " +
                                              global_readin_dir + ". Tried: dm_onsite_ini.txt, occ_mat.txt, OCC/occ_mat.txt");
        }
        DFTU_BASE::read_occup_m(cell, this->occmat_, this->l_channel, readin_fn, nspin, npol, soc_layout);
#ifdef __MPI
        DFTU_BASE::local_occup_bcast(cell, this->occmat_, this->l_channel);
#endif

        this->set_occmat_ready();
        this->occmat_.copy_to_save(cell, this->l_channel);
        if (this->has_occ_mixer())
        {
            // seed the mixing history with the file-loaded occupation matrix
            this->occ_mixer().seed_save(this->occmat_);
        }
    }
    else
    {
        if (init_chg == "file")
        {
            // Only the current compact restart output is supported.
            const std::vector<std::string> candidates = {"occ_mat.txt", "OCC/occ_mat.txt"};
            const std::string readin_fn = DFTU_BASE::find_first_existing_file(global_readin_dir, candidates);
            if (readin_fn.empty())
            {
                ModuleBase::WARNING_QUIT(
                    "Plus_U_Base::init_base", "init_chg is set to file but no occupation-matrix file "
                                              "found in " +
                                                  global_readin_dir +
                                                  ". Tried: occ_mat.txt, OCC/occ_mat.txt. Please do an scf "
                                                  "calculation first.");
            }
            DFTU_BASE::read_occup_m(cell, this->occmat_, this->l_channel, readin_fn, nspin, npol, soc_layout);
#ifdef __MPI
            DFTU_BASE::local_occup_bcast(cell, this->occmat_, this->l_channel);
#endif
            this->set_occmat_ready();
            this->occmat_.copy_to_save(cell, this->l_channel);
            if (this->has_occ_mixer())
            {
                this->occ_mixer().seed_save(this->occmat_);
            }
        }
        else
        {
            this->occmat_.zero(cell, this->l_channel);
        }
    }

    ModuleBase::Memory::record("Plus_U_Base::occ_mat", sizeof(double) * num_locale);
}

void Plus_U_Base::uramping_update()
{
    // Yukawa calculates U directly every iteration, no need for ramping
    if (this->yukawa_ != nullptr)
    {
        return;
    }
    // A nonpositive increment disables U ramping.
    if (this->uramping <= 0.0)
    {
        return;
    }
    // loop to change U
    for (int i = 0; i < static_cast<int>(this->u_target.size()); i++)
    {
        if (this->u_current[i] + this->uramping < this->u_target[i])
        {
            this->u_current[i] += this->uramping;
        }
        else
        {
            this->u_current[i] = this->u_target[i];
        }
    }
}

bool Plus_U_Base::u_converged() const
{
    // Yukawa calculates U directly every iteration, always considered converged
    if (this->yukawa_ != nullptr)
    {
        return true;
    }
    for (int i = 0; i < static_cast<int>(this->u_target.size()); i++)
    {
        if (this->u_current[i] != this->u_target[i])
        {
            return false;
        }
    }
    return true;
}

Plus_U_Base::URampingStatus Plus_U_Base::update_uramping_stage(
    const bool mixing_restarted, const bool allow_advance, std::ostream& notice)
{
    const bool active = this->uramping > 0.0 && !this->use_yukawa();
    const bool at_target = this->u_converged();
    URampingStatus status{active, false, at_target};
    if (active && mixing_restarted && allow_advance)
    {
        const std::vector<double> previous_u = this->u_current;
        this->uramping_update();
        status.advanced = this->u_current != previous_u;
        status.at_target = this->u_converged();
        this->write_uramping(notice);
    }
    return status;
}

void Plus_U_Base::write_uramping(std::ostream& notice) const
{
    if (this->uramping <= 0.0 || this->use_yukawa())
    {
        return;
    }
    notice << " U-Ramping! Current U = ";
    for (const double u : this->u_current)
    {
        notice << u * ModuleBase::Ry_to_eV << " ";
    }
    notice << " eV " << std::endl;
}

void Plus_U_Base::update_occupation(const int atom, const int l, const int spin,
                                   std::vector<double>& occupation)
{
    double residual = 0.0;
    if (this->occ_residual_reference_valid_)
    {
        residual = this->occmat_.cal_residual_block(atom, l, spin, occupation);
    }
    this->record_occ_residual(residual);
    if (this->has_occ_mixer())
    {
        this->occ_mixer().mix_onsite_block(atom, spin, occupation);
    }
    this->occmat_.set_flat(atom, l, spin, occupation);
}

// cal_occ_pw() is implemented as free function DFTU_BASE::cal_occ_pw
// in source_pw/module_pwdft/dftu_pw.cpp.
// All pure per-atom kernels also live in dftu_pw.{h,cpp}
// as free functions in namespace DFTU_BASE.

void Plus_U_Base::begin_occ_residual(const UnitCell& cell)
{
    this->occ_residual_ = 0.0;
    this->occ_residual_valid_ = false;
    this->occ_residual_sampled_ = false;
    this->occ_residual_reference_valid_ = this->occ_residual_reference_valid_ || this->is_occmat_ready();
    this->occmat_.copy_to_save(cell, this->l_channel);
}

void Plus_U_Base::record_occ_residual(const double residual)
{
    this->occ_residual_sampled_ = true;
    if (this->occ_residual_reference_valid_)
    {
        this->occ_residual_ = std::max(this->occ_residual_, residual);
        this->occ_residual_valid_ = true;
    }
}

void Plus_U_Base::finish_occ_residual()
{
    this->occ_residual_reference_valid_ = this->occ_residual_reference_valid_ || this->occ_residual_sampled_;
}
