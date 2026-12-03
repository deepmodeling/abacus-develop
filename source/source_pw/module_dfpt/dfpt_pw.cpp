#include "dfpt_pw.h"
#include "dfpt_pw_impl.h"

#include "dfpt_hamilt_shift.h"
#include "dfpt_kq_basis.h"
#include "dfpt_metal.h"
#include "dfpt_pert.h"
#include "dfpt_phon.h"
#include "dfpt_pw_data.h"
#include "dfpt_q0.h"
#include "dfpt_rho.h"
#include "dfpt_stern.h"
#include "source_base/constants.h"
#include "source_base/global_function.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_cell/qlist.h"
#include "source_cell/stru_fac.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <vector>

namespace ModuleDFPT
{

DFPT_PW::Impl::Impl() {}

DFPT_PW::Impl::~Impl() {}

bool DFPT_PW::Impl::wired() const { return pw_rho_ != nullptr && pw_wfc_ != nullptr; }

std::string DFPT_PW::Impl::response_context(
    const char *stage,
    int ik,
    int ib,
    int direction) const
{
    const ModuleBase::Vector3<double> q = data_.get_qvec(last_q_);
    std::ostringstream context;
    context << "stage=" << stage << " q_index=" << last_q_ << " q_direct=(" << q.x << "," << q.y << "," << q.z
            << ") direction=" << static_cast<char>('x' + direction) << " k_index=" << ik << " band_index=" << ib;
    if (std::string(stage) == "displacement_inner")
    {
        context << " atom=" << data_.get_pert_atom() + 1;
    }
    return context.str();
}

void DFPT_PW::Impl::require_projector(int q_idx, int ik) const
{
    const int required = occupied_band_count(ik);
    if (required > 0 && (ik >= static_cast<int>(occ_kq_.size()) || static_cast<int>(occ_kq_[ik].size()) != required))
    {
        std::ostringstream message;
        message << "DFPT response failure: stage=projector q_index=" << q_idx << " k_index=" << ik
                << " reason=InvalidInput missing occupied states";
        ModuleBase::WARNING_QUIT("DFPT_PW", message.str());
    }
}

double DFPT_PW::Impl::solve_linear_response(
    const char *stage,
    int ik,
    int ib,
    int direction,
    int lin_max,
    double lin_thr,
    const std::vector<std::complex<double>> &rhs,
    std::vector<std::complex<double>> &solution)
{
    hamilt_->set_shift(eig_(ik, ib));
    const DFPT_Stern::Result result = stern_.solve_report(*hamilt_, occ_kq_[ik], rhs, lin_max, lin_thr, solution);
    const std::string context = response_context(stage, ik, ib, direction);
    DFPT_Stern::require_converged(result, context);
    return result.residual;
}

DFPT_PW::DFPT_PW() : pimpl_(std::unique_ptr<Impl>(new Impl())) {}

DFPT_PW::~DFPT_PW() {}

bool DFPT_PW::get_with_u() const { return pimpl_->data_.with_u(); }

bool DFPT_PW::get_u_active() const { return pimpl_->data_.u_active(); }

int DFPT_PW::get_nq() const { return pimpl_->qlist_.get_nq(); }

const DFPT_PW_Data &DFPT_PW::get_data() const { return pimpl_->data_; }

int DFPT_PW::get_myrank() const { return pimpl_->myrank_; }

ModuleBase::Vector3<double> DFPT_PW::get_qvec(int q_idx) const { return pimpl_->data_.get_qvec(q_idx); }

std::vector<double> DFPT_PW::get_phonon_freq(int q_idx) const { return pimpl_->data_.get_phon_freq(q_idx); }

std::vector<double> DFPT_PW::get_phon_freq_loto() const { return pimpl_->data_.get_phon_freq_loto(); }

ModuleBase::Vector3<double> DFPT_PW::get_loto_dir() const { return pimpl_->data_.get_loto_dir(); }

std::string DFPT_PW::format_q_report(int q_idx) const { return pimpl_->phon_.format_q_report(q_idx, pimpl_->data_); }

std::string DFPT_PW::format_loto_report() const { return pimpl_->phon_.format_loto_report(pimpl_->data_); }

ModuleBase::matrix DFPT_PW::get_dielectric_tensor() const { return pimpl_->data_.get_dielectric(); }

ModuleBase::matrix DFPT_PW::get_born_charges(int atom_idx) const { return pimpl_->data_.get_born(atom_idx); }

void DFPT_PW::set_qfile(const std::string &filename) { pimpl_->qfile_ = filename; }

void DFPT_PW::set_qmesh(int nqx, int nqy, int nqz)
{
    pimpl_->nqx_ = nqx;
    pimpl_->nqy_ = nqy;
    pimpl_->nqz_ = nqz;
}

void DFPT_PW::set_conv_thr(double thr)
{
    pimpl_->conv_thr_ = thr;
    pimpl_->data_.set_conv_thr(thr);
}

void DFPT_PW::set_max_iter(int max_iter)
{
    pimpl_->max_iter_ = max_iter;
    pimpl_->data_.set_max_iter(max_iter);
}

void DFPT_PW::set_lin_conv_thr(double thr) { pimpl_->data_.set_lin_conv_thr(thr); }

void DFPT_PW::set_lin_max_iter(int max_iter) { pimpl_->data_.set_lin_max_iter(max_iter); }

void DFPT_PW::set_mix_beta(double beta)
{
    if (beta > 0.0 && beta <= 1.0)
    {
        pimpl_->mix_beta_ = beta;
    }
}

void DFPT_PW::set_asr(const std::string &asr_type)
{
    if (asr_type == "no" || asr_type == "simple" || asr_type == "crystal")
    {
        pimpl_->asr_type_ = asr_type;
    }
}

void DFPT_PW::set_mix_type(const std::string &mix_type)
{
    if (mix_type == "rho_plain" || mix_type == "rho_kerker" || mix_type == "rho_broyden" || mix_type == "v_sc_plain" ||
        mix_type == "v_sc_broyden")
    {
        pimpl_->mix_type_ = mix_type;
    }
}

void DFPT_PW::set_kerker_a2(double a2)
{
    if (a2 > 0.0)
    {
        pimpl_->kerker_a2_ = a2;
    }
}

void DFPT_PW::set_broyden_ndim(int ndim)
{
    if (ndim >= 1)
    {
        pimpl_->broyden_ndim_ = ndim;
    }
}

void DFPT_PW::set_compute_q0(bool flag) { pimpl_->data_.set_compute_q0(flag); }

void DFPT_PW::set_loto(bool flag) { pimpl_->data_.set_loto(flag); }

void DFPT_PW::set_loto_dir(const ModuleBase::Vector3<double> &dir) { pimpl_->data_.set_loto_dir(dir); }

} // namespace ModuleDFPT
