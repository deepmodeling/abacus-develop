#include "source_lcao/setup_deepks.h"

#include "source_io/module_parameter/parameter.h" // use parameter
#include "source_lcao/lcao_domain.h"
#ifdef __MLALGO
#include "source_base/omp_thread_guard.h"
#include "source_lcao/module_deepks/deepks_basic.h"
#include "source_lcao/module_deepks/deepks_pair.h"
#include "source_lcao/module_deepks/deepks_pdm.h"
#include "source_lcao/module_deepks/deepks_phialpha.h"
#include "source_lcao/module_deepks/lcao_deepks_io.h"
#endif

template <typename TK>
Setup_DeePKS<TK>::Setup_DeePKS()
{
}

template <typename TK>
Setup_DeePKS<TK>::~Setup_DeePKS()
{
}

template <typename TK>
void Setup_DeePKS<TK>::build_overlap(const UnitCell& ucell,
                                     const LCAO_Orbitals& orb,
                                     const Parallel_Orbitals& pv,
                                     const Grid_Driver& gd,
                                     TwoCenterIntegrator& overlap_orb_alpha,
                                     const Input_para& inp)
{
#ifdef __MLALGO
    // 9) for each ionic step, the overlap <phi|alpha> must be rebuilt
    // since it depends on ionic positions
    if (PARAM.globalv.deepks_setorb)
    {
        // allocate <phi(0)|alpha(R)>, phialpha is different every ion step, so it is allocated here
        const bool need_derivatives = inp.cal_force || inp.cal_stress;
        DeePKS_domain::allocate_phialpha(need_derivatives, ucell, orb, gd, &pv, this->ld.phialpha);

        // build and save <phi(0)|alpha(R)> at beginning
        DeePKS_domain::build_phialpha(need_derivatives, ucell, orb, gd, &pv, overlap_orb_alpha, this->ld.phialpha);

        if (inp.deepks_out_unittest)
        {
            DeePKS_domain::check_phialpha(need_derivatives, ucell, orb, gd, &pv, this->ld.phialpha, GlobalV::MY_RANK);
        }
    }
#endif
}

template <typename TK>
void Setup_DeePKS<TK>::before_runner(const UnitCell& ucell,    // unitcell
                                     const int nks,            // number of k points
                                     const LCAO_Orbitals& orb, // orbital info
                                     Parallel_Orbitals& pv,    // parallel orbitals
                                     const Input_para& inp)
{
#ifdef __MLALGO
    LCAO_domain::DeePKS_init(ucell, pv, nks, orb, this->ld, GlobalV::ofs_running);
    if (inp.deepks_scf)
    {
        // load the DeePKS model from deep neural network
        DeePKS_domain::load_model(inp.deepks_model, this->ld.model_deepks);
        // read pdm from file for NSCF or SCF-restart, do it only once in whole calculation
        DeePKS_domain::read_pdm((inp.init_chg == "file"),
                                inp.deepks_equiv,
                                this->ld.init_pdm,
                                ucell.nat,
                                this->ld.deepks_param,
                                *orb.Alpha,
                                this->ld.pdm);
    }
#endif
}

template <typename TK>
void Setup_DeePKS<TK>::delta_e(const UnitCell& ucell,
                               const K_Vectors& kv,
                               const LCAO_Orbitals& orb,
                               const Parallel_Orbitals& pv, // parallel orbitals
                               const Grid_Driver& gd,
                               const std::vector<std::vector<TK>>& dm_vec,
                               elecstate::fenergy& f_en,
                               const Input_para& inp)
{
#ifdef __MLALGO
    if (inp.deepks_scf)
    {
        this->ld.dpks_cal_e_delta_band(dm_vec, kv.get_nks());
        DeePKS_domain::update_dmr(kv.kvec_d, dm_vec, ucell, orb, pv, gd, this->ld.dm_r);
        if (inp.nspin == 2 && !inp.deepks_equiv) // magnetization-channel real-space DM
        {
            DeePKS_domain::update_dmr(kv.kvec_d, dm_vec, ucell, orb, pv, gd, this->ld.dm_r_mag, 2, true);
        }
        f_en.edeepks_scf = this->ld.E_delta - this->ld.e_delta_band;
        f_en.edeepks_delta = this->ld.E_delta;
    }
#endif
}

void DeePKS_domain::write_forces(
    const ModuleBase::matrix &fcs,
    const ModuleBase::matrix &fvnl_dalpha,
    const DeePKSForceStressLabels &labels,
    const Input_para &inp,
    const std::string &directory,
    const int rank,
    std::ostream &ofs_running)
{
#ifdef __MLALGO
    if (inp.deepks_pair)
    {
        if (rank != 0 || labels.force.size() != 2)
        {
            return;
        }
        const ModuleBase::OmpThreadGuard thread_guard;
        const bool model_pair = DeePKS_domain::uses_model_pair(inp);
        const torch::Tensor &op = labels.force_operator;
        if ((inp.deepks_grad || model_pair) && !op.defined())
        {
            return;
        }
        torch::Tensor correction;
        if (model_pair)
        {
            correction = torch::matmul(op, labels.model_gradient).reshape({fcs.nr, 3});
        }
        else
        {
            correction = torch::empty({fcs.nr, 3}, torch::kFloat64);
            for (int i = 0; i < fcs.nr; ++i)
            {
                for (int j = 0; j < 3; ++j)
                {
                    correction.data_ptr<double>()[3 * i + j] =
                        LCAO_deepks_io::Ry2Hartree * (labels.force[1](i, j) - labels.force[0](i, j));
                }
            }
        }
        torch::Tensor value = correction;
        if (inp.deepks_grad)
        {
            value = torch::matmul(op.transpose(0, 1), correction.reshape({-1})).contiguous();
        }
        DeePKS_domain::write_pair_property(
            "force", directory, labels.force_metric, value, inp.deepks_grad, rank, ofs_running);
        return;
    }

    if (inp.deepks_out_labels)
    {
        const std::string force_name = inp.deepks_grad ? "force" : "ftot";
        const std::string file_ftot =
            LCAO_deepks_io::get_filename(force_name, directory, inp.deepks_out_labels, -1, false);
        LCAO_deepks_io::save_matrix2npy(file_ftot, fcs, rank, ofs_running);
        if (inp.deepks_out_labels == 1 && !inp.deepks_grad)
        {
            const std::string file_fbase = LCAO_deepks_io::get_filename("fbase", directory, 1, -1, false);
            const ModuleBase::matrix fbase = inp.deepks_scf ? fcs - fvnl_dalpha : fcs;
            LCAO_deepks_io::save_matrix2npy(file_fbase, fbase, rank, ofs_running);
        }
    }
#endif
}

void DeePKS_domain::write_stress(
    const ModuleBase::matrix &scs,
    const ModuleBase::matrix &svnl_dalpha,
    const double &omega,
    const DeePKSForceStressLabels &labels,
    const Input_para &inp,
    const std::string &directory,
    const int rank,
    std::ostream &ofs_running)
{
#ifdef __MLALGO
    if (inp.deepks_pair)
    {
        if (rank != 0 || labels.stress.size() != 2)
        {
            return;
        }
        const ModuleBase::OmpThreadGuard thread_guard;
        const bool model_pair = DeePKS_domain::uses_model_pair(inp);
        const torch::Tensor &op = labels.stress_operator;
        if ((inp.deepks_grad || model_pair) && !op.defined())
        {
            return;
        }
        torch::Tensor correction;
        if (model_pair)
        {
            correction = torch::matmul(op, labels.model_gradient).reshape({6});
        }
        else
        {
            correction = torch::empty({6}, torch::kFloat64);
            int index = 0;
            for (int i = 0; i < 3; ++i)
            {
                for (int j = i; j < 3; ++j)
                {
                    correction.data_ptr<double>()[index++] =
                        LCAO_deepks_io::Ry2Hartree * omega * (labels.stress[1](i, j) - labels.stress[0](i, j));
                }
            }
        }
        torch::Tensor value = correction;
        if (inp.deepks_grad)
        {
            value = torch::matmul(op.transpose(0, 1), correction.reshape({-1})).contiguous();
        }
        DeePKS_domain::write_pair_property(
            "stress", directory, labels.stress_metric, value, inp.deepks_grad, rank, ofs_running);
        return;
    }

    if (inp.deepks_out_labels == 1)
    {
        assert(omega > 0.0);
        const std::string stress_name = inp.deepks_grad ? "stress" : "stot";
        const std::string file_stot = LCAO_deepks_io::get_filename(stress_name, directory, 1, -1, false);
        // Stress labels store Omega*sigma in Hartree, with six independent components.
        LCAO_deepks_io::save_matrix2npy(file_stot, scs, rank, ofs_running, omega, 'U');
        if (!inp.deepks_grad)
        {
            const std::string file_sbase = LCAO_deepks_io::get_filename("sbase", directory, 1, -1, false);
            const ModuleBase::matrix sbase = inp.deepks_scf ? scs - svnl_dalpha : scs;
            LCAO_deepks_io::save_matrix2npy(file_sbase, sbase, rank, ofs_running, omega, 'U');
        }
    }
    else if (inp.deepks_out_labels == 2)
    {
        const std::string file_stot = LCAO_deepks_io::get_filename("stress", directory, 2, -1, false);
        LCAO_deepks_io::save_matrix2npy(file_stot, scs, rank, ofs_running, omega, 'F');
    }
#endif
}

template class Setup_DeePKS<double>;
template class Setup_DeePKS<std::complex<double>>;
