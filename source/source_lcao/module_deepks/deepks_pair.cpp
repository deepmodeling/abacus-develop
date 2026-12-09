#ifdef __MLALGO
#include "deepks_pair.h"
#include "deepks_basic.h"
#include "deepks_descriptor.h"
#include "deepks_fpre.h"
#include "deepks_pdm.h"
#include "deepks_spre.h"
#include "deepks_vdrpre.h"
#include "lcao_deepks_io.h"
#include "source_base/omp_thread_guard.h"

#include <algorithm>
#include <cctype>

namespace
{
std::string functional_name(std::string value)
{
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) { return std::tolower(c); });
    return value;
}
} // namespace

bool DeePKS_domain::uses_model_pair(const Input_para &inp)
{
    return inp.deepks_scf && functional_name(inp.deepks_pair_base) == "none" &&
           functional_name(inp.deepks_pair_target) == "none";
}

std::vector<std::string> DeePKS_domain::pair_functionals(const Input_para &inp)
{
    if (uses_model_pair(inp))
    {
        return {inp.dft_functional};
    }
    return {functional_name(inp.deepks_pair_base), functional_name(inp.deepks_pair_target)};
}

template <typename TK>
DeePKS_domain::ForceStressLabelOperators DeePKS_domain::build_force_stress_operators(
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &grid,
    const std::vector<ModuleBase::Vector3<double>> &kvec_d,
    const LCAO_Deepks<TK> &ld,
    const std::vector<torch::Tensor> &gevdm,
    const bool force,
    const bool stress,
    const int rank)
{
    ForceStressLabelOperators result;
    if (force)
    {
        const int nks = kvec_d.size();
        torch::Tensor gdmx;
        const torch::Tensor gvx = cal_force_precalc<TK>(
            nks, ucell, orb, pv, grid, kvec_d, ld.deepks_param, ld.phialpha, ld.dm_r, gevdm, gdmx, rank);
        if (rank == 0)
        {
            result.force = -gvx.reshape({3 * ucell.nat, -1});
        }
    }
    if (stress)
    {
        const int nks = kvec_d.size();
        torch::Tensor gdmepsl;
        const torch::Tensor gvepsl = cal_stress_precalc<TK>(
            nks, ucell, orb, pv, grid, kvec_d, ld.deepks_param, ld.phialpha, ld.dm_r, gevdm, gdmepsl, rank);
        if (rank == 0)
        {
            result.stress = gvepsl.reshape({6, -1});
        }
    }
    return result;
}

void DeePKS_domain::write_pair_property(
    const std::string &property,
    const std::string &directory,
    const torch::Tensor &metric,
    const torch::Tensor &value,
    const bool gradient_labels,
    const int rank,
    std::ostream &ofs_running)
{
    if (rank != 0)
    {
        return;
    }
    if (gradient_labels)
    {
        const std::string metric_name = property + "_metric";
        const std::string projection_name = property + "_projection";
        const std::string metric_file = LCAO_deepks_io::get_filename(metric_name, directory, 1, -1, false);
        const std::string projection_file = LCAO_deepks_io::get_filename(projection_name, directory, 1, -1, false);
        LCAO_deepks_io::save_tensor2npy<double>(metric_file, metric, rank, ofs_running);
        LCAO_deepks_io::save_tensor2npy<double>(projection_file, value, rank, ofs_running);
    }
    else
    {
        const std::string correction_name = property + "_delta";
        const std::string correction_file = LCAO_deepks_io::get_filename(correction_name, directory, 1, -1, false);
        LCAO_deepks_io::save_tensor2npy<double>(correction_file, value, rank, ofs_running);
    }
}

template DeePKS_domain::ForceStressLabelOperators DeePKS_domain::build_force_stress_operators<double>(
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    const std::vector<ModuleBase::Vector3<double>> &,
    const LCAO_Deepks<double> &,
    const std::vector<torch::Tensor> &,
    const bool,
    const bool,
    const int);
template DeePKS_domain::ForceStressLabelOperators DeePKS_domain::build_force_stress_operators<std::complex<double>>(
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    const std::vector<ModuleBase::Vector3<double>> &,
    const LCAO_Deepks<std::complex<double>> &,
    const std::vector<torch::Tensor> &,
    const bool,
    const bool,
    const int);

// ---------------------------------------------------------------------------

template <typename TK, typename TR>
DeePKS_domain::PairLabelSample DeePKS_domain::build_pair_label_sample(
    const int nlocal,
    const int nat,
    const std::vector<ModuleBase::Vector3<double>> &kvec_d,
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &GridD,
    const module_dm::DensityMatrix<TK, double> &dm,
    LCAO_Deepks<TK> &ld,
    const torch::Tensor &dot_phialpha_hamilt_target,
    const torch::Tensor &dot_phialpha_hamilt_base,
    const bool gradient_labels)
{
    ModuleBase::TITLE("DeePKS_domain", "build_pair_label_sample");
    ModuleBase::timer::start("DeePKS_domain", "build_pair_label_sample");
    const ModuleBase::OmpThreadGuard thread_guard;

    const DeePKS_Param &deepks_param = ld.deepks_param;
    const std::vector<hamilt::HContainer<double> *> &phialpha = ld.phialpha;

    DeePKS_domain::update_dmr(kvec_d, dm.get_dmk_vec(), ucell, orb, pv, GridD, ld.dm_r);

    bool init_pdm = false;
    std::vector<torch::Tensor> pdm(ld.pdm.size());
    DeePKS_domain::cal_pdm<TK>(init_pdm, deepks_param, kvec_d, ld.dm_r, phialpha, ucell, orb, GridD, pv, pdm);

    std::vector<torch::Tensor> descriptor;
    DeePKS_domain::cal_descriptor(nat, deepks_param, pdm, descriptor);
    torch::Tensor descriptor_out = torch::cat(descriptor).reshape({nat, deepks_param.des_per_atom});

    std::vector<torch::Tensor> gevdm;
    DeePKS_domain::cal_gevdm(nat, deepks_param, pdm, gevdm);

    PairLabelSample state;
    state.descriptor = descriptor_out.detach().contiguous();
    state.gevdm = gevdm;
    for (const torch::Tensor &block : pdm)
    {
        state.pdm.push_back(block.detach());
    }
    for (const torch::Tensor &block : descriptor)
    {
        state.descriptor_blocks.push_back(block.detach());
    }
    if (!gradient_labels)
    {
        ModuleBase::timer::end("DeePKS_domain", "build_pair_label_sample");
        return state;
    }

    cal_hr_label_precalc(
        nlocal, nat, deepks_param, phialpha, gevdm, ucell, orb, pv, GridD, dot_phialpha_hamilt_target,
        dot_phialpha_hamilt_base, state.metric, state.projection);

    ModuleBase::timer::end("DeePKS_domain", "build_pair_label_sample");
    return state;
}

template <typename TK>
double DeePKS_domain::project_model_gradient(PairLabelSample &sample, LCAO_Deepks<TK> &ld)
{
    const ModuleBase::OmpThreadGuard thread_guard;
    const double energy = cal_model_gradient(ld.model_deepks, sample.descriptor, sample.model_gradient);
    if (sample.metric.defined())
    {
        sample.projection = torch::matmul(sample.metric, sample.model_gradient)
                                .reshape(sample.descriptor.sizes())
                                .detach()
                                .contiguous();
    }
    return energy;
}

template double DeePKS_domain::project_model_gradient<double>(DeePKS_domain::PairLabelSample &, LCAO_Deepks<double> &);
template double DeePKS_domain::project_model_gradient<std::complex<double>>(
    DeePKS_domain::PairLabelSample &, LCAO_Deepks<std::complex<double>> &);

template DeePKS_domain::PairLabelSample DeePKS_domain::build_pair_label_sample<double, double>(
    const int,
    const int,
    const std::vector<ModuleBase::Vector3<double>> &,
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    const module_dm::DensityMatrix<double, double> &,
    LCAO_Deepks<double> &,
    const torch::Tensor &,
    const torch::Tensor &,
    const bool);

template DeePKS_domain::PairLabelSample DeePKS_domain::build_pair_label_sample<std::complex<double>, double>(
    const int,
    const int,
    const std::vector<ModuleBase::Vector3<double>> &,
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    const module_dm::DensityMatrix<std::complex<double>, double> &,
    LCAO_Deepks<std::complex<double>> &,
    const torch::Tensor &,
    const torch::Tensor &,
    const bool);

template DeePKS_domain::PairLabelSample
DeePKS_domain::build_pair_label_sample<std::complex<double>, std::complex<double>>(
    const int,
    const int,
    const std::vector<ModuleBase::Vector3<double>> &,
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    const module_dm::DensityMatrix<std::complex<double>, double> &,
    LCAO_Deepks<std::complex<double>> &,
    const torch::Tensor &,
    const torch::Tensor &,
    const bool);

#endif
