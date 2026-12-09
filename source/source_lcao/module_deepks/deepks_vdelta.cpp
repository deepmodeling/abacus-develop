// This file contains subroutines related to V_delta, which is the deepks contribution to Hamiltonian
// defined as |alpha>V(D)<alpha|
#include "source_io/module_parameter/parameter.h"
// as well as subroutines for printing them for checking
// It also contains subroutine related to calculating e_delta_bands, which is basically
// tr (rho * V_delta)

// One subroutine is contained in the file:
// 1. cal_e_delta_band : calculates e_delta_bands

#ifdef __MLALGO

#include "deepks_iterate.h"
#include "deepks_vdelta.h"
#include "source_base/global_function.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_lcao/hamilt_lcao.h"

// calculating sum of correction band energies
template <typename TK>
void DeePKS_domain::cal_e_delta_band(const std::vector<std::vector<TK>>& dm,
                                     const std::vector<std::vector<TK>>& V_delta,
                                     const int nks,
                                     const int nspin,
                                     const Parallel_Orbitals* pv,
                                     double& e_delta_band)
{
    ModuleBase::TITLE("DeePKS_domain", "cal_e_delta_band");
    ModuleBase::timer::start("DeePKS_domain", "cal_e_delta_band");
    TK e_delta_band_tmp = TK(0);
    for (int i = 0; i < PARAM.globalv.nlocal; ++i)
    {
        for (int j = 0; j < PARAM.globalv.nlocal; ++j)
        {
            const int mu = pv->para_2d().irloc(j);
            const int nu = pv->para_2d().icloc(i);

            if (mu >= 0 && nu >= 0)
            {
                int iic = 0;
                if (ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(PARAM.inp.ks_solver))
                {
                    iic = mu + nu * pv->para_2d().nrloc();
                }
                else
                {
                    iic = mu * pv->para_2d().ncloc() + nu;
                }
                for (int is = 0; is < nspin; is++)
                {
                    for (int ik = 0; ik < nks / nspin; ik++)
                    {
                        e_delta_band_tmp += dm[ik + is * nks / nspin][nu * pv->para_2d().nrloc() + mu]
                                            * V_delta[ik][iic];
                    }
                }
            }
        }
    }
    const double* e_delta_band_ptr = reinterpret_cast<const double*>(&e_delta_band_tmp);
    e_delta_band = e_delta_band_ptr[0]; // real part in complex case
#ifdef __MPI
    Parallel_Reduce::reduce_all(e_delta_band);
#endif
    ModuleBase::timer::end("DeePKS_domain", "cal_e_delta_band");
    return;
}

template <typename TK, typename TH>
void DeePKS_domain::collect_h_mat(const Parallel_Orbitals& pv,
                                  const std::vector<std::vector<TK>>& h_in,
                                  std::vector<TH>& h_out,
                                  const int nlocal,
                                  const int nks)
{
    ModuleBase::TITLE("DeePKS_domain", "collect_h_tot");

    // construct the total H matrix
    for (int k = 0; k < nks; k++)
    {
#ifdef __MPI
        int ir = 0;
        int ic = 0;
        for (int i = 0; i < nlocal; i++)
        {
            std::vector<TK> lineH(nlocal - i, TK(0.0));

            ir = pv.para_2d().irloc(i);
            if (ir >= 0)
            {
                // data collection
                for (int j = i; j < nlocal; j++)
                {
                    ic = pv.para_2d().icloc(j);
                    if (ic >= 0)
                    {
                        int iic = 0;
                        if (ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(PARAM.inp.ks_solver))
                        {
                            iic = ir + ic * pv.para_2d().nrloc();
                        }
                        else
                        {
                            iic = ir * pv.para_2d().ncloc() + ic;
                        }
                        lineH[j - i] = h_in[k][iic];
                    }
                }
            }

            Parallel_Reduce::reduce_all(lineH.data(), nlocal - i);

            for (int j = i; j < nlocal; j++)
            {
                h_out[k](i, j) = lineH[j - i];
                h_out[k](j, i) = h_out[k](i, j); // H is a symmetric matrix
            }
        }
#else
        for (int i = 0; i < nlocal; i++)
        {
            for (int j = i; j < nlocal; j++)
            {
                h_out[k](i, j) = h_in[k][i * nlocal + j];
                h_out[k](j, i) = h_out[k](i, j); // H is a symmetric matrix
            }
        }
#endif
    }
}

template <typename TK, typename TH, typename TR>
void DeePKS_domain::get_h_tot(const Parallel_Orbitals& pv,
                              hamilt::HamiltLCAO<TK, TR>* p_ham,
                              std::vector<TH>& h_tot,
                              const int nlocal,
                              const int nks,
                              const char matrix_type) // 'H' for H(k), 'S' for S(k)
{
    ModuleBase::TITLE("DeePKS_domain", "get_h_tot");
    TK* (hamilt::HamiltLCAO<TK, TR>::*getMatrixFunc)() const = nullptr;
    if (matrix_type == 'H')
    {
        getMatrixFunc = &hamilt::HamiltLCAO<TK, TR>::getHk;
    }
    else if (matrix_type == 'S')
    {
        getMatrixFunc = &hamilt::HamiltLCAO<TK, TR>::getSk;
    }
    else
    {
        throw std::invalid_argument("Invalid matrix_type. Use 'H' for H(k) or 'S' for S(k).");
    }
    std::vector<std::vector<TK>> h_mat(nks, std::vector<TK>(pv.para_2d().size()));
    for (int ik = 0; ik < nks; ik++)
    {
        h_tot[ik].create(nlocal, nlocal);
        p_ham->updateHk(ik);
        const TK* hk_ptr = (p_ham->*getMatrixFunc)();
        for (int i = 0; i < pv.para_2d().size(); i++)
        {
            h_mat[ik][i] = hk_ptr[i];
        }
    }
    DeePKS_domain::collect_h_mat<TK, TH>(pv, h_mat, h_tot, nlocal, nks);
}

template void DeePKS_domain::cal_e_delta_band<double>(const std::vector<std::vector<double>>& dm,
                                                      const std::vector<std::vector<double>>& V_delta,
                                                      const int nks,
                                                      const int nspin,
                                                      const Parallel_Orbitals* pv,
                                                      double& e_delta_band);
template void DeePKS_domain::cal_e_delta_band<std::complex<double>>(
    const std::vector<std::vector<std::complex<double>>>& dm,
    const std::vector<std::vector<std::complex<double>>>& V_delta,
    const int nks,
    const int nspin,
    const Parallel_Orbitals* pv,
    double& e_delta_band);

template void DeePKS_domain::collect_h_mat<double, ModuleBase::matrix>(const Parallel_Orbitals& pv,
                                                                       const std::vector<std::vector<double>>& h_in,
                                                                       std::vector<ModuleBase::matrix>& h_out,
                                                                       const int nlocal,
                                                                       const int nks);

template void DeePKS_domain::collect_h_mat<std::complex<double>, ModuleBase::ComplexMatrix>(
    const Parallel_Orbitals& pv,
    const std::vector<std::vector<std::complex<double>>>& h_in,
    std::vector<ModuleBase::ComplexMatrix>& h_out,
    const int nlocal,
    const int nks);

template void DeePKS_domain::get_h_tot<double, ModuleBase::matrix, double>(const Parallel_Orbitals& pv,
                                                                           hamilt::HamiltLCAO<double, double>* p_ham,
                                                                           std::vector<ModuleBase::matrix>& h_tot,
                                                                           const int nlocal,
                                                                           const int nks,
                                                                           const char matrix_type);

template void DeePKS_domain::get_h_tot<std::complex<double>, ModuleBase::ComplexMatrix, double>(
    const Parallel_Orbitals& pv,
    hamilt::HamiltLCAO<std::complex<double>, double>* p_ham,
    std::vector<ModuleBase::ComplexMatrix>& h_tot,
    const int nlocal,
    const int nks,
    const char matrix_type);

template void DeePKS_domain::get_h_tot<std::complex<double>, ModuleBase::ComplexMatrix, std::complex<double>>(
    const Parallel_Orbitals& pv,
    hamilt::HamiltLCAO<std::complex<double>, std::complex<double>>* p_ham,
    std::vector<ModuleBase::ComplexMatrix>& h_tot,
    const int nlocal,
    const int nks,
    const char matrix_type);
template <typename TR>
void DeePKS_domain::build_model_hr(
    const torch::Tensor &model_gradient,
    const std::vector<torch::Tensor> &gevdm,
    const std::vector<hamilt::HContainer<double> *> &phialpha,
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &grid,
    hamilt::HContainer<TR> &hr)
{
    const torch::Tensor g = model_gradient.reshape({ucell.nat, -1});
    std::vector<torch::Tensor> gdm;
    int offset = 0;
    for (const torch::Tensor &gev : gevdm)
    {
        const int nm = gev.size(-1);
        gdm.push_back(torch::einsum("av,avmn->amn", {g.slice(1, offset, offset + nm), gev}).contiguous());
        offset += nm;
    }
    DeePKS_domain::iterate_ad2(
        ucell, grid, orb, false,
        [&](const int iat, const ModuleBase::Vector3<double> &, const int atom1, const ModuleBase::Vector3<double> &,
            const int, const int, ModuleBase::Vector3<int> r1, const int atom2, const ModuleBase::Vector3<double> &,
            const int, const int, ModuleBase::Vector3<int> r2)
        {
            const std::vector<int> rows = pv.get_indexes_row(atom1);
            const std::vector<int> cols = pv.get_indexes_col(atom2);
            const hamilt::BaseMatrix<double> *left = phialpha[0]->find_matrix(iat, atom1, r1);
            const hamilt::BaseMatrix<double> *right = phialpha[0]->find_matrix(iat, atom2, r2);
            if (rows.empty() || cols.empty() || left == nullptr || right == nullptr)
            {
                return;
            }
            const ModuleBase::Vector3<int> r = r2 - r1;
            hamilt::BaseMatrix<TR> *matrix = hr.find_matrix(atom1, atom2, r);
            if (matrix == nullptr)
            {
                hamilt::AtomPair<TR> pair(atom1, atom2, r, &pv);
                hr.insert_pair(pair);
                matrix = hr.find_matrix(atom1, atom2, r);
                matrix->allocate(nullptr, true);
            }
            int ib = 0;
            for (const torch::Tensor &block : gdm)
            {
                const int nm = block.size(-1);
                const double *derivative = block.data_ptr<double>() + iat * nm * nm;
                for (std::size_t i = 0; i < rows.size(); ++i)
                {
                    for (std::size_t j = 0; j < cols.size(); ++j)
                    {
                        double value = 0.0;
                        for (int m = 0; m < nm; ++m)
                        {
                            for (int n = 0; n < nm; ++n)
                            {
                                value += left->get_value(rows[i], ib + m) * derivative[m * nm + n] *
                                         right->get_value(cols[j], ib + n);
                            }
                        }
                        // Model derivatives are Hartree; HContainer is internal Ry.
                        const TR correction = TR(value * 2.0);
                        matrix->add_element(i, j, correction);
                    }
                }
                ib += nm;
            }
        });
}

template void DeePKS_domain::build_model_hr<double>(
    const torch::Tensor &,
    const std::vector<torch::Tensor> &,
    const std::vector<hamilt::HContainer<double> *> &,
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    hamilt::HContainer<double> &);
template void DeePKS_domain::build_model_hr<std::complex<double>>(
    const torch::Tensor &,
    const std::vector<torch::Tensor> &,
    const std::vector<hamilt::HContainer<double> *> &,
    const UnitCell &,
    const LCAO_Orbitals &,
    const Parallel_Orbitals &,
    const Grid_Driver &,
    hamilt::HContainer<std::complex<double>> &);

#endif
