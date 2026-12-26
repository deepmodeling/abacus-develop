#include "to_w90_lcao_pw.h"

#include "source_io/module_parameter/parameter.h"
#include "source_base/module_math/math_integral.h"
#include "source_base/module_math/math_polyint.h"
#include "source_base/module_math/math_sphbes.h"
#include "source_base/module_math/math_ylmreal.h"
#include "source_base/parallel_reduce.h"
#include "source_base/module_out/binstream.h"

#include "source_psi/psi_init_nao.h"
#ifdef __LCAO
toW90_LCAO_IN_PW::toW90_LCAO_IN_PW(
    const bool &out_wannier_mmn, 
    const bool &out_wannier_amn, 
    const bool &out_wannier_unk, 
    const bool &out_wannier_eig,
    const bool &out_wannier_wvfn_formatted, 
    const std::string &nnkpfile,
    const std::string &wannier_spin,
    const int &nspin,
    const int &nbands,
    const int &nqx,
    const double &dq,
    const int &npol
)
    : toW90_PW(out_wannier_mmn, out_wannier_amn, out_wannier_unk, out_wannier_eig,
      out_wannier_wvfn_formatted, nnkpfile, wannier_spin, nspin, nbands, nqx, dq, npol)
{
}

void toW90_LCAO_IN_PW::calculate(
    UnitCell& ucell,
    const ModuleBase::matrix& ekb,
    const ModulePW::PW_Basis_K* wfcpw,
    const ModulePW::PW_Basis_Big* bigpw,
    const Structure_Factor& sf,
    const K_Vectors& kv,
    const psi::Psi<std::complex<double>>* psi,
    const Parallel_Orbitals *pv
)
{
    this->ParaV = pv;

    read_nnkp(ucell, kv);

    if (nspin_ == 2)
    {
        if (wannier_spin == "up")
        {
            start_k_index = 0;
        }
        else if (wannier_spin == "down")
        {
            start_k_index = num_kpts / 2;
        }
        else
        {
            ModuleBase::WARNING_QUIT("toW90::calculate", "Error wannier_spin set,is not \"up\" or \"down\" ");
        }
    }

    std::unique_ptr<psi::Psi<std::complex<double>>> unk_inLcao = get_unk_from_lcao(ucell, sf, *psi, wfcpw, kv);

    if (out_wannier_eig)
    {
        out_eig(ekb);
    }

#ifdef __MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif

    // To calculate the Mmn and Amn files, cal_band_index needs to be modified, 
    // because the wave function unk_inLcao only stores the energy bands that need to be calculated.
    for (int ib = 0; ib < num_bands; ib++)
    {
        cal_band_index[ib] = ib;
    }

    if (out_wannier_mmn)
    {
        cal_Mmn(*unk_inLcao, wfcpw);
    }

    if (out_wannier_amn)
    {
        cal_Amn(*unk_inLcao, wfcpw);
    }

    if (out_wannier_unk)
    {
        out_unk(*unk_inLcao, wfcpw, bigpw);
    }
}

std::unique_ptr<psi::Psi<std::complex<double>>> toW90_LCAO_IN_PW::get_unk_from_lcao(
    const UnitCell& ucell,
    const Structure_Factor& sf,
    const psi::Psi<std::complex<double>>& psi_in,
    const ModulePW::PW_Basis_K* wfcpw,
    const K_Vectors& kv)
{
    // Each spinor coefficient pair (2*iw, 2*iw+1) multiplies the same
    // spatial NAO. The spin-rotated initialization basis has a different
    // row order and already contains spin amplitudes.
    const int components = nspin_ == 4 ? 2 : 1;
    psi_init_nao<std::complex<double>> spatial_nao;
    spatial_nao.prepare_params(nqx_, dq_, 1, PARAM.inp.orbital_dir);
    // Request one polarization with no random band padding.
    spatial_nao.initialize(&sf, wfcpw, &ucell, kv.ik2iktot, 1, GlobalV::MY_RANK, 1, 0);
    const int num_orbitals = spatial_nao.nbands_start();
    if (npol_ != components || num_orbitals * components != PARAM.globalv.nlocal)
    {
        ModuleBase::WARNING_QUIT("toW90_LCAO_IN_PW::get_unk_from_lcao",
                                 "Spatial NAO count does not match the LCAO spin layout");
    }
    spatial_nao.tabulate();

    const int npwx = wfcpw->npwk_max;
    ModuleBase::ComplexMatrix orbital_in_G(num_orbitals, npwx);
    using PsiCd = psi::Psi<std::complex<double>>;
    std::unique_ptr<PsiCd> unk_inLcao(new PsiCd(num_kpts,
                                                num_bands,
                                                npwx*npol_,
                                                kv.ngk,
                                                true));
    unk_inLcao->zero_out();

    for (int ik = 0; ik < num_kpts; ik++)
    {
        int npw = kv.ngk[ik];
        spatial_nao.init_psig(orbital_in_G.c, ik);

        ModuleBase::ComplexMatrix lcao_wfc_global;
        get_lcao_wfc_global_ik(ik, psi_in, lcao_wfc_global);

        if (nspin_ != 4)
        {
            for (int ib = 0; ib < num_bands; ib++)
            {
                for (int ig = 0; ig < npw; ig++)
                {
                    for (int iw = 0; iw < num_orbitals; iw++)
                    {
                        (*unk_inLcao)(ik, ib, ig) +=  lcao_wfc_global(ib, iw) * orbital_in_G(iw, ig);
                    }
                }

                std::complex<double> anorm(0.0, 0.0);
                for (int ig = 0; ig < npw; ig++)
                {
                    anorm = anorm + conj((*unk_inLcao)(ik, ib, ig)) * (*unk_inLcao)(ik, ib, ig);
                }

                Parallel_Reduce::reduce_all(anorm);

                for (int ig = 0; ig < npw; ig++)
                {
                    (*unk_inLcao)(ik, ib, ig) = (*unk_inLcao)(ik, ib, ig) / sqrt(anorm);
                }
            }
        }
        else
        {
            for (int ib = 0; ib < num_bands; ib++)
            {
                for (int ig = 0; ig < npw; ig++)
                {
                    for (int iw = 0; iw < num_orbitals; iw++)
                    {
                        (*unk_inLcao)(ik, ib, ig) +=  lcao_wfc_global(ib, 2*iw) * orbital_in_G(iw, ig);
                        (*unk_inLcao)(ik, ib, ig+npwx) +=  lcao_wfc_global(ib, 2*iw+1) * orbital_in_G(iw, ig);
                    }
                }

                std::complex<double> anorm(0.0, 0.0);
                for (int ig = 0; ig < npw; ig++)
                {
                    anorm = anorm + conj((*unk_inLcao)(ik, ib, ig)) * (*unk_inLcao)(ik, ib, ig)
                            + conj((*unk_inLcao)(ik, ib, ig+npwx)) * (*unk_inLcao)(ik, ib, ig+npwx);
                }

                Parallel_Reduce::reduce_all(anorm);

                for (int ig = 0; ig < npw; ig++)
                {
                    (*unk_inLcao)(ik, ib, ig) = (*unk_inLcao)(ik, ib, ig) / sqrt(anorm);
                    (*unk_inLcao)(ik, ib, ig+npwx) = (*unk_inLcao)(ik, ib, ig+npwx) / sqrt(anorm);
                }
            }
        }

    }

#ifdef __MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif

    return unk_inLcao;
}

void toW90_LCAO_IN_PW::get_lcao_wfc_global_ik(
    const int ik, 
    const psi::Psi<std::complex<double>>& psi_in, 
    ModuleBase::ComplexMatrix &lcao_wfc_global
)
{
    lcao_wfc_global.create(num_bands, PARAM.globalv.nlocal);

    int count_b = -1;
    int row = this->ParaV->para_2d().nrloc();
    int global_row_index = 0;
    for (int ib = 0; ib < nbands_; ib++)
    {
        if (exclude_bands.count(ib)) { continue;
}
        count_b++;

        int ic = this->ParaV->para_2d().icloc(ib);

        if (ic >= 0)
        {
            for (int ir = 0; ir < row; ir++)
            {
                global_row_index = this->ParaV->para_2d().irglb(ir);
                lcao_wfc_global(count_b, global_row_index) = psi_in(ik, ic, ir);
            }
        }
    }

    Parallel_Reduce::reduce_all(lcao_wfc_global.c, lcao_wfc_global.size);

}
#endif
