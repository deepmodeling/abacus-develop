#include "ctrl_scf_lcao.h" // use ctrl_scf_lcao()
#include "source_hamilt/module_xc/exx_info.h"

#include "source_base/formatter.h"
#include "source_base/fs_compat.h" // use ModuleBase::ensure_directory
#include "source_base/global_function.h" // use ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER
#include "source_base/module_out/filename.h"
#include "source_base/tool_quit.h" // use ModuleBase::WARNING_QUIT
#include "source_estate/elecstate_lcao.h" // use elecstate::ElecState
#include "source_hamilt/hamilt.h"         // use Hamilt<T>
#include "source_lcao/hamilt_lcao.h"      // use hamilt::HamiltLCAO<TK, TR>

#include <complex>
#include <fstream>

// functions
#include "../module_unk/berryphase.h"                          // use berryphase
#include "source_lcao/module_op/angmom_op_mat.h"              // use Angmom_op()
#include "source_lcao/module_op/mom_op_mat.h"                 // use Momentum_op::calculate()
#include "source_io/module_hs/output_mat_sparse.h"                   // use ModuleIO::output_mat_sparse()
#include "source_io/module_ml/io_npz.h"                       // use ModuleIO::output_mat_npz()
#include "source_io/module_dhs/write_dh.h"                    // use ModuleIO::write_dH_components()
#include "source_io/module_hs/hterm_writer.h"         // use ModuleIO::write_h_*
#include "../module_hs/hsr_writer.h"                               // use ModuleIO::write_hsr()
#include "../module_mulliken/cal_mag.h"                          // use cal_mag()
#include "../module_wannier/to_w90_lcao.h"                   // use toW90_LCAO
#include "../module_wannier/to_w90_lcao_pw.h"             // use toW90_LCAO_IN_PW
#include "../module_hs/hs_dense_io.h"                           // use ModuleIO::save_mat()
#include "../module_hs/vxc_op_mat.h"                            // use ModuleIO::write_Vxc()
#include "../module_energy/write_eband_terms.h"                 // use ModuleIO::write_eband_terms()
#include "source_io/module_hs/hsk_writer.h"                            // use ModuleIO::write_hsk()
#include "source_io/module_hs/dense_text_body.h"                       // use ModuleIO::write_dense_text_body()
#include "source_base/module_external/scalapack_connector.h"            // use Cpxgemr2d<>()
#include "source_hsolver/parallel_k2d.h"                                // use Parallel_2d
#include "source_cell/ucell_io.h"                                       // use ModuleIO::UcellIO::write_ucell()
#include "../module_dm/write_dmk.h"                           // use ModuleIO::write_dmk()
#include "../module_dm/write_dmr.h"                           // use ModuleIO::write_dmr()
#include "../module_dos/write_dos_lcao.h"                      // use ModuleIO::write_dos_lcao()
#include "../module_wf/write_wfc_nao.h"                       // use ModuleIO::write_wfc_nao()
#include "../module_output/write_notice.h"                     // use ModuleIO::write_notice()
#include "source_lcao/module_deltaspin/lambda_loop_helper.h"   // print_Mi / print_Mag_Force free functions
#include "source_lcao/module_deltaspin/spin_constrain.h"   // use spinconstrain::SpinConstrain<TK>
#include "source_lcao/module_operator_lcao/ekinetic.h" // use hamilt::EKinetic
#ifdef __MLALGO
#include "source_lcao/module_deepks/lcao_deepks.h"
#include "source_lcao/module_deepks/lcao_deepks_iface.h"
#endif
#ifdef __EXX
#include "source_io/module_restart/restart_exx_csr.h"
#include "source_lcao/module_ri/exx_lri_interface.h" // use EXX codes
#include "source_lcao/module_rpa/rpa_lri.h"          // use RPA code
#endif
#include "../module_qo/to_qo.h"                // use toQO
#include "source_lcao/module_rdmft/rdmft.h" // use RDMFT codes
#include "source_lcao/rho_tau_lcao.h"       // mohan add 2025-10-24
#include "source_lcao/module_operator_lcao/overlap.h" // use hamilt::Overlap for NAMD

#ifdef __EXX
template <typename TK>
void setup_exx_h_params(ModuleIO::WriteHParams& h_params, Exx_NAO<TK>& exx_nao, const Exx_Info& exx_info)
{
    // Only the gamma-only (TK==double) specialization below actually writes V^EXX(R).
    // This generic body is instantiated for the multi-k (TK==std::complex) path, where the
    // EXX-H output is unsupported. Reject it explicitly here so the request cannot be silently
    // dropped (the WARNING_QUIT inside write_h_exx is unreachable at multi-k).
    ModuleBase::WARNING_QUIT("setup_exx_h_params",
                             "out_mat_exxk (legacy out_mat_h_exx) is only supported for gamma-only: "
                             "the V^EXX(R) output is not available at multi-k. Use gamma_only.");
}

template <>
void setup_exx_h_params<double>(ModuleIO::WriteHParams& h_params, Exx_NAO<double>& exx_nao, const Exx_Info& exx_info)
{
    if (exx_info.info_global.cal_exx)
    {
        if (exx_nao.exd) { h_params.exd = exx_nao.exd.get(); }
        if (exx_nao.exc) { h_params.exc = exx_nao.exc.get(); }
        ModuleIO::write_h_exx(h_params, exx_info);
    }
}
#endif

template <typename TK, typename TR>
void ModuleIO::ctrl_scf_lcao(UnitCell& ucell,
                             const Input_para& inp,
                             K_Vectors& kv,
                             elecstate::ElecState* pelec,
                             module_dm::DensityMatrix<TK, double>* dm, // mohan add 2025-11-04
                             Parallel_Orbitals& pv,
                             Grid_Driver& gd,
                             psi::Psi<TK>* psi,
                             hamilt::HamiltLCAO<TK, TR>* p_hamilt,
                             Plus_U_Base& dftu, // mohan add 2025-11-07
                             TwoCenterBundle& two_center_bundle,
                             LCAO_Orbitals& orb,
                             const ModulePW::PW_Basis_K* pw_wfc,   // for berryphase
                             const ModulePW::PW_Basis* pw_rho,     // for berryphase
                             const ModulePW::PW_Basis_Big* pw_big, // for Wannier90
                             Structure_Factor& sf,           // for Wannier90
                             const ModulePW::PW_Basis* pw_rhod,    // dense charge grid (for dH veff pots)
                             const ModuleBase::matrix& vloc,       // local pseudopotential (for dH veff pots)
                             surchem& solvent,                     // solvent model (for dH veff pots)
                             rdmft::RDMFT<TK, TR>& rdmft_solver,   // for RDMFT
                             Setup_DeePKS<TK>& deepks,
                             Exx_NAO<TK>& exx_nao,
                             const Exx_Info& exx_info,
                             const bool conv_esolver,
                             const bool scf_nmax_flag,
                             const bool last_ion_step,
                             const int istep,
                             std::ofstream& ofs_running)
{
    ModuleBase::TITLE("ModuleIO", "ctrl_scf_lcao");
    ModuleBase::timer::start("ModuleIO", "ctrl_scf_lcao");

    // The local storage of every square NAO matrix depends on the eigensolver:
    // the column-major solvers keep mat[i + j * nrloc] in each local block. The
    // text body of DM(k), H(k)/S(k) and T(k) is documented as row-major, so the
    // writers need this flag to emit (i, j) instead of the transpose.
    const std::string& ks_solver = inp.ks_solver;
    const bool column_major_source = ModuleBase::GlobalFunc::IS_COLUMN_MAJOR_KS_SOLVER(ks_solver);

    //*****
    // if istep_in = -1, istep will not appear in file name
    // if iter_in = -1, iter will not appear in file name
    int istep_in = -1;
    int iter_in = -1;
    bool out_flag = false;
    if (inp.out_freq_ion > 0) // default value of out_freq_ion is 0
    {
        // The final ionic step is always written: even when it is off the
        // output cadence, the final geometry still has to be persisted. The
        // final step is independent of SCF convergence (an unconverged final
        // step is still useful), and it is not duplicated when it happens to
        // fall on the cadence because this function writes at most once.
        if (istep % inp.out_freq_ion == 0 || last_ion_step)
        {
            istep_in = istep;
            out_flag = true;
        }
    }
    // With out_freq_ion == 0 every converged SCF is written; the final step is
    // added as a fallback for a final SCF that neither converged nor reached
    // scf_nmax. In RT-TDDFT istep is the cumulative electronic evolution step.
    else if (conv_esolver || scf_nmax_flag || last_ion_step) // mohan add scf_nmax_flag on 20250921
    {
        out_flag = true;
    }

    if (!out_flag)
    {
        ModuleBase::timer::end("ModuleIO", "ctrl_scf_lcao");
        return;
    }

    //*****

    const int out_app_flag = inp.out_app_flag;
    const bool gamma_only = PARAM.globalv.gamma_only_local;
    const int nspin = inp.nspin;
    const std::string global_out_dir = PARAM.globalv.global_out_dir;
    const std::string global_mat_dir = PARAM.globalv.global_mat_dir;
    const std::string global_matrix_dir = PARAM.globalv.global_matrix_dir;
    const int npol = PARAM.globalv.npol;
    const int nlocal = PARAM.globalv.nlocal;
    const bool cal_force = inp.cal_force;
    const int my_rank = GlobalV::MY_RANK;
    const int drank = GlobalV::DRANK;

    //------------------------------------------------------------------
    //! 1) print out density of states (DOS)
    //------------------------------------------------------------------
    if (inp.out_dos[0] != 0)
    {
        const std::string global_dos_dir = PARAM.globalv.global_dos_dir;
        // Mode-2 DOS/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_dos_dir);
        ModuleIO::write_dos_lcao(psi,
                                 p_hamilt,
                                 pv,
                                 ucell,
                                 kv,
                                 inp.nbands,
                                 pelec->eferm,
                                 pelec->ekb,
                                 pelec->wg,
                                 inp.dos_edelta_ev,
                                 inp.dos_scale,
                                 inp.dos_sigma,
                                 inp.out_dos[0],
                                 out_app_flag,
                                 inp.out_dos[1],
                                 istep,
                                 inp.nspin,
                                 PARAM.globalv.nlocal,
                                 PARAM.globalv.dos_setemax,
                                 inp.dos_emax_ev,
                                 PARAM.globalv.dos_setemin,
                                 inp.dos_emin_ev,
                                 PARAM.globalv.two_fermi,
                                 inp.bndpar,
                                 global_dos_dir,
                                 ofs_running);
    }

    //------------------------------------------------------------------
    //! 2) Output density matrix DM(R)
    //------------------------------------------------------------------
    if (inp.out_dmr[0])
    {
        // Mode-2 MAT/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_mat_dir);
        const int precision = inp.out_dmr[1];

        ModuleIO::write_dmr(dm->get_dmr_vec(), &ucell, precision, pv.para_2d(), out_app_flag,
            ucell.get_iat2iwt(), ucell.nat, global_mat_dir, istep, ofs_running);
    }

    //------------------------------------------------------------------
    //! 3) Output density matrix DM(k)
    //------------------------------------------------------------------
    if (inp.out_dmk[0])
    {
        // Mode-2 MAT/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_mat_dir);
        std::vector<double> efermis(nspin == 2 ? 2 : 1);
        for (int ispin = 0; ispin < efermis.size(); ispin++)
        {
            efermis[ispin] = pelec->eferm.get_efval(ispin);
        }
        const int precision = inp.out_dmk[1];

        ModuleIO::write_dmk(dm->get_dmk_vec(), kv, precision, efermis, &(ucell), pv.para_2d(),
                            column_major_source, global_mat_dir, istep, out_app_flag, ofs_running);
    }

    //------------------------------------------------------------------
    // 4) Output H(k) and S(k) matrices for each k-point
    //------------------------------------------------------------------
    const int hsk_out_type = inp.out_hsk[0];
    if (hsk_out_type == 1 || hsk_out_type == 2)
    {
        // Mode-2 MAT/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_mat_dir);
        const int precision = inp.out_hsk[1];
        std::vector<double> efermis(nspin == 2 ? 2 : 1);
        for (int ispin = 0; ispin < efermis.size(); ispin++)
        {
            efermis[ispin] = pelec->eferm.get_efval(ispin);
        }
        ModuleIO::write_hsk(global_mat_dir,
                            nspin,
                            kv.get_nks(),
                            kv.get_nkstot(),
                            kv.ik2iktot,
                            kv.isk,
                            p_hamilt,
                            pv,
                            kv,
                            &(ucell),
                            efermis,
                            gamma_only,
                            out_app_flag,
                            istep,
                            hsk_out_type,
                            precision,
                            PARAM.globalv.nlocal,
                            PARAM.inp.ks_solver,
                            GlobalV::DRANK,
                            ofs_running);
    }

    //------------------------------------------------------------------
    //! 5) Output electronic wavefunctions Psi(k)
    //------------------------------------------------------------------
    if (elecstate::ElecStateLCAO<TK>::out_wfc_lcao)
    {
        ModuleIO::write_wfc_nao(elecstate::ElecStateLCAO<TK>::out_wfc_lcao,
                                out_app_flag,
                                psi[0],
                                pelec->ekb,
                                pelec->wg,
                                kv.kvec_c,
                                kv.ik2iktot,
                                kv.get_nkstot(),
                                pv,
                                nspin,
                                ofs_running,
                                istep);
    }

    //------------------------------------------------------------------
    //! 6) Output DeePKS information
    //------------------------------------------------------------------
#ifdef __MLALGO
    // need control parameter
    hamilt::HamiltLCAO<TK, TR>* p_ham_deepks = p_hamilt;
    LCAO_Deepks_Interface<TK, TR> deepks_interface(&deepks.ld);

    deepks_interface.out_deepks_labels(pelec->f_en.etot,
                                       kv.get_nks(),
                                       ucell.nat,
                                       PARAM.globalv.nlocal,
                                       pelec->ekb,
                                       kv.kvec_d,
                                       ucell,
                                       orb,
                                       gd,
                                       &pv,
                                       *psi,
                                       dm,
                                       p_ham_deepks,
                                       -1,   // -1 when called in after scf
                                       true, // no used when after scf
                                       GlobalV::MY_RANK,
                                       ofs_running);
#endif

    //------------------------------------------------------------------
    //! 7a) Output H(R) and S(R) matrices in CSR format
    //------------------------------------------------------------------
    if (inp.out_hsr[0] == 1 || inp.out_hsr[0] == 2)
    {
        // Mode-2 MAT/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_mat_dir);
        const int precision = inp.out_hsr[1];
        std::vector<hamilt::HContainer<TR>*> hr_vec = p_hamilt->getHR_vector();
        const hamilt::HContainer<TR>* sr = p_hamilt->getSR();

        ModuleIO::write_hsr(hr_vec, sr, &ucell, inp.out_hsr[0], precision, pv.para_2d(),
                            out_app_flag, gamma_only, ucell.get_iat2iwt(), ucell.nat, istep,
                            global_mat_dir, pelec->eferm,
                            ofs_running);
    }

    //------------------------------------------------------------------
    //! 7a.0) Output compact H(R) in text CSR format for DeepH
    //------------------------------------------------------------------
    if (inp.out_hsr[0] == 4)
    {
        // Mode-2 MAT/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_mat_dir);
        const int precision = inp.out_hsr[1];
        std::vector<hamilt::HContainer<TR>*> hr_vec = p_hamilt->getHR_vector();
        const hamilt::HContainer<TR>* sr = p_hamilt->getSR();

        ModuleIO::write_hsr_compact(hr_vec, sr, &ucell, precision, pv.para_2d(),
                                    out_app_flag, gamma_only, ucell.get_iat2iwt(), ucell.nat, istep,
                                    global_mat_dir, pelec->eferm,
                                    ofs_running);
    }

    //------------------------------------------------------------------
    //! 7a.1) Output H(R), S(R), and DM(R) matrices in NPZ format
    //------------------------------------------------------------------
    const bool output_hsr_npz = inp.out_hsr[0] == 3 || inp.out_hsr_npz_compat;
    if (output_hsr_npz)
    {
        // Mode-2 MAT/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_mat_dir);
        std::string zipname = global_mat_dir + "sr_nao.npz";
        ModuleIO::output_mat_npz(ucell, zipname, *(p_hamilt->getSR()));
    }

    if (inp.out_hr_npz || output_hsr_npz)
    {
        // Mode-2 MAT/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_mat_dir);
        std::vector<hamilt::HContainer<TR>*> hr_vec = p_hamilt->getHR_vector();
        for (int ispin = 0; ispin < hr_vec.size(); ++ispin)
        {
            std::string zipname
                = global_mat_dir + "hrs" + std::to_string(ispin + 1) + "_nao.npz";
            ModuleIO::output_mat_npz(ucell, zipname, *(hr_vec[ispin]));
        }
    }

    if (inp.out_dm_npz)
    {
        // Mode-2 MAT/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_mat_dir);
        const std::vector<hamilt::HContainer<double>*>& dmr_vec = dm->get_dmr_vec();
        for (int ispin = 0; ispin < dmr_vec.size(); ++ispin)
        {
            std::string zipname
                = global_mat_dir + "output_DM" + std::to_string(ispin) + ".npz";
            ModuleIO::output_mat_npz(ucell, zipname, *(dmr_vec[ispin]));
        }
    }

    //------------------------------------------------------------------
    //! 7b) Output dH, dS, T, r matrices (old sparse path, without H/S), only for multi-k
    //------------------------------------------------------------------
    hamilt::Hamilt<TK>* p_ham_tk = static_cast<hamilt::Hamilt<TK>*>(p_hamilt);

    ModuleIO::MatSparseOutputOptions mat_sparse_options;
    mat_sparse_options.out_mat_dh = inp.out_mat_dh[0];
    mat_sparse_options.out_mat_ds = inp.out_mat_ds[0];
    mat_sparse_options.out_mat_t = inp.out_mat_t[0];
    mat_sparse_options.out_mat_r = inp.out_mat_r[0];
    mat_sparse_options.dh_precision = inp.out_mat_dh[1];
    mat_sparse_options.ds_precision = inp.out_mat_ds[1];
    mat_sparse_options.t_precision = inp.out_mat_t[1];
    mat_sparse_options.r_precision = inp.out_mat_r[1];

    if(!PARAM.globalv.gamma_only_local)
    ModuleIO::output_mat_sparse(mat_sparse_options,
                                istep_in,
                                pelec->pot->get_eff_v(),
                                pv,
                                two_center_bundle,
                                orb,
                                ucell,
                                gd,
                                kv,
                                p_ham_tk,
                                &dftu,
                                global_out_dir,
                                global_matrix_dir,
                                inp.calculation,
                                out_app_flag,
                                nspin,
                                gamma_only,
                                npol,
                                nlocal,
                                cal_force,
                                ofs_running);

    //------------------------------------------------------------------
    //! 7c) Output atomic dH components (dT/dτ, dV^NL/dτ, dV^L/dτ, dV^H/dτ, dV^XC/dτ), only for nspin =1, 2 now
    //------------------------------------------------------------------
    if( PARAM.inp.nspin < 4 )
    {
        WriteDHParams dh_params;
        dh_params.ucell = &ucell;
        dh_params.gd = &gd;
        dh_params.pv = &pv;
        dh_params.two_center_bundle = &two_center_bundle;
        dh_params.orb = &orb;
        dh_params.kv = &kv;
        dh_params.v_eff = &pelec->pot->get_eff_v();
        dh_params.pot = pelec->pot;
        dh_params.chg = pelec->charge;
        // pelec->pot->get_eff_v() is the SUM V^L + V^H + V^XC; feeding it to cal_dH would
        // give the wrong potential for the separated V^L / V^H / V^XC outputs. Build one
        // dedicated Potential per term with exactly one component registered (see write_vxc.hpp).
        double dh_etxc = 0.0;
        double dh_vtxc = 0.0;
        elecstate::Potential* pot_vl = nullptr;
        elecstate::Potential* pot_vh = nullptr;
        elecstate::Potential* pot_vxc = nullptr;
        // out_mat_dh (total dH = sum of all terms) needs every veff potential regardless of the
        // per-component flags, so allocate all three when it is on; otherwise allocate per flag.
        if (inp.out_mat_dh_vl[0] || inp.out_mat_dh[0])
        {
            pot_vl = new elecstate::Potential(pw_rhod, pw_rho, &ucell, &vloc,
                const_cast<Structure_Factor*>(&sf), &solvent, &dh_etxc, &dh_vtxc);
            pot_vl->pot_register({"local"});
            pot_vl->update_from_charge(pelec->charge, &ucell);
        }
        if (inp.out_mat_dh_vh[0] || inp.out_mat_dh[0])
        {
            pot_vh = new elecstate::Potential(pw_rhod, pw_rho, &ucell, &vloc,
                const_cast<Structure_Factor*>(&sf), &solvent, &dh_etxc, &dh_vtxc);
            pot_vh->pot_register({"hartree"});
            pot_vh->update_from_charge(pelec->charge, &ucell);
        }
        if (inp.out_mat_dh_vxc[0] || inp.out_mat_dh[0])
        {
            pot_vxc = new elecstate::Potential(pw_rhod, pw_rho, &ucell, &vloc,
                const_cast<Structure_Factor*>(&sf), &solvent, &dh_etxc, &dh_vtxc);
            pot_vxc->pot_register({"xc"});
            pot_vxc->update_from_charge(pelec->charge, &ucell);
        }
        dh_params.pot_vl = pot_vl;
        dh_params.pot_vh = pot_vh;
        dh_params.pot_vxc = pot_vxc;
        dh_params.iat2iwt = ucell.get_iat2iwt();
        dh_params.nat = ucell.nat;
        dh_params.nspin = inp.nspin;
        dh_params.istep = istep;
        dh_params.gamma_only = gamma_only;
        dh_params.append = (out_app_flag == 1);
        dh_params.ofs_running = &ofs_running;
        if (PARAM.inp.nspin == 1 || PARAM.inp.nspin == 2)
        {
            // per-spin DM (1-indexed): nspin=1 -> {spin0}, nspin=2 -> {spin-up, spin-down}.
            // The Veff Hellmann-Feynman terms need these (V^H sums spins, V^XC is spin-resolved).
            for (int is = 1; is <= PARAM.inp.nspin; ++is)
            {
                dh_params.dmR.push_back(dm->get_dmr_ptr(is));
            }
        }
        // FIXME (known bug, not addressed in this PR): with MPI ranks > 1 the
        // Hellmann-Feynman path inside hamilt::Veff::cal_dH
        // (source_lcao/module_operator_lcao/veff_dh.cpp) may deadlock.
        // The vl branch issues collectives (PW FFT via Forces::cal_force_loc)
        // per orbital pair; until that path is made rank-lockstep, multi-rank
        // out_mat_dh runs can hang. Tracked as a follow-up; do NOT add a
        // rank-count guard here -- the integration tests (e.g.
        // tests/02_NAO_Gamma/scf_out_dh) exercise this path with np > 1.
        ModuleIO::write_dH_components(dh_params, exx_info);
        delete pot_vl;
        delete pot_vh;
        delete pot_vxc;
    }


    //------------------------------------------------------------------
    //! 7d) Output H components (T, Vnl, Vl, Vh, Vxc)
    //------------------------------------------------------------------
    {
        ModuleIO::WriteHParams h_params;
        h_params.ucell = &ucell;
        h_params.gd = &gd;
        h_params.pv = &pv;
        h_params.two_center_bundle = &two_center_bundle;
        h_params.orb = &orb;
        h_params.kv = &kv;
        h_params.pot = pelec->pot;
        h_params.chg = pelec->charge;
        h_params.rho_basis = pw_rho;
        h_params.nrxx = pw_rho->nrxx;
        h_params.nspin = nspin;
        h_params.istep = istep;
        h_params.append = (out_app_flag == 1);
        h_params.iat2iwt = ucell.get_iat2iwt();
        h_params.nat = ucell.nat;
        h_params.nlocal = PARAM.globalv.nlocal;
        h_params.gamma_only_local = gamma_only;
        h_params.npol = PARAM.globalv.npol;
        h_params.domag = PARAM.globalv.domag;
        h_params.domag_z = PARAM.globalv.domag_z;
        h_params.gga_grad = PARAM.inp.gga_grad;
        h_params.out_app_flag = out_app_flag;
        h_params.calculation = inp.calculation;
        // H(k) component matrices follow the selected matrix directory so
        // they land in MAT/ together with the other matrix outputs in mode 2
        h_params.global_out_dir = global_mat_dir;
        h_params.global_matrix_dir = global_matrix_dir;
        h_params.ks_solver = ks_solver;
        h_params.drank = GlobalV::DRANK;
        h_params.ofs_running = &ofs_running;
        // out_mat_h_t is a legacy alias for out_mat_tk (resolved at input
        // normalization); the dedicated write_h_t path is removed because it
        // duplicated the T(k) output of the out_mat_tk block below.
        if (inp.out_mat_vnlk[0])
        {
            // Mode-2 MAT/ subdirectory is created lazily at write time.
            ModuleBase::ensure_directory(global_mat_dir);
            h_params.precision = inp.out_mat_vnlk[1];
            ModuleIO::write_h_vnl(h_params);
        }
        if (inp.out_mat_vlk[0])
        {
            // Mode-2 MAT/ subdirectory is created lazily at write time.
            ModuleBase::ensure_directory(global_mat_dir);
            h_params.precision = inp.out_mat_vlk[1];
            ModuleIO::write_h_vl(h_params);
        }
        if (inp.out_mat_vhk[0])
        {
            // Mode-2 MAT/ subdirectory is created lazily at write time.
            ModuleBase::ensure_directory(global_mat_dir);
            h_params.precision = inp.out_mat_vhk[1];
            ModuleIO::write_h_vh(h_params);
        }
        if (inp.out_mat_vxck[0])
        {
            // Mode-2 MAT/ subdirectory is created lazily at write time.
            ModuleBase::ensure_directory(global_mat_dir);
            h_params.precision = inp.out_mat_vxck[1];
            ModuleIO::write_h_vxc(h_params);
        }
#ifdef __EXX
        if (inp.out_mat_exxk[0] && exx_info.info_global.cal_exx)
        {
            // Mode-2 MAT/ subdirectory is created lazily at write time.
            ModuleBase::ensure_directory(global_mat_dir);
            // V^EXX(R) output is wired for the gamma (TK==double) exx interfaces.
            h_params.precision = inp.out_mat_exxk[1];
            setup_exx_h_params(h_params, exx_nao, exx_info);
        }
#endif
    }
    //------------------------------------------------------------------
    //! 8) Output kinetic matrix
    //------------------------------------------------------------------
    if (inp.out_mat_tk[0])
    {
        // Mode-2 MAT/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_mat_dir);
        hamilt::HS_Matrix_K<TK> hsk(&pv, true);
        hamilt::HContainer<TR> hR(&pv);
        hamilt::Operator<TK>* ekinetic
            = new hamilt::EKinetic<hamilt::OperatorLCAO<TK, TR>>(&hsk,
                                                                    kv.kvec_d,
                                                                    &hR,
                                                                    p_hamilt->basis(),
                                                                    p_hamilt->layout(),
                                                                    &ucell,
                                                                    orb.cutoffs(),
                                                                    &gd,
                                                                    two_center_bundle.kinetic_orb.get());

        const int nspin_k = (nspin == 2 ? 2 : 1);
        // T(k) is spin-independent, so its filename carries no spin suffix
        // (same convention as S(k)); only the k index appears in the name.
        const int nspin_kinetic_name = 1;

        const int precision = inp.out_mat_tk[1];
        const bool binary = false; // tk text output, consistent with hk/sk
        const bool append_mat = (out_app_flag == 1) && (istep > 0);

        // Re-use the block-cyclic descriptor that save_mat uses so we
        // can Cpxgemr2d the distributed kinetic matrix to rank 0.
        const Parallel_Blkcyclic& pv_dist = pv.para_2d();
        Parallel_Blkcyclic pv_glb;
#ifdef __MPI
        pv_glb.set(nlocal, nlocal, nlocal, pv_dist.ictxt());
#endif

        for (int ik = 0; ik < kv.get_nks() / nspin_k; ++ik)
        {
            ekinetic->init(ik);

            // Build filename: T(k) is spin-independent so the spin index is
            // always 1.  The property is always "t"; filename_output inserts
            // the k-point index for multi-k runs and omits it for gamma_only.
            const std::string t_property = "t";
            const int t_out_type = binary ? 2 : 1;
            std::string t_fn = ModuleIO::filename_output(global_mat_dir,
                                                         t_property,
                                                         "nao",
                                                         ik,
                                                         kv.ik2iktot,
                                                         nspin_kinetic_name,
                                                         kv.get_nkstot(),
                                                         t_out_type,
                                                         out_app_flag,
                                                         gamma_only,
                                                         istep);

            // Gather the distributed T(k) matrix to rank 0 so we can write
            // the full-matrix body without MPI-aware row-by-row logic.
            std::vector<TK> t_global(my_rank == 0 ? nlocal * nlocal : 0);
#ifdef __MPI
            Cpxgemr2d<TK>(
            nlocal, nlocal,
            hsk.get_hk(), 1, 1,
            const_cast<int*>(pv_dist.desc()),
            t_global.data(), 1, 1,
            const_cast<int*>(pv_glb.desc()),
            pv_glb.ictxt());
#else
            t_global.assign(hsk.get_hk(), hsk.get_hk() + nlocal * nlocal);
#endif

            if (my_rank == 0)
            {
                std::ios_base::openmode mode = std::ios::out;
                if (append_mat)
                {
                    mode |= std::ios::app;
                }
                std::ofstream ofs(t_fn.c_str(), mode);
                if (!ofs.is_open())
                {
                    ofs_running << " WARNING: cannot open " << t_fn << std::endl;
                    continue;
                }

                // --- metadata block, aligned with write_dmk / write_hsk ---
                ofs << "Ionic_Step " << istep + 1 << std::endl;
                ofs << " " << nspin << " # number of spin directions" << std::endl;
                ofs << " 1 # spin index (T(k) is spin-independent)" << std::endl;
                ofs << " " << kv.get_nkstot_nospin() << " # total k points" << std::endl;
                ofs << " " << kv.get_nkstot() << " # total k points after symmetrized (if open)" << std::endl;
                ofs << " " << ik + 1 << " # k-point index" << std::endl;
                ofs << " " << kv.kvec_c[ik].x << " " << kv.kvec_c[ik].y << " " << kv.kvec_c[ik].z << " # k point coordinate (Cartesian)" << std::endl;
                ofs << " " << kv.kvec_d[ik].x << " " << kv.kvec_d[ik].y << " " << kv.kvec_d[ik].z << " # k point coordinate (direct)" << std::endl;
                ofs << " " << kv.wk[ik] << " # weight of this k point" << std::endl;
                ofs << " 0.0 # Fermi energy in Ry (not applicable to T(k))" << std::endl;
                ofs << " " << nlocal << " # number of localized basis" << std::endl;
                ofs << " " << nlocal << " " << nlocal << " # size of this matrix" << std::endl;
                ofs << std::endl;

                // --- UnitCell lattice block ---
                ModuleIO::UcellIO::write_ucell(ofs, &ucell);
                ofs << std::endl;

                // --- full matrix body, aligned with write_dmk / write_hsk ---
                ModuleIO::write_dense_text_body(ofs, t_global, nlocal, precision,
                                                column_major_source);

                ModuleIO::write_matrix_notice(ofs_running, "T(k)", t_fn);
            }
        }

        delete ekinetic;
    }

    //------------------------------------------------------------------
    //! 8b) Output exchange-correlation potential and band-decomposed energies
    //------------------------------------------------------------------
    const bool out_mat_xc_on = (inp.out_mat_xc[0] != 0);
    // Both run on the out_freq_ion rhythm: the MO-basis matrices only when
    // out_mat_xc is on, the eband_vxc* files for either switch.
    if (out_mat_xc_on || inp.out_eband)
    {
        const Charge& chg = *pelec->charge;
        if (out_mat_xc_on)
        {
            // Mode-2 MAT/ subdirectory is created lazily at write time.
            ModuleBase::ensure_directory(global_mat_dir);
        }
        const bool cal_exx = exx_info.info_global.cal_exx;
        const double etot_xc = pelec->f_en.etot;
#ifdef __EXX
        std::vector<std::map<int, std::map<RI_2D_Comm::TAC, RI::Tensor<double>>>>* hexxd_ptr = exx_nao.exd ? &exx_nao.exd->get_Hexxs() : nullptr;
        auto* hexxc_ptr = exx_nao.exc ? &exx_nao.exc->get_Hexxs() : nullptr;
#endif
        ModuleIO::write_Vxc<TK, TR>(nspin,
                                    istep,
                                    etot_xc,
                                    nlocal,
                                    drank,
                                    &pv,
                                    *psi,
                                    ucell,
                                    sf,
                                    solvent,
                                    *pw_rho,
                                    *pw_rhod,
                                    vloc,
                                    chg,
                                    kv,
                                    orb.cutoffs(),
                                    pelec->wg,
                                    gd,
                                    inp.dft_plus_u,
                                    gamma_only,
                                    out_mat_xc_on,
                                    out_app_flag,
                                    global_mat_dir,
                                    global_out_dir,
                                    inp.out_mat_xc[1],
                                    inp.ks_solver,
                                    cal_exx,
                                    exx_info,
                                    ofs_running
#ifdef __EXX
                                    ,
                                    hexxd_ptr,
                                    hexxc_ptr
#endif
        );
        if (inp.out_eband)
        {
            const double etot = pelec->f_en.etot;
            ModuleIO::write_eband_terms<TK, TR>(nspin,
                                                istep,
                                                out_app_flag,
                                                etot,
                                                my_rank,
                                                nlocal,
                                                &pv,
                                                *psi,
                                                ucell,
                                                sf,
                                                solvent,
                                                *pw_rho,
                                                *pw_rhod,
                                                vloc,
                                                chg,
                                                kv,
                                                pelec->wg,
                                                gd,
                                                orb.cutoffs(),
                                                orb,
                                                two_center_bundle,
                                                ofs_running);
        }
    }

    //------------------------------------------------------------------
    //! 9) Output expectation of angular momentum operator
    //------------------------------------------------------------------
    if (inp.out_mat_l[0])
    {
        // Mode-2 MAT/ subdirectory is created lazily at write time.
        ModuleBase::ensure_directory(global_mat_dir);
        ModuleIO::Angmom_op mylcalculator(inp.orbital_dir,
                                                          ucell,
                                                          orb.get_rcutmax_Phi(),
                                                          inp.test_deconstructor,
                                                          inp.test_grid,
                                                          inp.test_atom_input,
                                                          PARAM.globalv.search_pbc,
                                                          PARAM.inp.out_level,
                                                          PARAM.globalv.gamma_only_local,
                                                          &ofs_running,
                                                          my_rank);
        mylcalculator.calculate(inp.suffix, global_mat_dir, ucell, pv, inp.out_mat_l[1], my_rank, istep_in, out_app_flag);
    }

    //------------------------------------------------------------------
    //! 9b) Output momentum operator matrix p = -i nabla + i [V_nl, r]
    //------------------------------------------------------------------
    if (inp.out_mat_p[0])
    {
        ModuleBase::ensure_directory(global_mat_dir);
        const bool is_output_rank = (my_rank == 0);
        Momentum_op::calculate(istep,
                               ucell,
                               gd,
                               two_center_bundle,
                               pv,
                               orb,
                               global_mat_dir,
                               inp,
                               is_output_rank,
                               &ofs_running);
    }

    //------------------------------------------------------------------
    //! 10) Output Mulliken charge
    //------------------------------------------------------------------
    if (inp.out_mul)
    {
        ModuleIO::cal_mag(&pv,
                          p_hamilt,
                          kv,
                          dm, // mohan add 2025-11-04
                          two_center_bundle,
                          orb,
                          ucell,
                          gd,
                          istep,
                          out_app_flag,
                          true);
    }

    //------------------------------------------------------------------
    //! 11) Output atomic magnetization by using 'spin_constraint'
    //------------------------------------------------------------------
    if (inp.sc_mag_switch)
    {
        spinconstrain::SpinConstrain<TK>& sc = spinconstrain::SpinConstrain<TK>::getScInstance();
        sc.cal_mi_lcao(istep);
        spinconstrain::print_Mi(sc, ofs_running);
        spinconstrain::print_Mag_Force(sc, ofs_running);
    }

    //------------------------------------------------------------------
    //! 12) Output Berry phase
    //------------------------------------------------------------------
    if (inp.calculation == "nscf" && berryphase::berry_phase_flag && ModuleSymmetry::Symmetry::symm_flag != 1)
    {
        std::cout << FmtCore::format("\n * * * * * *\n << Start %s.\n", "Berry phase calculation");
        berryphase bp(&pv);
        bp.lcao_init(ucell, gd, kv, orb);
        // additional step before calling macroscopic_polarization
        bp.Macroscopic_polarization(ucell, pw_wfc->npwk_max, psi, pw_rho, pw_wfc, kv);
        std::cout << FmtCore::format(" >> Finish %s.\n * * * * * *\n", "Berry phase calculation");
    }

    //------------------------------------------------------------------
    //! 13) Wannier90 interface in LCAO basis
    // added by jingan in 2018.11.7
    //------------------------------------------------------------------
    if (inp.calculation == "nscf" && inp.towannier90)
    {
        std::cout << FmtCore::format("\n * * * * * *\n << Start %s.\n", "Wave function to Wannier90");
        if (inp.wannier_method == 1)
        {
            toW90_LCAO_IN_PW wan(inp.out_wannier_mmn,
                                       inp.out_wannier_amn,
                                       inp.out_wannier_unk,
                                       inp.out_wannier_eig,
                                       inp.out_wannier_wvfn_formatted,
                                       inp.nnkpfile,
                                       inp.wannier_spin,
                                       inp.nspin,
                                       PARAM.inp.nbands,
                                       PARAM.globalv.nqx,
                                       PARAM.globalv.dq,
                                       PARAM.globalv.npol);
            wan.set_tpiba_omega(ucell.tpiba, ucell.omega);
            wan.calculate(ucell, pelec->ekb, pw_wfc, pw_big, sf, kv, psi, &pv);
        }
        else if (inp.wannier_method == 2)
        {
            toW90_LCAO wan(inp.out_wannier_mmn,
                                 inp.out_wannier_amn,
                                 inp.out_wannier_unk,
                                 inp.out_wannier_eig,
                                 inp.out_wannier_wvfn_formatted,
                                 inp.nnkpfile,
                                 inp.wannier_spin,
                                 inp.nspin,
                                 PARAM.inp.nbands,
                                 PARAM.globalv.nqx,
                                 PARAM.globalv.dq,
                                 PARAM.globalv.npol,
                                 orb);

            wan.calculate(ucell, gd, pelec->ekb, kv, *psi, &pv);
            if (inp.out_wannier_spn)
            {
                wan.write_spn(*psi, *p_hamilt->getSR(), kv, global_out_dir, ofs_running);
            }
        }
        std::cout << FmtCore::format(" >> Finish %s.\n * * * * * *\n", "Wave function to Wannier90");
    }

    // 14) calculate the kinetic energy density tau
    // mohan add 2025-10-24
    //    if (inp.out_elf[0] > 0)
    //	{
    //		LCAO_domain::dm2tau(pelec->DM->get_dmr_vec(), inp.nspin, pelec->charge);
    //	}

#ifdef __EXX
    //------------------------------------------------------------------
    //! 15) Output Hexx matrix in LCAO basis
    // (see `out_chg` in docs/advanced/input_files/input-main.md)
    //------------------------------------------------------------------
    bool cal_exx = exx_info.info_global.cal_exx;
    bool real_number = exx_info.info_ri.real_number;

    if (inp.out_chg[0])
    {
        if (cal_exx && inp.calculation != "nscf") // Peize Lin add if 2022.11.14
        {
            const std::string file_name_exx = global_out_dir + "HexxR" + std::to_string(GlobalV::MY_RANK);
            if (real_number)
            {
                ModuleIO::write_Hexxs_csr(file_name_exx, ucell, exx_nao.exd->get_Hexxs());
            }
            else
            {
                ModuleIO::write_Hexxs_csr(file_name_exx, ucell, exx_nao.exc->get_Hexxs());
            }
        }
    }

    //------------------------------------------------------------------
    //! 16) Write RPA information in LCAO basis
    //------------------------------------------------------------------
    if (inp.rpa)
    {
        const int nlocal = pv.para_2d().nrglb();
        const ModuleRI::RpaLriRuntime rpa_runtime = {
            inp,
            global_out_dir,
            pv.para_2d().nrglb(),
            GlobalV::MY_RANK,
            GlobalV::NPROC,
            GlobalV::ofs_running};
        RPA_LRI<TK, double> rpa_lri_double(exx_info.info_ri, rpa_runtime);
        rpa_lri_double.postSCF(ucell, MPI_COMM_WORLD, *dm, pelec, kv, orb, pv, *psi);
        if (inp.rpa_out_vel)
            rpa_lri_double.out_velocity(ucell, gd, two_center_bundle, pv, *psi, pelec);
    }
#endif

    //------------------------------------------------------------------
    //! 17) Perform RDMFT calculations, added by jghan, 2024-10-17
    //------------------------------------------------------------------
    if (inp.rdmft == true)
    {
        ModuleBase::matrix occ_num(pelec->wg);
        for (int ik = 0; ik < occ_num.nr; ++ik)
        {
            for (int inb = 0; inb < occ_num.nc; ++inb)
            {
                occ_num(ik, inb) /= kv.wk[ik];
            }
        }
        rdmft_solver.update_elec(ucell, occ_num, *psi);

        //! initialize the gradients of Etotal with respect to occupation numbers and wfc,
        //! and set all elements to 0.
        //! dedocc = d E/d Occ_Num
        ModuleBase::matrix dedocc(pelec->wg.nr, pelec->wg.nc, true);

        //! dedwfc = d E/d wfc
        psi::Psi<TK> dedwfc(psi->get_nk(), psi->get_nbands(), psi->get_nbasis(), kv.ngk, true);
        dedwfc.zero_out();

        double etot_rdmft = rdmft_solver.run(dedocc, dedwfc);
    }

    //------------------------------------------------------------------
    //! 17) Output quasi orbitals
    //------------------------------------------------------------------
    if (inp.qo_switch)
    {
        toQO tqo(inp.qo_basis, inp.qo_strategy, inp.qo_thr, inp.qo_screening_coeff);
        tqo.initialize(global_out_dir,
                       inp.pseudo_dir,
                       inp.orbital_dir,
                       &ucell,
                       kv.kvec_d,
                       ofs_running,
                       GlobalV::MY_RANK,
                       GlobalV::NPROC);
        tqo.calculate();
    }

    //------------------------------------------------------------------
    //! 18) Calculate and output asynchronous overlap matrix for Hefei-NAMD
    //------------------------------------------------------------------
    if (inp.cal_syns[0] > 0 && (istep > 0 || inp.init_vel))
    {
        ModuleBase::TITLE("ModuleIO", "output_namd_async_overlap");
        ModuleBase::timer::start("ModuleIO", "output_namd_async_overlap");

        // Create a new Overlap instance specifically for SR_async calculation
        // This allows SR_async to be initialized with velocity-shifted dtau
        hamilt::Overlap<hamilt::OperatorLCAO<TK, TR>>* overlap_async =
            new hamilt::Overlap<hamilt::OperatorLCAO<TK, TR>>(
                nullptr,  // hsk_in: not needed for SR_async calculation
                kv.kvec_d,
                nullptr,  // hR_in: not needed for SR_async calculation
                nullptr,  // SR_in: not needed for SR_async calculation
                p_hamilt->basis(),
                p_hamilt->layout(),
                &ucell,
                orb.cutoffs(),
                &gd,
                two_center_bundle.overlap_orb.get());

        // Use precision from cal_syns[1] (default 8 if not specified)
        const int precision = inp.cal_syns[1];
        const Parallel_Orbitals* paraV = p_hamilt->getSR()->get_paraV();
        hamilt::HContainer<TR>* SR_async = overlap_async->calculate_SR_async(ucell, PARAM.mdp.md_dt, paraV);
        overlap_async->output_SR_async_csr(istep, SR_async, precision);

        // Clean up
        delete SR_async;
        delete overlap_async;

        ModuleBase::timer::end("ModuleIO", "output_namd_async_overlap");
    }

    ModuleBase::timer::end("ModuleIO", "ctrl_scf_lcao");
}

// For gamma only
template void ModuleIO::ctrl_scf_lcao<double, double>(
    UnitCell& ucell,
    const Input_para& inp,
    K_Vectors& kv,
    elecstate::ElecState* pelec,
    module_dm::DensityMatrix<double, double>* dm, // mohan add 2025-11-04
    Parallel_Orbitals& pv,
    Grid_Driver& gd,
    psi::Psi<double>* psi,
    hamilt::HamiltLCAO<double, double>* p_hamilt,
    Plus_U_Base& dftu, // mohan add 2025-11-07
    TwoCenterBundle& two_center_bundle,
    LCAO_Orbitals& orb,
    const ModulePW::PW_Basis_K* pw_wfc,         // for berryphase
    const ModulePW::PW_Basis* pw_rho,           // for berryphase
    const ModulePW::PW_Basis_Big* pw_big,       // for Wannier90
    Structure_Factor& sf,                 // for Wannier90
    const ModulePW::PW_Basis* pw_rhod,          // dense charge grid (for dH veff pots)
    const ModuleBase::matrix& vloc,             // local pseudopotential (for dH veff pots)
    surchem& solvent,                           // solvent model (for dH veff pots)
    rdmft::RDMFT<double, double>& rdmft_solver, // for RDMFT
    Setup_DeePKS<double>& deepks,
    Exx_NAO<double>& exx_nao,
    const Exx_Info& exx_info,
    const bool conv_esolver,
    const bool scf_nmax_flag,
    const bool last_ion_step,
    const int istep,
    std::ofstream& ofs_running);

// For multiple k-points
template void ModuleIO::ctrl_scf_lcao<std::complex<double>, double>(
    UnitCell& ucell,
    const Input_para& inp,
    K_Vectors& kv,
    elecstate::ElecState* pelec,
    module_dm::DensityMatrix<std::complex<double>, double>* dm, // mohan add 2025-11-04
    Parallel_Orbitals& pv,
    Grid_Driver& gd,
    psi::Psi<std::complex<double>>* psi,
    hamilt::HamiltLCAO<std::complex<double>, double>* p_hamilt,
    Plus_U_Base& dftu, // mohan add 2025-11-07
    TwoCenterBundle& two_center_bundle,
    LCAO_Orbitals& orb,
    const ModulePW::PW_Basis_K* pw_wfc,                       // for berryphase
    const ModulePW::PW_Basis* pw_rho,                         // for berryphase
    const ModulePW::PW_Basis_Big* pw_big,                     // for Wannier90
    Structure_Factor& sf,                               // for Wannier90
    const ModulePW::PW_Basis* pw_rhod,                        // dense charge grid (for dH veff pots)
    const ModuleBase::matrix& vloc,                           // local pseudopotential (for dH veff pots)
    surchem& solvent,                                         // solvent model (for dH veff pots)
    rdmft::RDMFT<std::complex<double>, double>& rdmft_solver, // for RDMFT
    Setup_DeePKS<std::complex<double>>& deepks,
    Exx_NAO<std::complex<double>>& exx_nao,
    const Exx_Info& exx_info,
    const bool conv_esolver,
    const bool scf_nmax_flag,
    const bool last_ion_step,
    const int istep,
    std::ofstream& ofs_running);

template void ModuleIO::ctrl_scf_lcao<std::complex<double>, std::complex<double>>(
    UnitCell& ucell,
    const Input_para& inp,
    K_Vectors& kv,
    elecstate::ElecState* pelec,
    module_dm::DensityMatrix<std::complex<double>, double>* dm, // mohan add 2025-11-04
    Parallel_Orbitals& pv,
    Grid_Driver& gd,
    psi::Psi<std::complex<double>>* psi,
    hamilt::HamiltLCAO<std::complex<double>, std::complex<double>>* p_hamilt,
    Plus_U_Base& dftu, // mohan add 2025-11-07
    TwoCenterBundle& two_center_bundle,
    LCAO_Orbitals& orb,
    const ModulePW::PW_Basis_K* pw_wfc,                                     // for berryphase
    const ModulePW::PW_Basis* pw_rho,                                       // for berryphase
    const ModulePW::PW_Basis_Big* pw_big,                                   // for Wannier90
    Structure_Factor& sf,                                             // for Wannier90
    const ModulePW::PW_Basis* pw_rhod,                                      // dense charge grid (for dH veff pots)
    const ModuleBase::matrix& vloc,                                         // local pseudopotential (for dH veff pots)
    surchem& solvent,                                                       // solvent model (for dH veff pots)
    rdmft::RDMFT<std::complex<double>, std::complex<double>>& rdmft_solver, // for RDMFT
    Setup_DeePKS<std::complex<double>>& deepks,
    Exx_NAO<std::complex<double>>& exx_nao,
    const Exx_Info& exx_info,
    const bool conv_esolver,
    const bool scf_nmax_flag,
    const bool last_ion_step,
    const int istep,
    std::ofstream& ofs_running);
