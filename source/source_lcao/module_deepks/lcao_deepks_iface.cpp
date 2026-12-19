#ifdef __MLALGO
#include "lcao_deepks_iface.h"
#include "deepks_pair.h"
#include "source_base/omp_thread_guard.h"
#include "source_base/parallel_common.h"
#include "source_hamilt/module_hcontainer/hcontainer_funcs.h"
#include "source_io/module_hs/hsr_writer.h"

#include "lcao_deepks_io.h" // mohan add 2024-07-22
#include "source_base/fs_compat.h"
#include "source_base/global_variable.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_estate/cal_dm.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_hamilt/module_hcontainer/hcontainer.h"
#include "source_io/module_parameter/parameter.h"
#include "source_lcao/module_deepks/deepks_check.h"
#include "source_lcao/module_deepks/deepks_descriptor.h"
#include "source_lcao/module_deepks/deepks_fpre.h"
#include "source_lcao/module_deepks/deepks_orbital.h"
#include "source_lcao/module_deepks/deepks_orbpre.h"
#include "source_lcao/module_deepks/deepks_pdm.h"
#include "source_lcao/module_deepks/deepks_spre.h"
#include "source_lcao/module_deepks/deepks_vdpre.h"
#include "source_lcao/module_deepks/deepks_vdrpre.h"

template <typename TK, typename TR>
LCAO_Deepks_Interface<TK, TR>::LCAO_Deepks_Interface(LCAO_Deepks<TK> *ld_in) : ld(ld_in)
{
}

using LCAO_deepks_io::get_filename;

template <typename TK, typename TR>
void LCAO_Deepks_Interface<TK, TR>::out_deepks_labels(
    const double &etot,
    const int &nks,
    const int &nat,
    const int &nlocal,
    const ModuleBase::matrix &ekb,
    const std::vector<ModuleBase::Vector3<double>> &kvec_d,
    const std::vector<int> &isk,
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Grid_Driver &GridD,
    const Parallel_Orbitals *ParaV,
    const psi::Psi<TK> &psi,
    const module_dm::DensityMatrix<TK, double> *dm,
    hamilt::HamiltLCAO<TK, TR> *p_ham,
    const int &iter,
    const int istep,
    const int exx_outer_step,
    const bool &conv_esolver,
    const int rank,
    std::ostream &ofs_running)
{
    ModuleBase::TITLE("LCAO_Deepks_Interface", "out_deepks_labels");
    ModuleBase::timer::start("LCAO_Deepks_Interface", "out_deepks_labels");
    const std::string &label_dir =
        iter == -1 ? PARAM.globalv.global_out_dir : PARAM.globalv.global_deepks_label_elec_dir;
    const bool unfinished = iter == -1 && !conv_esolver;
    const ModuleBase::OmpThreadGuard thread_guard;

    const bool is_after_scf = (iter == -1); // called in after_scf, not in electronic steps
    if (!is_after_scf && conv_esolver)
    {
        ModuleBase::timer::end("LCAO_Deepks_Interface", "out_deepks_labels");
        return;
    }

    const Input_para &inp = PARAM.inp;

    // Note: out_deepks_labels does not support equivariant version now!

    // define TH for different types
    using TH = std::conditional_t<std::is_same<TK, double>::value, ModuleBase::matrix, ModuleBase::ComplexMatrix>;

    // These variables are frequently used in the following code
    const std::vector<hamilt::HContainer<double>*> phialpha = ld->phialpha;

    const DeePKS_Param& deepks_param = ld->deepks_param;

    std::vector<torch::Tensor> pdm = ld->pdm;
    bool init_pdm = ld->init_pdm;
    double E_delta = ld->E_delta;
    double e_delta_band = ld->e_delta_band;
    hamilt::HContainer<double>* dmr = ld->dm_r;
    // Used for deepks_bandgap == 1 and deepks_v_delta > 0
    std::vector<std::vector<TK>>* h_delta = &ld->V_delta;

    const int nspin = inp.nspin;
    const int nk = nks / nspin;
    const bool deepks_spin2 = (nspin == 2 && !inp.deepks_equiv);

    const int label_type = inp.deepks_out_labels;
    const bool output_labels = label_type > 0;
    const bool output_base = output_labels && label_type == 1 && is_after_scf && !inp.deepks_grad;
    const bool periodic_output = inp.deepks_out_freq_elec > 0 || (exx_outer_step >= 0 && inp.deepks_out_freq_exx > 0);
    const bool output_precalc =
        output_labels && label_type == 1 && (inp.deepks_grad || inp.deepks_scf || periodic_output || !conv_esolver);
    if (!output_labels && !inp.deepks_scf)
    {
        ModuleBase::timer::end("LCAO_Deepks_Interface", "out_deepks_labels");
        return;
    }

    //================================================================================
    // 1. Update real-space density matrix (DMR) for deepks, projected density matrix (PDM)
    //    and descriptor. Output descriptor if needed.
    //================================================================================

    // Update DMR in any case of deepks_out_labels/deepks_scf
    DeePKS_domain::update_dmr(kvec_d, dm->get_dmk_vec(), ucell, orb, *ParaV, GridD, dmr);

    // Note : update PDM and all other quantities with the current dm
    // DeePKS PDM and descriptor
    if (output_precalc || inp.deepks_scf)
    {
        // this part is for integrated test of deepks
        // so it is printed no matter even if deepks_out_labels is not used
        DeePKS_domain::cal_pdm<TK>(init_pdm, deepks_param, kvec_d, dmr, phialpha, ucell, orb, GridD, *ParaV, pdm);

        std::vector<torch::Tensor> descriptor;
        DeePKS_domain::cal_descriptor(nat, deepks_param, pdm, descriptor); // final descriptor
        if (inp.deepks_out_unittest && rank == 0)
        {
            DeePKS_domain::check_pdm(deepks_param, pdm);
            DeePKS_domain::check_descriptor(deepks_param, ucell, PARAM.globalv.global_out_dir, descriptor, rank);
        }

        // nspin=2 (traditional): also build the magnetization-channel descriptor,
        // reused for the dm_eig label and the 2-channel model below.
        std::vector<torch::Tensor> descriptor_mag;
        if (deepks_spin2)
        {
            DeePKS_domain::update_dmr(kvec_d, dm->get_dmk_vec(), ucell, orb, *ParaV, GridD, ld->dm_r_mag, 2, true);
            bool init_pdm_mag = false;
            DeePKS_domain::cal_pdm<
                TK>(init_pdm_mag, deepks_param, kvec_d, ld->dm_r_mag, phialpha, ucell, orb, GridD, *ParaV, ld->pdm_mag);
            DeePKS_domain::cal_descriptor(nat, deepks_param, ld->pdm_mag, descriptor_mag);
        }

        const std::string file_d = get_filename("dm_eig", label_dir, label_type, iter, unfinished, exx_outer_step);
        LCAO_deepks_io::save_npy_d(
            nat, inp.deepks_equiv, deepks_param, file_d, rank, ofs_running, descriptor,
            descriptor_mag); // libnpy needed

        if (inp.deepks_scf)
        {
            // update E_delta and gedm
            // new gedm is also useful in cal_f_delta, so it should be ld->gedm
            if (inp.deepks_equiv)
            {
                DeePKS_domain::cal_edelta_gedm_equiv(
                    nat, deepks_param, descriptor, ld->model_deepks, ld->gedm, E_delta, rank);
            }
            else // traditional version
            {
                if (deepks_spin2)
                {
                    DeePKS_domain::cal_edelta_gedm(
                        nat, deepks_param, ld->model_deepks, E_delta, descriptor, pdm, ld->gedm, {}, {}, descriptor_mag,
                        ld->pdm_mag, ld->gedm_mag);
                }
                else
                {
                    DeePKS_domain::cal_edelta_gedm(
                        nat, deepks_param, ld->model_deepks, E_delta, descriptor, pdm, ld->gedm, {}, {});
                }
            }
        }
    }

    // calculating deepks correction and save the results
    if (output_labels)
    {
        // Training intermediates are unnecessary for direct reference labels.
        std::vector<torch::Tensor> gevdm;
        std::vector<torch::Tensor> gevdm_mag;
        if (output_precalc)
        {
            DeePKS_domain::cal_gevdm(nat, deepks_param, pdm, gevdm);
            if (deepks_spin2)
            {
                DeePKS_domain::cal_gevdm(nat, deepks_param, ld->pdm_mag, gevdm_mag);
            }
        }

        //================================================================================
        // 2. Energy
        //================================================================================

        // etot
        const std::string energy_name = inp.deepks_grad ? "energy" : "etot";
        const std::string file_etot =
            get_filename(energy_name, label_dir, label_type, iter, unfinished, exx_outer_step);
        LCAO_deepks_io::save_npy_e(etot, file_etot, rank, ofs_running);

        // ebase
        if (output_base)
        {
            const std::string file_ebase =
                get_filename("ebase", label_dir, label_type, iter, unfinished, exx_outer_step);
            const double e_base = inp.deepks_scf ? etot - E_delta : etot;
            LCAO_deepks_io::save_npy_e(e_base, file_ebase, rank, ofs_running);
        }

        //================================================================================
        // 3. Force and Stress
        //================================================================================

        if (is_after_scf && conv_esolver)
        {
            // Force Part
            if (inp.cal_force)
            {
                // these items are not related to model, so can output without deepks_scf
                if (output_precalc        // don't need these when deepks_out_labels == 2
                    && !inp.deepks_equiv) // training with force label not supported by equivariant version now
                {
                    torch::Tensor gdmx;
                    torch::Tensor gvx = DeePKS_domain::cal_force_precalc<TK>(
                        nks, ucell, orb, *ParaV, GridD, kvec_d, deepks_param, phialpha, dmr, gevdm, gdmx, rank);
                    if (deepks_spin2)
                    {
                        torch::Tensor gdmx_mag;
                        torch::Tensor gvx_mag = DeePKS_domain::cal_force_precalc<TK>(
                            nks, ucell, orb, *ParaV, GridD, kvec_d, deepks_param, phialpha, ld->dm_r_mag, gevdm_mag,
                            gdmx_mag, rank);
                        if (rank == 0)
                        {
                            gvx = torch::stack({gvx, gvx_mag}, gvx.dim() - 1);
                        }
                    }
                    const std::string file_gradvx =
                        get_filename("gradvx", label_dir, label_type, iter, unfinished, exx_outer_step);
                    LCAO_deepks_io::save_tensor2npy<double>(file_gradvx, gvx, rank, ofs_running);
                    if (inp.deepks_grad)
                    {
                        torch::Tensor gvx_square;
                        DeePKS_domain::cal_gvx_square(gvx, gvx_square);
                        const std::string square_file =
                            get_filename("gradvx_square", label_dir, label_type, iter, unfinished, exx_outer_step);
                        LCAO_deepks_io::save_tensor2npy<double>(square_file, gvx_square, rank, ofs_running);
                    }

                    if (inp.deepks_out_unittest)
                    {
                        DeePKS_domain::check_tensor<double>(gdmx, "gdmx.dat", rank);
                        DeePKS_domain::check_tensor<double>(gvx, "gvx.dat", rank);
                    }
                }
            }

            // Stress Part
            if (inp.cal_stress)
            {
                // these items are not related to model, so can output without deepks_scf
                if (output_precalc        // don't need these when deepks_out_labels == 2
                    && !inp.deepks_equiv) // training with stress label not supported by equivariant version now
                {
                    torch::Tensor gdmepsl;
                    torch::Tensor gvepsl = DeePKS_domain::cal_stress_precalc<TK>(
                        nks, ucell, orb, *ParaV, GridD, kvec_d, deepks_param, phialpha, dmr, gevdm, gdmepsl, rank);
                    if (deepks_spin2)
                    {
                        torch::Tensor gdmepsl_mag;
                        torch::Tensor gvepsl_mag = DeePKS_domain::cal_stress_precalc<TK>(
                            nks, ucell, orb, *ParaV, GridD, kvec_d, deepks_param, phialpha, ld->dm_r_mag, gevdm_mag,
                            gdmepsl_mag, rank);
                        if (rank == 0)
                        {
                            gvepsl = torch::stack({gvepsl, gvepsl_mag}, gvepsl.dim() - 1);
                        }
                    }
                    const std::string file_gvepsl =
                        get_filename("gvepsl", label_dir, label_type, iter, unfinished, exx_outer_step);
                    LCAO_deepks_io::save_tensor2npy<double>(file_gvepsl, gvepsl, rank, ofs_running);
                    if (inp.deepks_grad)
                    {
                        torch::Tensor gvepsl_square;
                        DeePKS_domain::cal_gvepsl_square(gvepsl, gvepsl_square);
                        const std::string square_file =
                            get_filename("gvepsl_square", label_dir, label_type, iter, unfinished, exx_outer_step);
                        LCAO_deepks_io::save_tensor2npy<double>(square_file, gvepsl_square, rank, ofs_running);
                    }

                    if (inp.deepks_out_unittest)
                    {
                        DeePKS_domain::check_tensor<double>(gdmepsl, "gdmepsl.dat", rank);
                        DeePKS_domain::check_tensor<double>(gvepsl, "gvepsl.dat", rank);
                    }
                }
            }
        }

        //================================================================================
        // 4. Bandgap
        //================================================================================

        if (inp.deepks_bandgap > 0)
        {
            // Get the number of the occupied bands
            // Notice that the index of band starts from 0, so actually (nocc - 1) is the index of HOMO state
            int nocc = (inp.nelec + 1) / 2;
            if (inp.deepks_bandgap == 3)
            {
                int natom_H = 0;
                for (int it = 0; it < ucell.ntype; it++)
                {
                    if (ucell.atoms[it].label == "H")
                    {
                        natom_H = ucell.atoms[it].na;
                        break;
                    }
                }
                nocc = (inp.nelec - natom_H) / 2;
            }

            // Get the number of bandgap to be recorded
            int range = 1;                     // normally use only one gap
            if (inp.deepks_bandgap == 2)       // for bandgap label 2, use multi bandgap
            {
                range = inp.deepks_band_range[1] - inp.deepks_band_range[0] + 1;
                // For cases where HOMO(nocc - 1) is included in the range
                if ((inp.deepks_band_range[0] <= -1) && (inp.deepks_band_range[1] >= -1))
                {
                    range -= 1;
                }
            }

            // Calculate the bandgap for each k point
            ModuleBase::matrix o_tot(nks, range);
            if (nocc + inp.deepks_band_range[0] < 0 || nocc + inp.deepks_band_range[1] >= ekb.nc)
            {
                ModuleBase::WARNING_QUIT(
                    "out_deepks_labels",
                    "DeePKS band index out of range! Please check if `deepks_band_range` is reasonable!");
            }
            for (int iks = 0; iks < nks; ++iks)
            {
                int ib = 0;
                if (inp.deepks_bandgap == 1 || inp.deepks_bandgap == 3)
                {
                    o_tot(iks, ib) =
                        ekb(iks, nocc + inp.deepks_band_range[1]) - ekb(iks, nocc + inp.deepks_band_range[0]);
                }
                else if (inp.deepks_bandgap == 2)
                {
                    for (int ir = inp.deepks_band_range[0]; ir <= inp.deepks_band_range[1]; ++ir)
                    {
                        if (ir != -1)
                        {
                            o_tot(iks, ib) = ekb(iks, nocc + ir) - ekb(iks, nocc - 1);
                            ib++;
                        }
                    }
                    if (ib != range)
                    {
                        const std::string message = "DeePKS bandgap label count mismatch: expected " +
                                                    std::to_string(range) + ", got " + std::to_string(ib);
                        ModuleBase::WARNING_QUIT("out_deepks_labels", message);
                    }
                }
            }

            const std::string file_otot = get_filename("otot", label_dir, label_type, iter, unfinished, exx_outer_step);
            LCAO_deepks_io::save_matrix2npy(file_otot, o_tot, rank, ofs_running); // Unit: Hartree

            // don't need these when deepks_out_labels == 2
            if (output_precalc)
            {
                std::vector<ModuleBase::matrix> wg_hl_range(range);
                for (int ir = 0; ir < range; ++ir)
                {
                    wg_hl_range[ir].create(nks, inp.nbands);
                    wg_hl_range[ir].zero_out();
                }

                // Calculate O_delta
                for (int iks = 0; iks < nks; ++iks)
                {
                    int ib = 0;
                    if (inp.deepks_bandgap == 1 || inp.deepks_bandgap == 3)
                    {
                        wg_hl_range[ib](iks, nocc + inp.deepks_band_range[0]) = -1.0;
                        wg_hl_range[ib](iks, nocc + inp.deepks_band_range[1]) = 1.0;
                    }
                    else if (inp.deepks_bandgap == 2)
                    {
                        for (int ir = inp.deepks_band_range[0]; ir <= inp.deepks_band_range[1]; ++ir)
                        {
                            if (ir != -1)
                            {
                                wg_hl_range[ib](iks, nocc - 1) = -1.0;
                                wg_hl_range[ib](iks, nocc + ir) = 1.0;
                                ib++;
                            }
                        }
                    }
                }

                ModuleBase::matrix o_delta(nks, range);
                torch::Tensor orbital_precalc;
                torch::Tensor orbital_precalc_mag;
                for (int ir = 0; ir < range; ++ir)
                {
                    std::vector<TH> dm_bandgap(nks);
                    elecstate::cal_dm(ParaV, wg_hl_range[ir], psi, dm_bandgap);

                    torch::Tensor orbital_precalc_temp;
                    ModuleBase::matrix o_delta_temp(nks, 1);
                    DeePKS_domain::cal_orbital_precalc<TK, TH>(dm_bandgap,
                                                               nat,
                                                               nks,
                                                               deepks_param,
                                                               kvec_d,
                                                               phialpha,
                                                               gevdm,
                                                               ucell,
                                                               orb,
                                                               *ParaV,
                                                               GridD,
                                                               orbital_precalc_temp);
                    if (ir == 0)
                    {
                        orbital_precalc = orbital_precalc_temp;
                    }
                    else
                    {
                        orbital_precalc = torch::cat({orbital_precalc, orbital_precalc_temp}, 0);
                    }

                    if (deepks_spin2)
                    {
                        torch::Tensor orbital_precalc_mag_temp;
                        DeePKS_domain::cal_orbital_precalc<TK, TH>(dm_bandgap,
                                                                   nat,
                                                                   nks,
                                                                   deepks_param,
                                                                   kvec_d,
                                                                   phialpha,
                                                                   gevdm_mag,
                                                                   ucell,
                                                                   orb,
                                                                   *ParaV,
                                                                   GridD,
                                                                   orbital_precalc_mag_temp);
                        if (ir == 0)
                        {
                            orbital_precalc_mag = orbital_precalc_mag_temp;
                        }
                        else
                        {
                            orbital_precalc_mag = torch::cat({orbital_precalc_mag, orbital_precalc_mag_temp}, 0);
                        }
                    }

                    if (inp.deepks_scf)
                    {
                        DeePKS_domain::cal_o_delta<TK, TH>(dm_bandgap, *h_delta, o_delta_temp, *ParaV, nks, nspin);
                        for (int iks = 0; iks < nks; ++iks)
                        {
                            o_delta(iks, ir) = o_delta_temp(iks, 0);
                        }
                    }
                }
                // save obase and orbital_precalc
                if (deepks_spin2)
                {
                    if (rank == 0)
                    {
                        orbital_precalc
                            = torch::stack({orbital_precalc, orbital_precalc_mag}, orbital_precalc.dim() - 1);
                    }
                }
                const std::string file_orbpre =
                    get_filename("orbpre", label_dir, label_type, iter, unfinished, exx_outer_step);
                LCAO_deepks_io::save_tensor2npy<double>(file_orbpre, orbital_precalc, rank, ofs_running);

                const std::string file_obase =
                    get_filename("obase", label_dir, label_type, iter, unfinished, exx_outer_step);
                const ModuleBase::matrix o_base = inp.deepks_scf ? o_tot - o_delta : o_tot;
                LCAO_deepks_io::save_matrix2npy(file_obase, o_base, rank, ofs_running); // Unit: Hartree
            } // end out_precalc
        }     // end deepks_bandgap > 0

        //================================================================================
        // 5. HR
        //================================================================================
        {
            // H(R) matrix part
            if (!inp.deepks_grad && inp.deepks_v_delta < 0)
            {
                // set the output
                const double sparse_threshold = 1e-10;
                const int precision = 8;
                const int spin_count = nspin == 2 ? 2 : 1;
                const int ik = psi.get_current_k();
                const int spin_index = nspin == 2 ? isk[ik] : 0;
                const std::string hr_type = label_type == 1 ? "hrtot" : "hamiltonian_r";
                const std::string file_hrtot =
                    get_filename(hr_type, label_dir, label_type, iter, unfinished, exx_outer_step) + ".csr";
                const std::vector<hamilt::HContainer<TR>*> hR_spin = p_ham->getHR_vector();
                hamilt::HContainer<TR>* hR_tot = hR_spin[spin_index];

                const int nbasis = hR_tot->get_nbasis();
#ifdef __MPI
                Parallel_Orbitals serialV;
                serialV.para_2d().set_serial(nbasis, nbasis);
                serialV.set_atomic_trace(ucell.get_iat2iwt(), ucell.nat, nbasis);
                hamilt::HContainer<TR> hR_serial(&serialV);
                hamilt::gatherParallels(*hR_tot, &hR_serial, 0);
#else
                hamilt::HContainer<TR> hR_serial(*hR_tot);
                const TR unit_factor = 1.0;
                hR_serial.add_value_intersection(*hR_tot, unit_factor);
#endif
                if (rank == 0)
                {
                    const std::string representation = "DeePKS label; energy unit: Hartree";
                    const bool written = ModuleIO::write_hcontainer_csr(
                        file_hrtot, &ucell, precision, &hR_serial, istep, false, spin_index, spin_count, "H",
                        representation, 0.0, false, true, LCAO_deepks_io::Ry2Hartree, sparse_threshold);
                    if (!written)
                    {
                        const std::string message = "Failed to write " + file_hrtot;
                        ModuleBase::WARNING_QUIT("LCAO_Deepks_Interface::out_deepks_labels", message);
                    }
                }

                if (output_precalc)
                {
                    if (inp.deepks_scf)
                    {
                        const std::string file_vdeltar =
                            get_filename("hrdelta", label_dir, label_type, iter, unfinished, exx_outer_step) + ".csr";
                        hamilt::HContainer<TR>* h_deltaR = p_ham->get_V_delta_R();

#ifdef __MPI
                        hamilt::HContainer<TR> h_deltaR_serial(&serialV);
                        hamilt::gatherParallels(*h_deltaR, &h_deltaR_serial, 0);
#else
                        hamilt::HContainer<TR> h_deltaR_serial(*h_deltaR);
                        const TR unit_factor = 1.0;
                        h_deltaR_serial.add_value_intersection(*h_deltaR, unit_factor);
#endif
                        if (rank == 0)
                        {
                            const std::string representation = "DeePKS label; energy unit: Hartree";
                            const bool written = ModuleIO::write_hcontainer_csr(
                                file_vdeltar, &ucell, precision, &h_deltaR_serial, istep, false, spin_index, spin_count, "H_delta",
                                representation, 0.0, false, true, LCAO_deepks_io::Ry2Hartree, sparse_threshold);
                            if (!written)
                            {
                                const std::string message = "Failed to write " + file_vdeltar;
                                ModuleBase::WARNING_QUIT("LCAO_Deepks_Interface::out_deepks_labels", message);
                            }
                            const TR subtract_factor = -1.0;
                            hR_serial.add_value_union(h_deltaR_serial, subtract_factor);
                        }
                    }

                    if (rank == 0)
                    {
                        const std::string file_hrbase =
                            get_filename("hrbase", label_dir, label_type, iter, unfinished, exx_outer_step) + ".csr";
                        const std::string representation = "DeePKS label; energy unit: Hartree";
                        const bool written = ModuleIO::write_hcontainer_csr(
                            file_hrbase, &ucell, precision, &hR_serial, istep, false, spin_index, spin_count, "H",
                            representation, 0.0, false, true, LCAO_deepks_io::Ry2Hartree, sparse_threshold);
                        if (!written)
                        {
                            const std::string message = "Failed to write " + file_hrbase;
                            ModuleBase::WARNING_QUIT("LCAO_Deepks_Interface::out_deepks_labels", message);
                        }
                        ofs_running << "Write file: " << ModuleBase::absolute_path_for_log(file_hrbase) << '\n';
                    }

                    {
                        if (inp.deepks_v_delta == -1)
                        {
                            const int R_size = inp.deepks_scf ? DeePKS_domain::get_R_size(*p_ham->get_V_delta_R())
                                                              : 2 * DeePKS_domain::get_R_size(*phialpha[0]);
                            torch::Tensor vdr_precalc;
                            DeePKS_domain::cal_vdr_precalc(nlocal,
                                                           nat,
                                                           nks,
                                                           R_size,
                                                           deepks_param,
                                                           kvec_d,
                                                           phialpha,
                                                           gevdm,
                                                           ucell,
                                                           orb,
                                                           *ParaV,
                                                           GridD,
                                                           vdr_precalc);
                            if (deepks_spin2)
                            {
                                torch::Tensor vdr_precalc_mag;
                                DeePKS_domain::cal_vdr_precalc(nlocal,
                                                               nat,
                                                               nks,
                                                               R_size,
                                                               deepks_param,
                                                               kvec_d,
                                                               phialpha,
                                                               gevdm_mag,
                                                               ucell,
                                                               orb,
                                                               *ParaV,
                                                               GridD,
                                                               vdr_precalc_mag);
                                if (rank == 0)
                                {
                                    vdr_precalc = torch::stack({vdr_precalc, vdr_precalc_mag}, vdr_precalc.dim() - 1);
                                }
                            }
                            const std::string file_vdrpre =
                                get_filename("vdrpre", label_dir, label_type, iter, unfinished, exx_outer_step);
                            LCAO_deepks_io::save_tensor2npy<double>(file_vdrpre, vdr_precalc, rank, ofs_running);
                        }
                        else if (inp.deepks_v_delta == -2)
                        {
                            torch::Tensor gevdm_out;
                            DeePKS_domain::prepare_gevdm(nat, deepks_param, orb, gevdm, gevdm_out);
                            if (deepks_spin2)
                            {
                                torch::Tensor gevdm_out_mag;
                                DeePKS_domain::prepare_gevdm(nat, deepks_param, orb, gevdm_mag, gevdm_out_mag);
                                if (rank == 0)
                                {
                                    gevdm_out = torch::stack({gevdm_out, gevdm_out_mag}, gevdm_out.dim() - 1);
                                }
                            }
                            const std::string file_gevdm =
                                get_filename("gevdm", label_dir, label_type, iter, unfinished, exx_outer_step);
                            LCAO_deepks_io::save_tensor2npy<double>(file_gevdm, gevdm_out, rank, ofs_running);

                            const int R_size = inp.deepks_scf ? DeePKS_domain::get_R_size(*p_ham->get_V_delta_R())
                                                              : 2 * DeePKS_domain::get_R_size(*phialpha[0]);
                            torch::Tensor overlap_out;
                            torch::Tensor iRmat;
                            DeePKS_domain::prepare_phialpha_iRmat(
                                nlocal, R_size, deepks_param, phialpha, ucell, orb, *ParaV, GridD, overlap_out, iRmat);
                            const std::string file_overlap =
                                get_filename("phialpha_r", label_dir, label_type, iter, unfinished, exx_outer_step);
                            LCAO_deepks_io::save_tensor2npy<double>(file_overlap, overlap_out, rank, ofs_running);
                            const std::string file_iRmat =
                                get_filename("iRmat", label_dir, label_type, iter, unfinished, exx_outer_step);
                            LCAO_deepks_io::save_tensor2npy<int>(file_iRmat, iRmat, rank, ofs_running);
                        }
                    }
                }
            }
        }

        //================================================================================
        // 6. deepks_grad: descriptor-gradient label intermediates
        //================================================================================
        if (inp.deepks_grad && inp.deepks_v_delta < 0)
        {
            {
                torch::Tensor dot_phialpha_hamilt; // Energy part of unit is Hartree here
                DeePKS_domain::cal_phialpha_hamilt_proj<TR>(
                    nlocal, nat, deepks_param, phialpha, *p_ham->getHR(), ucell, orb, *ParaV, GridD,
                    dot_phialpha_hamilt);

                const std::string file_dot_phialpha_hamilt =
                    get_filename("dot_phialpha_hamilt", label_dir, label_type, iter, unfinished, exx_outer_step);
                LCAO_deepks_io::save_tensor2npy<TR>(file_dot_phialpha_hamilt, dot_phialpha_hamilt, rank, ofs_running);

                if (gevdm.empty())
                {
                    DeePKS_domain::cal_gevdm(nat, deepks_param, pdm, gevdm);
                }
                // B^T B square matrix: (nat*des_per_atom, nat*des_per_atom)
                // R_size: conservatively 2x the phialpha R extent to cover
                // all dR2-dR1 differences produced by iterate_ad2.
                const int btb_R_size = 2 * DeePKS_domain::get_R_size(*phialpha[0]);
                torch::Tensor vdrpre_square;
                DeePKS_domain::cal_vdrpre_square(
                    nlocal, nat, btb_R_size, deepks_param, phialpha, gevdm, ucell, orb, *ParaV, GridD, vdrpre_square);
                const std::string file_vdrpre_square =
                    get_filename("vdrpre_square", label_dir, label_type, iter, unfinished, exx_outer_step);
                LCAO_deepks_io::save_tensor2npy<double>(file_vdrpre_square, vdrpre_square, rank, ofs_running);

                {
                    torch::Tensor gevdm_out;
                    DeePKS_domain::prepare_gevdm(nat, deepks_param, orb, gevdm, gevdm_out);
                    const std::string file_gevdm =
                        get_filename("gevdm", label_dir, label_type, iter, unfinished, exx_outer_step);
                    LCAO_deepks_io::save_tensor2npy<double>(file_gevdm, gevdm_out, rank, ofs_running);
                }
            }
        }

        //================================================================================
        // 7. Hk
        //================================================================================

        if (!inp.deepks_grad && inp.deepks_v_delta > 0)
        {
            std::vector<TH> h_tot(nks);
            DeePKS_domain::get_h_tot<TK, TH, TR>(*ParaV, p_ham, h_tot, nlocal, nks, 'H');

            const std::string file_htot = get_filename("htot", label_dir, label_type, iter, unfinished, exx_outer_step);
            LCAO_deepks_io::save_npy_h<TK, TH>(h_tot, file_htot, nlocal, nks, rank, ofs_running);

            if (output_base)
            {
                const std::string file_hbase =
                    get_filename("hbase", label_dir, label_type, iter, unfinished, exx_outer_step);
                if (inp.deepks_scf)
                {
                    std::vector<TH> v_delta(nks);
                    std::vector<TH> h_base(nks);
                    for (int ik = 0; ik < nks; ik++)
                    {
                        v_delta[ik].create(nlocal, nlocal);
                        h_base[ik].create(nlocal, nlocal);
                    }
                    DeePKS_domain::collect_h_mat<TK, TH>(*ParaV, *h_delta, v_delta, nlocal, nks);

                    // save v_delta and h_base
                    for (int ik = 0; ik < nks; ik++)
                    {
                        h_base[ik] = h_tot[ik] - v_delta[ik];
                    }
                    LCAO_deepks_io::save_npy_h<TK, TH>(h_base, file_hbase, nlocal, nks, rank, ofs_running);

                    const std::string file_vdelta =
                        get_filename("vdelta", label_dir, label_type, iter, unfinished, exx_outer_step);
                    LCAO_deepks_io::save_npy_h<TK, TH>(v_delta, file_vdelta, nlocal, nks, rank, ofs_running);
                }
                else // deepks_scf == 0
                {
                    LCAO_deepks_io::save_npy_h<TK, TH>(h_tot, file_hbase, nlocal, nks, rank, ofs_running);
                }
            }

            if (output_precalc)
            {
                if (inp.deepks_v_delta == 1) // v_delta_precalc storage method 1
                {
                    torch::Tensor v_delta_precalc;
                    DeePKS_domain::cal_v_delta_precalc<TK>(nlocal,
                                                           nat,
                                                           nks,
                                                           deepks_param,
                                                           kvec_d,
                                                           phialpha,
                                                           gevdm,
                                                           ucell,
                                                           orb,
                                                           *ParaV,
                                                           GridD,
                                                           v_delta_precalc);
                    if (deepks_spin2)
                    {
                        torch::Tensor v_delta_precalc_mag;
                        DeePKS_domain::cal_v_delta_precalc<TK>(nlocal,
                                                               nat,
                                                               nks,
                                                               deepks_param,
                                                               kvec_d,
                                                               phialpha,
                                                               gevdm_mag,
                                                               ucell,
                                                               orb,
                                                               *ParaV,
                                                               GridD,
                                                               v_delta_precalc_mag);
                        if (rank == 0)
                        {
                            v_delta_precalc
                                = torch::stack({v_delta_precalc, v_delta_precalc_mag}, v_delta_precalc.dim() - 1);
                        }
                    }
                    const std::string file_vdpre =
                        get_filename("vdpre", label_dir, label_type, iter, unfinished, exx_outer_step);
                    LCAO_deepks_io::save_tensor2npy<TK>(file_vdpre, v_delta_precalc, rank, ofs_running);
                }
                else if (inp.deepks_v_delta == 2) // v_delta_precalc storage method 2
                {
                    torch::Tensor phialpha_out;
                    DeePKS_domain::prepare_phialpha<
                        TK>(nlocal, nat, nks, deepks_param, kvec_d, phialpha, ucell, orb, *ParaV, GridD, phialpha_out);
                    const std::string file_phialpha =
                        get_filename("phialpha", label_dir, label_type, iter, unfinished, exx_outer_step);
                    LCAO_deepks_io::save_tensor2npy<TK>(file_phialpha, phialpha_out, rank, ofs_running);

                    torch::Tensor gevdm_out;
                    DeePKS_domain::prepare_gevdm(nat, deepks_param, orb, gevdm, gevdm_out);
                    if (deepks_spin2)
                    {
                        torch::Tensor gevdm_out_mag;
                        DeePKS_domain::prepare_gevdm(nat, deepks_param, orb, gevdm_mag, gevdm_out_mag);
                        if (rank == 0)
                        {
                            gevdm_out = torch::stack({gevdm_out, gevdm_out_mag}, gevdm_out.dim() - 1);
                        }
                    }
                    const std::string file_gevdm =
                        get_filename("gevdm", label_dir, label_type, iter, unfinished, exx_outer_step);
                    LCAO_deepks_io::save_tensor2npy<double>(file_gevdm, gevdm_out, rank, ofs_running);
                }
            }
        } // end v_delta label

    } // end deepks_out_labels

    //================================================================================
    // 7. atom.npy, box.npy, overlap.npy
    //================================================================================

    if (output_labels && ((label_type == 2 && is_after_scf) || periodic_output || !conv_esolver))
    {
        if (inp.deepks_v_delta > 0)
        {
            // prepare for overlap.npy, very much like h_tot except for p_ham->getSk()
            std::vector<TH> s_tot(nks);
            DeePKS_domain::get_h_tot<TK, TH, TR>(*ParaV, p_ham, s_tot, nlocal, nks, 'S');
            const std::string file_stot =
                get_filename("overlap", label_dir, label_type, iter, unfinished, exx_outer_step);
            LCAO_deepks_io::save_npy_h<TK, TH>(
                s_tot, file_stot, nlocal, nks, rank, ofs_running,
                1.0); // don't need unit_scale for overlap
        }
    }

    if (is_after_scf && conv_esolver) // don't need to output in multiple electronic steps
    {
        if (output_labels && label_type == 2)
        {
            // output atom.npy and box.npy
            torch::Tensor atom_out;
            DeePKS_domain::prepare_atom(ucell, atom_out);
            const std::string file_atom = get_filename("atom", label_dir, label_type, iter, unfinished, exx_outer_step);
            LCAO_deepks_io::save_tensor2npy<double>(file_atom, atom_out, rank, ofs_running);

            torch::Tensor box_out;
            DeePKS_domain::prepare_box(ucell, box_out);
            const std::string file_box = get_filename("box", label_dir, label_type, iter, unfinished, exx_outer_step);
            LCAO_deepks_io::save_tensor2npy<double>(file_box, box_out, rank, ofs_running);
        }

        //================================================================================
        // 8. print, unittest
        //================================================================================
        /// print out deepks information to the screen
        if (inp.deepks_scf)
        {
            DeePKS_domain::cal_e_delta_band(dm->get_dmk_vec(), *h_delta, nks, nspin, ParaV, e_delta_band);
            if (rank == 0)
            {
                ofs_running << " DeePKS Energy Correction" << std::endl;
                ofs_running << " -----------------------------------------------" << std::endl;
                ofs_running << "  E_delta_band = " << std::setprecision(8) << e_delta_band << " Ry"
                            << " = " << std::setprecision(8) << e_delta_band * ModuleBase::Ry_to_eV << " eV"
                            << std::endl;
                ofs_running << "  E_delta_NN = " << std::setprecision(8) << E_delta << " Ry"
                            << " = " << std::setprecision(8) << E_delta * ModuleBase::Ry_to_eV << " eV" << std::endl;
                ofs_running << " -----------------------------------------------" << std::endl;
            }
            if (inp.deepks_out_unittest)
            {
                LCAO_deepks_io::print_dm(nks,
                                          PARAM.globalv.nlocal,
                                          ParaV->para_2d().nrloc(),
                                          dm->get_dmk_vec());

                DeePKS_domain::check_gedm(deepks_param, ld->gedm);

                std::ofstream ofs("E_delta_bands.dat");
                ofs << std::setprecision(10) << e_delta_band;

                std::ofstream ofs1("E_delta.dat");
                ofs1 << std::setprecision(10) << E_delta;
            }
        }
    }
    ModuleBase::timer::end("LCAO_Deepks_Interface", "out_deepks_labels");
}

template <typename TK, typename TR>
void LCAO_Deepks_Interface<TK, TR>::out_deepks_pair_labels(
    const UnitCell &ucell,
    const LCAO_Orbitals &orb,
    const Parallel_Orbitals &pv,
    const Grid_Driver &grid,
    const K_Vectors &kv,
    const Input_para &inp,
    const DeePKS_domain::PairLabelStep &step,
    const int rank,
    std::ostream &ofs_running)
{
    const ModuleBase::OmpThreadGuard thread_guard;
    if (!step.after_scf && step.converged)
    {
        return;
    }
    const module_dm::DensityMatrix<TK, double> &dm = *ld->pair_dm.dm;
    const hamilt::HContainer<double> &base_hr = *ld->pair_hr[0];
    const hamilt::HContainer<double> &target_hr = *ld->pair_hr[1];
    const int nlocal = pv.para_2d().nrglb();
    torch::Tensor dot_base;
    torch::Tensor dot_target;
    hamilt::HContainer<double> correction(&pv);
    if (inp.deepks_grad)
    {
        DeePKS_domain::cal_phialpha_hamilt_proj<double>(
            nlocal, ucell.nat, ld->deepks_param, ld->phialpha, base_hr, ucell, orb, pv, grid, dot_base);
        DeePKS_domain::cal_phialpha_hamilt_proj<double>(
            nlocal, ucell.nat, ld->deepks_param, ld->phialpha, target_hr, ucell, orb, pv, grid, dot_target);
    }
    if (!inp.deepks_grad && inp.deepks_v_delta != 0)
    {
        if (std::is_same<TK, double>::value)
        {
            correction.fix_gamma();
        }
        correction.add_value_union(target_hr, 1.0);
        correction.add_value_union(base_hr, -1.0);
    }
    DeePKS_domain::PairLabelSample state = DeePKS_domain::build_pair_label_sample<TK, double>(
        nlocal, ucell.nat, kv.kvec_d, ucell, orb, pv, grid, dm, *ld, dot_target, dot_base, inp.deepks_grad);
    const double energy = (ld->pair_energy[1] - ld->pair_energy[0]) * LCAO_deepks_io::Ry2Hartree;
    const bool unfinished = step.after_scf && !step.converged && !inp.deepks_pair_fixed_dm;
    const int iter = step.after_scf ? -1 : step.electronic_step;
    const std::string &output_dir =
        step.after_scf ? PARAM.globalv.global_out_dir : PARAM.globalv.global_deepks_label_elec_dir;
    if (!inp.deepks_grad && inp.deepks_v_delta != 0)
    {
        const int nks = kv.get_nks();
        const int selection = inp.deepks_v_delta;
        // The full derivative kernel uses exp(-ikR), whereas folding_HR uses
        // exp(+ikR). Only that kernel needs -k; prepare_phialpha already gives
        // the correct phase when contracted as phi_x * conj(phi_y).
        std::vector<ModuleBase::Vector3<double>> kernel_kvec = kv.kvec_d;
        for (ModuleBase::Vector3<double> &k : kernel_kvec)
        {
            k.x = -k.x;
            k.y = -k.y;
            k.z = -k.z;
        }

        Parallel_Orbitals serial_pv;
        serial_pv.para_2d().set_serial(nlocal, nlocal);
        serial_pv.set_atomic_trace(ucell.get_iat2iwt(), ucell.nat, nlocal);
        hamilt::HContainer<double> serial(&serial_pv);
#ifdef __MPI
        hamilt::gatherParallels(correction, &serial, 0);
#else
        serial.add_value_union(correction, 1.0);
#endif
        if (selection < 0)
        {
            const std::string filename =
                get_filename("hr_delta", output_dir, 1, iter, unfinished, step.exx_outer_step) + ".csr";
            bool written = true;
            if (rank == 0)
            {
                const std::string representation = "DeePKS label; energy unit: Hartree";
                written = ModuleIO::write_hcontainer_csr(
                    filename, &ucell, 15, &serial, step.ionic_step, false, 0, 1, "H", representation, 0.0, false, true,
                    LCAO_deepks_io::Ry2Hartree, 1e-14);
            }
            Parallel_Common::bcast_bool(written);
            if (!written)
            {
                const std::string message = "Failed to write " + filename;
                ModuleBase::WARNING_QUIT("LCAO_Deepks_Interface", message);
            }
        }
        if (rank == 0 && selection > 0)
        {
            const torch::ScalarType dtype = std::is_same<TK, double>::value ? torch::kFloat64 : torch::kComplexDouble;
            std::vector<torch::Tensor> matrices;
            const std::size_t matrix_size = static_cast<std::size_t>(nlocal) * nlocal;
            for (int ik = 0; ik < nks; ++ik)
            {
                std::vector<TK> hk(matrix_size, TK(0));
                hamilt::folding_HR(serial, hk.data(), kv.kvec_d[ik], nlocal, 0);
                const torch::Tensor matrix =
                    torch::from_blob(hk.data(), {nlocal, nlocal}, dtype).clone() * LCAO_deepks_io::Ry2Hartree;
                matrices.push_back(matrix);
            }
            const std::string filename = get_filename("hk_delta", output_dir, 1, iter, unfinished, step.exx_outer_step);
            const torch::Tensor hk = torch::stack(matrices);
            LCAO_deepks_io::save_tensor2npy<TK>(filename, hk, rank, ofs_running);
        }

        const int r_size = 2 * DeePKS_domain::get_R_size(*ld->phialpha[0]);
        torch::Tensor precalc;
        if (selection == -1)
        {
            DeePKS_domain::cal_vdr_precalc(
                nlocal, ucell.nat, nks, r_size, ld->deepks_param, kv.kvec_d, ld->phialpha, state.gevdm, ucell, orb, pv,
                grid, precalc);
            const std::string filename = get_filename("vdrpre", output_dir, 1, iter, unfinished, step.exx_outer_step);
            LCAO_deepks_io::save_tensor2npy<double>(filename, precalc, rank, ofs_running);
        }
        else if (selection == 1)
        {
            DeePKS_domain::cal_v_delta_precalc<TK>(
                nlocal, ucell.nat, nks, ld->deepks_param, kernel_kvec, ld->phialpha, state.gevdm, ucell, orb, pv, grid,
                precalc);
            const std::string filename = get_filename("vdpre", output_dir, 1, iter, unfinished, step.exx_outer_step);
            LCAO_deepks_io::save_tensor2npy<TK>(filename, precalc, rank, ofs_running);
        }
        else if (std::abs(selection) == 2)
        {
            DeePKS_domain::prepare_gevdm(ucell.nat, ld->deepks_param, orb, state.gevdm, precalc);
            const std::string gevdm_filename =
                get_filename("gevdm", output_dir, 1, iter, unfinished, step.exx_outer_step);
            LCAO_deepks_io::save_tensor2npy<double>(gevdm_filename, precalc, rank, ofs_running);
            if (selection == -2)
            {
                torch::Tensor indices;
                DeePKS_domain::prepare_phialpha_iRmat(
                    nlocal, r_size, ld->deepks_param, ld->phialpha, ucell, orb, pv, grid, precalc, indices);
                const std::string filename =
                    get_filename("phialpha_r", output_dir, 1, iter, unfinished, step.exx_outer_step);
                LCAO_deepks_io::save_tensor2npy<double>(filename, precalc, rank, ofs_running);
                const std::string index_filename =
                    get_filename("iRmat", output_dir, 1, iter, unfinished, step.exx_outer_step);
                LCAO_deepks_io::save_tensor2npy<int>(index_filename, indices, rank, ofs_running);
            }
            else
            {
                DeePKS_domain::prepare_phialpha<TK>(
                    nlocal, ucell.nat, nks, ld->deepks_param, kv.kvec_d, ld->phialpha, ucell, orb, pv, grid, precalc);
                const std::string filename =
                    get_filename("phialpha", output_dir, 1, iter, unfinished, step.exx_outer_step);
                LCAO_deepks_io::save_tensor2npy<TK>(filename, precalc, rank, ofs_running);
            }
        }
    }
    const std::string descriptor_file = get_filename("dm_eig", output_dir, 1, iter, unfinished, step.exx_outer_step);
    LCAO_deepks_io::save_tensor2npy<double>(descriptor_file, state.descriptor, rank, ofs_running);
    if (inp.deepks_grad)
    {
        const std::string metric_file = get_filename("hr_metric", output_dir, 1, iter, unfinished, step.exx_outer_step);
        const std::string projection_file =
            get_filename("hr_projection", output_dir, 1, iter, unfinished, step.exx_outer_step);
        LCAO_deepks_io::save_tensor2npy<double>(metric_file, state.metric, rank, ofs_running);
        LCAO_deepks_io::save_tensor2npy<double>(projection_file, state.projection, rank, ofs_running);
    }
    const std::string energy_file = get_filename("energy_delta", output_dir, 1, iter, unfinished, step.exx_outer_step);
    const double unit_scale = 1.0; // Pair energies are already in Hartree.
    LCAO_deepks_io::save_npy_e(energy, energy_file, rank, ofs_running, unit_scale);

    if (step.after_scf && step.converged && (inp.cal_force || inp.cal_stress))
    {
        if (inp.deepks_grad)
        {
            const DeePKS_domain::ForceStressLabelOperators operators = DeePKS_domain::build_force_stress_operators<TK>(
                ucell, orb, pv, grid, kv.kvec_d, *ld, state.gevdm, inp.cal_force, inp.cal_stress, rank);
            if (rank == 0)
            {
                ld->fs_labels.des_per_atom = ld->deepks_param.des_per_atom;
                ld->fs_labels.force_operator = operators.force;
                ld->fs_labels.stress_operator = operators.stress;
                if (inp.cal_force)
                {
                    ld->fs_labels.force_metric = operators.force.transpose(0, 1).mm(operators.force);
                }
                if (inp.cal_stress)
                {
                    ld->fs_labels.stress_metric = operators.stress.transpose(0, 1).mm(operators.stress);
                }
            }
        }
        else
        {
            const int nks = kv.get_nks();
            if (inp.cal_force)
            {
                torch::Tensor gdmx;
                const torch::Tensor gvx = DeePKS_domain::cal_force_precalc<TK>(
                    nks, ucell, orb, pv, grid, kv.kvec_d, ld->deepks_param, ld->phialpha, ld->dm_r, state.gevdm, gdmx,
                    rank);
                const std::string filename =
                    get_filename("gradvx", output_dir, 1, iter, unfinished, step.exx_outer_step);
                LCAO_deepks_io::save_tensor2npy<double>(filename, gvx, rank, ofs_running);
            }
            if (inp.cal_stress)
            {
                torch::Tensor gdmepsl;
                const torch::Tensor gvepsl = DeePKS_domain::cal_stress_precalc<TK>(
                    nks, ucell, orb, pv, grid, kv.kvec_d, ld->deepks_param, ld->phialpha, ld->dm_r, state.gevdm,
                    gdmepsl, rank);
                const std::string filename =
                    get_filename("gvepsl", output_dir, 1, iter, unfinished, step.exx_outer_step);
                LCAO_deepks_io::save_tensor2npy<double>(filename, gvepsl, rank, ofs_running);
            }
        }
    }

    if (step.after_scf && inp.deepks_scf)
    {
        // Refresh the model gradient for the subsequent force/stress calculation.
        const DeePKS_Param &deepks_param = ld->deepks_param;
        if (inp.deepks_out_unittest && rank == 0)
        {
            DeePKS_domain::check_pdm(deepks_param, state.pdm);
            DeePKS_domain::check_descriptor(deepks_param, ucell, output_dir, state.descriptor_blocks, rank);
        }
        torch::Tensor model_gradient;
        double E_delta = 2.0 * DeePKS_domain::cal_model_gradient(ld->model_deepks, state.descriptor, model_gradient);
        DeePKS_domain::cal_edelta_gedm(
            ucell.nat, deepks_param, ld->model_deepks, E_delta, state.descriptor_blocks, state.pdm, ld->gedm,
            model_gradient, state.gevdm);

        if (step.converged)
        {
            const int nks = kv.get_nks();
            double e_delta_band = ld->e_delta_band;
            DeePKS_domain::cal_e_delta_band(dm.get_dmk_vec(), ld->V_delta, nks, inp.nspin, &pv, e_delta_band);
            if (rank == 0)
            {
                ofs_running << " DeePKS Energy Correction" << std::endl;
                ofs_running << " -----------------------------------------------" << std::endl;
                ofs_running << "  E_delta_band = " << std::setprecision(8) << e_delta_band << " Ry"
                            << " = " << std::setprecision(8) << e_delta_band * ModuleBase::Ry_to_eV << " eV"
                            << std::endl;
                ofs_running << "  E_delta_NN = " << std::setprecision(8) << E_delta << " Ry"
                            << " = " << std::setprecision(8) << E_delta * ModuleBase::Ry_to_eV << " eV" << std::endl;
                ofs_running << " -----------------------------------------------" << std::endl;
            }
            if (inp.deepks_out_unittest)
            {
                const int nloc = pv.para_2d().nrloc();
                LCAO_deepks_io::print_dm(nks, nlocal, nloc, dm.get_dmk_vec());
                DeePKS_domain::check_gedm(deepks_param, ld->gedm);
                if (rank == 0)
                {
                    std::ofstream ofs("E_delta_bands.dat");
                    ofs << std::setprecision(10) << e_delta_band;
                    ofs_running << " Write " << ModuleBase::absolute_path_for_log("E_delta_bands.dat") << std::endl;
                    std::ofstream ofs1("E_delta.dat");
                    ofs1 << std::setprecision(10) << E_delta;
                    ofs_running << " Write " << ModuleBase::absolute_path_for_log("E_delta.dat") << std::endl;
                }
            }
        }
    }
}

template class LCAO_Deepks_Interface<double, double>;
template class LCAO_Deepks_Interface<std::complex<double>, double>;
template class LCAO_Deepks_Interface<std::complex<double>, std::complex<double>>;

#endif
