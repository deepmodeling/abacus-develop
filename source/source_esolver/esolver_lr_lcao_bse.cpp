#include "esolver_lr_lcao_bse.h"
#include "source_base/parallel_common.h"
#include "source_basis/module_pw/pw_basis_big.h"
#include "source_cell/module_neighbor/sltk_atom_arrange.h"
#include "source_hamilt/module_gint/gint.h"
#include "source_io/module_output/print_info.h"
#include "source_io/module_parameter/parameter.h"
#include "source_lcao/module_bse/hamilt_bse.h"
#include "source_lcao/module_lr/init_helpers.h"
#include "source_lcao/module_lr/lr_spectrum.h"
#include "source_lcao/module_lr/utils/exciton_plotter.h"
#include "source_lcao/module_lr/utils/lr_io.h"
#include "source_lcao/module_lr/utils/lr_util.hpp"
#include "source_lcao/module_lr/utils/lr_util_print.h"
#include <array>

namespace ModuleESolver
{

template <typename T, typename TR>
void ESolver_BSE<T, TR>::before_all_runners(BaseCell &basecell, const Input_para &inp)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    ModuleBase::TITLE("ESolver_BSE", "before_all_runners");
    ModuleBase::timer::start("ESolver_BSE", "before_all_runners");
    this->bind_ground_state_aliases_(); // BSE always owns its grid/orbital objects (no `ks_`)
    this->ucell_ = &ucell;
    // xc kernel
    this->xc_kernel = LR_Util::tolower(inp.xc_kernel);

    // necessary steps in ESolver_FP
    ModuleESolver::ESolver_FP::before_all_runners(basecell, inp);
    this->pelec = new elecstate::ElecStateLCAO<T>();

    this->kRlist =
        LR_IO::RI_kRlist(*this->ucell_, &this->kv, this->lr_.dim.nspin, this->rpa_dir, this->out_dir, inp.bse_use_fine_kgrid);
    ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, "Set K-POINTS and R-list for RI");
    ModuleIO::print_parameters(ucell, this->kv, inp);

    LR::check_lr_parameters(*this->inp_, this->xc_kernel, this->lr_.dim.nspin);

    /// read orbitals and build the interpolation table
    this->two_center_bundle_own_.build_orb(ucell.ntype, ucell.orbital_fn.data(), inp.orbital_dir);

    this->two_center_bundle_own_.to_LCAO_Orbitals(
        this->orb_, inp.lcao_ecut, inp.lcao_dk, inp.lcao_dr, inp.lcao_rmax, inp.out_element_info, inp.cal_force);
    this->orb_cutoff_ = this->orb_.cutoffs();
    // Neighbor search needs nonlocal-projector metadata even without optical output.
    LR::setup_nonlocal_info(this->orb_, ucell, *this->inp_, this->my_rank_, this->ofs_running_);
    if (LR_Util::tolower(this->inp_->abs_gauge) == "velocity")
    {
        LR::setup_2center_table(this->two_center_bundle_own_, ucell, *this->inp_);
    }

    this->set_dim();
    //  setup 2d-block distribution for AO-matrix and KS wfc
    LR_Util::setup_2d_division(this->lr_.gs.para_mat.para_2d(), 1, this->lr_.dim.nbasis, this->lr_.dim.nbasis);
#ifdef __MPI
    this->lr_.gs.para_mat.set_wfc_and_mo_layouts(this->lr_.dim.nbasis, this->lr_.dim.nbands);
    int err = this->lr_.gs.para_mat.set_wfc_and_mo_sizes(this->lr_.dim.nbands, this->ofs_running_, this->ofs_warning_);
    this->lr_.gs.para_mat.set_atomic_trace(ucell.get_iat2iwt(), ucell.nat, this->lr_.dim.nbasis);
#else
    this->lr_.gs.para_mat.nrow_bands = this->lr_.dim.nbasis;
    this->lr_.gs.para_mat.ncol_bands = this->lr_.dim.nbands;
#endif

    this->lr_.gs.psi.reset(new psi::Psi<T>(
        this->kv.get_nks(), this->lr_.gs.para_mat.ncol_bands, this->lr_.gs.para_mat.para_2d().nrloc(), this->kv.ngk, true));
    this->psi_ks_global = new psi::Psi<T>(this->kv.get_nks(), this->lr_.dim.nbands, this->lr_.dim.nbasis, this->kv.ngk, true);
    this->read_ks_wfc();
    // NOTE: openshell is not implemented in BSE
    if (this->lr_.dim.nspin == 2)
    {
        this->lr_.dim.nupdown =
            LR_Util::spin_population_difference(this->pelec->wg, this->kv.para_k.kpar, this->kv.para_k.rank_in_pool);
        this->reset_dim_spin();
    }

    LR_Util::setup_2d_division(
        this->lr_.amp.para_c, this->lr_.gs.para_mat.para_2d().nb(), this->lr_.dim.nbasis, this->lr_.dim.nbands
#ifdef __MPI
        ,
        this->lr_.gs.para_mat.para_2d().ictxt()
#endif
    );

    this->pgrid().init(
        this->pw_rho->nx, this->pw_rho->ny, this->pw_rho->nz, this->pw_rho->nplane, this->pw_rho->nrxx,
        this->pw_big->nbz, this->pw_big->bz, GlobalV::NPROC, inp.kpar);

    // search adjacent atoms and init Gint
    double search_radius = -1.0;
    search_radius = atom_arrange::set_sr_NL(
        GlobalV::ofs_running, inp.out_level, this->orb_.get_rcutmax_Phi(), ucell.infoNL->get_rcutmax_Beta(),
        PARAM.globalv.gamma_only_local);
    atom_arrange::search(
        PARAM.globalv.search_pbc, GlobalV::ofs_running, this->gd(), *this->ucell_, search_radius, inp.test_atom_input);

    this->gint_info_.reset(new ModuleGint::GintInfo(
        this->pw_big->nbx, this->pw_big->nby, this->pw_big->nbz, this->pw_rho->nx, this->pw_rho->ny, this->pw_rho->nz,
        0, 0, this->pw_big->nbzp_start, this->pw_big->nbx, this->pw_big->nby, this->pw_big->nbzp, this->orb_.Phi, ucell,
        this->gd(), inp.nspin, PARAM.globalv.gamma_only_local, PARAM.globalv.domag, inp.device == "gpu", inp.nstream));
    ModuleGint::Gint::set_gint_info(this->gint_info_.get());

    this->lr_.pot.pot.resize(this->lr_.dim.nspin, nullptr);
    if (this->inp_->lr_solver != "spectrum" && this->inp_->lr_solver != "plot")
    {
        this->mo_lri = LR_Util::make_unique<BSE::MolecularLRI<T>>(
            *this->ucell_, this->lr_.dim.nk, this->kRlist, this->lr_.dim.nocc[0], this->lr_.dim.nvirt[0], *this->psi_ks_global,
            this->inp_->bse_q_approx_mode, this->inp_->bse_q_approx_threshold, this->inp_->out_ri_cv, this->out_dir,
            GlobalV::MY_RANK, GlobalV::NPROC);

        if (!this->inp_->bse_ri_hartree && this->inp_->ri_hartree_benchmark == "none")
        {
            // the potentials below read `Refs`
            this->lr_.bind(this->make_refs());
            Charge chg_gs;
            this->read_ks_chg(chg_gs);
            this->init_pot(chg_gs);
        }
    }
    ModuleBase::timer::end("ESolver_BSE", "before_all_runners");
}

template <typename T, typename TR>
void ESolver_BSE<T, TR>::runner(BaseCell &basecell, const int istep)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    ModuleBase::TITLE("ESolver_BSE", "runner");
    ModuleBase::timer::start("ESolver_BSE", "runner");
    // allocate 2-particle state and setup 2d division
    this->allocate_eigen_infos();

    auto efile_out = [&](const std::string &label) -> std::string
    { return this->out_dir + "Excitation_Energy_" + label + ".dat"; };
    auto vfile_out = [&](const std::string &label) -> std::string
    { return this->out_dir + "Excitation_Amplitude_" + label + "_" + std::to_string(GlobalV::MY_RANK + 1) + ".dat"; };
    auto efile_in = [&](const std::string &label) -> std::string
    { return this->in_dir + "Excitation_Energy_" + label + ".dat"; };
    auto vfile_in = [&](const std::string &label) -> std::string
    { return this->in_dir + "Excitation_Amplitude_" + label + "_" + std::to_string(GlobalV::MY_RANK + 1) + ".dat"; };

    if (this->inp_->lr_solver == "elpa")
    {
        if (this->inp_->bse_spin_types == std::vector<std::string>{"ipa"})
        {
            this->ipa_solver();
        }
        else
        {
            std::cout << "Calculating Casida/BSE matrix directly." << std::endl;
            assert(this->xc_kernel == "bse");
            this->lri_init();
            BSE::HamiltBSE<T> bse_matrix(
                this->lr_.dim.nspin, this->lr_.dim.nbasis, this->lr_.dim.nocc, this->lr_.dim.nvirt, *this->ucell_, this->orb_cutoff_, this->gd(),
                *this->lr_.gs.psi, *this->psi_ks_global, this->eig_gw, *this->mo_lri, this->lr_.pot.pot[0], this->kv, this->lr_.amp.para_x,
                this->lr_.amp.para_c, this->lr_.gs.para_mat, this->inp_->bse_spin_types, this->inp_->bse_tda,
                this->inp_->bse_ri_hartree, this->inp_->bse_mem_save, this->inp_->bse_continue, this->inp_->out_bse_ab,
                this->out_dir, this->in_dir, GlobalV::MY_RANK, GlobalV::NPROC, this->inp_->ri_hartree_benchmark);

            constexpr int precision = 8;
            auto write_energies = [&](const std::string &label, const Real<T> *energies)
            {
                if (GlobalV::MY_RANK == 0)
                {
                    const std::string path = efile_out(label);
                    const int count = LR_Util::write_value(path, precision, energies, this->lr_.dim.nstates);
                    if (count != this->lr_.dim.nstates)
                    {
                        const std::string message = "Failed to write BSE excitation energies to " + path;
                        ModuleBase::WARNING_QUIT("ESolver_BSE", message);
                    }
                    GlobalV::ofs_running << " Write BSE excitation energies to " << path << '\n';
                }
            };
            auto write_amplitudes = [&](const std::string &label, const T *amplitudes)
            {
                const std::string path = vfile_out(label);
                const int count =
                    LR_Util::write_value(path, precision, amplitudes, this->lr_.dim.nstates, this->lr_.amp.nloc);
                if (count != this->lr_.dim.nstates * this->lr_.amp.nloc)
                {
                    const std::string message = "Failed to write BSE excitation amplitudes to " + path;
                    if (GlobalV::MY_RANK != 0)
                    {
                        std::cerr << message << std::endl;
                    }
                    ModuleBase::WARNING_QUIT("ESolver_BSE", message);
                }
                GlobalV::ofs_running << " Write BSE excitation amplitudes to " << path << '\n';
            };

            if ((this->inp_->bse_tda == "both" || this->inp_->bse_tda == "tda"))
            {
                for (int is = 0; is < this->inp_->bse_spin_types.size(); ++is)
                {
                    bse_matrix.tda_solver(
                        is, this->lr_.dim.nstates, &this->tda_ene[is * this->lr_.dim.nstates], this->lr_.amp.x[is].template data<T>());

                    std::cout << "eigenvalues: (Ry)" << std::endl;
                    int write_nstates = std::min(this->lr_.dim.nstates, 20);
                    LR_Util::print_value(&this->tda_ene[is * this->lr_.dim.nstates], write_nstates);
                    std::cout << "eigenvalues: (eV)" << std::endl;
                    for (int i = 0; i < write_nstates; ++i)
                    {
                        std::cout << this->tda_ene[is * this->lr_.dim.nstates + i] * ModuleBase::Ry_to_eV << " ";
                    }
                    std::cout << std::endl;
                    std::cout << "Excition binding energies (eV):"
                              << (direct_gap - tda_ene[is * this->lr_.dim.nstates]) * ModuleBase::Ry_to_eV << std::endl;

                    if (this->inp_->out_wfc_lr)
                    {
                        const std::string &label = this->inp_->bse_spin_types[is];
                        const double *energies = &this->tda_ene[is * this->lr_.dim.nstates];
                        const T *amplitudes = this->lr_.amp.x[is].template data<T>();
                        write_energies(label, energies);
                        write_amplitudes(label, amplitudes);
                    }
                    malloc_trim(0);
                }
            }
            if ((this->inp_->bse_tda == "both" || this->inp_->bse_tda == "full"))
            {
                for (int is = 0; is < this->inp_->bse_spin_types.size(); ++is)
                {
                    bse_matrix.full_solver(
                        is, this->lr_.dim.nstates, &this->full_ene[is * this->lr_.dim.nstates], this->full_X[is].template data<T>(),
                        this->full_Y[is].template data<T>());

                    std::cout << "eigenvalues: (Ry)" << std::endl;
                    int write_nstates = std::min(this->lr_.dim.nstates, 20);
                    LR_Util::print_value(&this->full_ene[is * this->lr_.dim.nstates], write_nstates);
                    for (int i = 0; i < write_nstates; ++i)
                    {
                        std::cout << this->full_ene[is * this->lr_.dim.nstates + i] * ModuleBase::Ry_to_eV << " ";
                    }
                    std::cout << std::endl;
                    std::cout << "Excition binding energies (eV):"
                              << (direct_gap - full_ene[is * this->lr_.dim.nstates]) * ModuleBase::Ry_to_eV << std::endl;

                    if (this->inp_->out_wfc_lr)
                    {
                        const std::string &label = this->inp_->bse_spin_types[is];
                        const std::string energy_label = "full_" + label;
                        const std::string x_label = "full_X_" + label;
                        const std::string y_label = "full_Y_" + label;
                        const double *energies = &this->full_ene[is * this->lr_.dim.nstates];
                        const T *x = this->full_X[is].template data<T>();
                        const T *y = this->full_Y[is].template data<T>();
                        write_energies(energy_label, energies);
                        write_amplitudes(x_label, x);
                        write_amplitudes(y_label, y);
                    }
                    malloc_trim(0);
                }
            }
        }
    }
    else if (this->inp_->lr_solver == "spectrum" || this->inp_->lr_solver == "plot")
    {
        std::cout << "Reading BSE excitation states from file." << std::endl;
        auto read_energies = [&](const std::string &label, Real<T> *energies)
        {
            if (GlobalV::MY_RANK == 0)
            {
                const std::string path = efile_in(label);
                const int count = LR_Util::read_value(path, energies, this->lr_.dim.nstates);
                if (count != this->lr_.dim.nstates)
                {
                    const std::string message = "Failed to read BSE excitation energies from " + path;
                    ModuleBase::WARNING_QUIT("ESolver_BSE", message);
                }
                const std::string message = "finish reading " + path;
                ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, message);
            }
            Parallel_Common::bcast_double(energies, this->lr_.dim.nstates);
        };
        auto read_amplitudes = [&](const std::string &label, T *amplitudes)
        {
            const std::string path = vfile_in(label);
            const int count = LR_Util::read_value(path, amplitudes, this->lr_.dim.nstates, this->lr_.amp.nloc);
            if (count != this->lr_.dim.nstates * this->lr_.amp.nloc)
            {
                const std::string message = "Failed to read BSE excitation amplitudes from " + path;
                if (GlobalV::MY_RANK != 0)
                {
                    std::cerr << message << std::endl;
                }
                ModuleBase::WARNING_QUIT("ESolver_BSE", message);
            }
            const std::string message = "finish reading " + path;
            ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, message);
        };

        if (this->inp_->bse_tda == "both" || this->inp_->bse_tda == "tda")
        {
            for (int is = 0; is < this->inp_->bse_spin_types.size(); ++is)
            {
                const std::string &label = this->inp_->bse_spin_types[is];
                double *energies = &this->tda_ene[is * this->lr_.dim.nstates];
                T *amplitudes = this->lr_.amp.x[is].template data<T>();
                read_energies(label, energies);
                read_amplitudes(label, amplitudes);
            }
        }
        if (this->inp_->bse_tda == "both" || this->inp_->bse_tda == "full")
        {
            for (int is = 0; is < this->inp_->bse_spin_types.size(); ++is)
            {
                const std::string &label = this->inp_->bse_spin_types[is];
                const std::string energy_label = "full_" + label;
                const std::string x_label = "full_X_" + label;
                const std::string y_label = "full_Y_" + label;
                double *energies = &this->full_ene[is * this->lr_.dim.nstates];
                T *x = this->full_X[is].template data<T>();
                T *y = this->full_Y[is].template data<T>();
                read_energies(energy_label, energies);
                read_amplitudes(x_label, x);
                read_amplitudes(y_label, y);
                // check whether |X|^2 - |Y|^2 = 1
                for (int i = 0; i < this->lr_.dim.nstates; ++i)
                {
                    double norm_xy = 0.0;
                    for (int j = 0; j < this->lr_.amp.nloc; ++j)
                    {
                        norm_xy += std::norm(this->full_X[is].template data<T>()[i * this->lr_.amp.nloc + j]) -
                                   std::norm(this->full_Y[is].template data<T>()[i * this->lr_.amp.nloc + j]);
                    }
                    Parallel_Reduce::reduce_all(norm_xy);
                    if (std::abs(norm_xy - 1.0) > 1e-6)
                    {
                        std::cout << "| CHECK WARNING: for full excitation " << i
                                  << ", |X|^2 - |Y|^2 = " << std::setprecision(10) << norm_xy << std::endl;
                    }
                }
            }
        }
    }
    else
    {
        ModuleBase::WARNING_QUIT("ESolver_BSE", "lr_solver must be elpa, plot or spectrum");
    }
    ModuleBase::timer::end("ESolver_BSE", "runner");
    return;
}

template <typename T, typename TR>
void ESolver_BSE<T, TR>::after_all_runners(BaseCell &basecell)
{
    basecell.require_kind(BaseCell::Kind::unitcell, __FUNCTION__);
    UnitCell &ucell = static_cast<UnitCell &>(basecell);

    ModuleBase::TITLE("ESolver_BSE", "after_all_runners");
    ModuleBase::timer::start("ESolver_BSE", "after_all_runners");
    const std::string &output_dir = this->out_dir;
    const std::set<std::string> benchmarks = {"abacus-librpa", "abacus", "none"};
    if (benchmarks.find(this->inp_->ri_hartree_benchmark) == benchmarks.end())
    {
        return;
    } // no need to calculate the spectrum

    if (this->inp_->lr_solver == "plot")
    {
        const int state = this->inp_->plot_istate;
        const int nstates = this->lr_.dim.nstates;
        if (state < 0 || state >= nstates)
        {
            ModuleBase::WARNING_QUIT("ESolver_BSE", "plot_istate must be a zero-based index below nstates.");
        }
        if (this->lr_.dim.openshell || this->lr_.amp.x.empty())
        {
            ModuleBase::WARNING_QUIT("ESolver_BSE", "Exciton plotting requires closed-shell TDA amplitudes.");
        }
        const Grid_Driver &grid_driver = this->gd();
        const Parallel_Grid &grid = this->pgrid();
        for (int is = 0; is < this->lr_.amp.x.size(); ++is)
        {
            std::cout << "plot BSE exciton wavefunction for state: " << state
                      << ", spin type: " << this->inp_->bse_spin_types[is] << std::endl;
            const double *energies = &this->tda_ene[is * nstates];
            const T *local_x = this->lr_.amp.x[is].template data<T>();
            LR_Util::ExcitonPlotter<T> eplot(
                this->lr_.dim.nk, this->lr_.dim.nbasis, this->lr_.dim.nocc[0], this->lr_.dim.nvirt[0],
                *this->psi_ks_global, ucell, this->kv, grid_driver, this->orb_cutoff_, grid, *this->pw_rho,
                this->lr_.amp.para_x[0], this->lr_.gs.para_mat, output_dir, energies, local_x, state,
                this->lr_.amp.nloc, this->my_rank_, &this->orb_, this->ofs_running_);
            const std::string plot_type = LR_Util::tolower(this->inp_->exciton_plot_type);
            const std::string plot_format = LR_Util::tolower(this->inp_->exciton_plot_format);
            const bool write_slice = (plot_format == "slice" || plot_format == "both");
            const bool write_cube = (plot_format == "cube" || plot_format == "both");

            if (plot_format != "cube" && plot_format != "slice" && plot_format != "both")
            {
                ModuleBase::WARNING_QUIT("ESolver_BSE", "exciton_plot_format must be cube, slice, or both");
            }

            if (plot_type == "conditional")
            {
                if (plot_format != "slice")
                {
                    ModuleBase::WARNING_QUIT(
                        "ESolver_BSE", "conditional exciton density only supports exciton_plot_format = slice");
                }
                if (this->inp_->exciton_fixed_coordinate.size() != 6)
                {
                    ModuleBase::WARNING_QUIT(
                        "ESolver_BSE",
                        "exciton_fixed_coordinate must contain six values: hole x y z followed by electron x y z");
                }
                const std::array<double, 3> r_h_fix = {this->inp_->exciton_fixed_coordinate[0],
                    this->inp_->exciton_fixed_coordinate[1], this->inp_->exciton_fixed_coordinate[2]};
                const std::array<double, 3> r_e_fix = {this->inp_->exciton_fixed_coordinate[3],
                    this->inp_->exciton_fixed_coordinate[4], this->inp_->exciton_fixed_coordinate[5]};
                eplot.plot_cond_slice(
                    state, r_h_fix, this->inp_->exciton_slice_plane, this->inp_->exciton_slice_pos,
                    this->inp_->exciton_slice_npoints, this->inp_->exciton_slice_range, "elec");
                eplot.plot_cond_slice(
                    state, r_e_fix, this->inp_->exciton_slice_plane, this->inp_->exciton_slice_pos,
                    this->inp_->exciton_slice_npoints, this->inp_->exciton_slice_range, "hole");
            }
            else if (plot_type == "average")
            {
                if (write_cube)
                {
                    // Average hole density: integrates out the electron coordinate
                    eplot.plot_average_density(state, "hole", *this->lr_.gs.psi);
                    // Average electron density: integrates out the hole coordinate
                    eplot.plot_average_density(state, "elec", *this->lr_.gs.psi);
                }
                if (write_slice)
                {
                    eplot.plot_average_slice(
                        state, "hole", this->inp_->exciton_slice_plane, this->inp_->exciton_slice_pos,
                        this->inp_->exciton_slice_npoints, this->inp_->exciton_slice_range);
                    eplot.plot_average_slice(
                        state, "elec", this->inp_->exciton_slice_plane, this->inp_->exciton_slice_pos,
                        this->inp_->exciton_slice_npoints, this->inp_->exciton_slice_range);
                }
            }
            else
            {
                ModuleBase::WARNING_QUIT("ESolver_BSE", "exciton_plot_type must be average or conditional");
            }
        }
    }
    if (this->inp_->lr_solver == "spectrum" || this->inp_->lr_solver == "elpa")
    {
        const int legacy_energy_precision = 0;
        const std::string gauge = LR_Util::tolower(this->inp_->abs_gauge);
        if (gauge == "none")
        {
            if (this->inp_->bse_tda == "both" || this->inp_->bse_tda == "tda")
            {
                for (int is = 0; is < this->lr_.amp.x.size(); ++is)
                {
                    const double *const energies = &this->tda_ene[is * this->lr_.dim.nstates];
                    const std::string channel = this->inp_->bse_spin_types[is] + "_tda";
                    LR_Util::print_excitation_energies(this->ofs_running_, energies, this->lr_.dim.nstates, channel, legacy_energy_precision);
                }
            }
            if (this->inp_->bse_tda == "both" || this->inp_->bse_tda == "full")
            {
                for (int is = 0; is < this->full_X.size(); ++is)
                {
                    const double *const energies = &this->full_ene[is * this->lr_.dim.nstates];
                    const std::string channel = this->inp_->bse_spin_types[is] + "_full";
                    LR_Util::print_excitation_energies(this->ofs_running_, energies, this->lr_.dim.nstates, channel, legacy_energy_precision);
                }
            }
        }
        else
        {
            std::cout << "Calculating BSE optical absorption spectrum." << std::endl;
            if (LR_Util::tolower(this->inp_->abs_gauge) == "velocity")
            {
                const int nspin_tmp = this->inp_->nspin == 2 ? 2 : 1;
                this->velocity_mo = LR_Util::cal_velocity_mo(
                    *this->ucell_, this->gd(), this->tcb(), this->lr_.gs.para_mat, this->lr_.amp.para_c, this->kv, *this->lr_.gs.psi,
                    this->lr_.dim.nk, nspin_tmp, this->lr_.dim.nbasis, this->lr_.dim.nocc, this->lr_.dim.nvirt);
            }
            if (this->inp_->bse_tda == "both" || this->inp_->bse_tda == "tda")
            {
                for (int is = 0; is < this->lr_.amp.x.size(); ++is)
                {
                    LR::LR_Spectrum<T> spectrum(
                        this->lr_.dim.nspin, this->lr_.dim.nbasis, this->lr_.dim.nocc, this->lr_.dim.nvirt, *this->pw_rho, *this->lr_.gs.psi, *this->ucell_,
                        this->kv, this->kv.wk, this->gd(), this->orb_cutoff_, this->tcb(), this->lr_.amp.para_x, this->lr_.amp.para_c,
                        this->lr_.gs.para_mat, &this->tda_ene[is * this->lr_.dim.nstates], this->lr_.gs.eig.c,
                        this->lr_.amp.x[is].template data<T>(), this->lr_.dim.nstates, false /*openshell*/,
                        LR_Util::tolower(this->inp_->abs_gauge), GlobalV::MY_RANK, output_dir);
                    if (LR_Util::tolower(this->inp_->abs_gauge) == "velocity")
                    {
                        spectrum.set_vmo(this->velocity_mo.data());
                    }
                    spectrum.cal_spectrum();
                    const std::string channel = this->inp_->bse_spin_types[is] + "_tda";
                    spectrum.transition_analysis(channel, legacy_energy_precision);
                    if (this->inp_->bse_spin_types[is] != "triplet")        // triplets has no transition dipole and no contribution to the spectrum
                    {
                        const std::string dipole_filename = output_dir + "trans_dipole_" + channel + ".dat";
                        spectrum.write_transition_dipole(dipole_filename, legacy_energy_precision);
                        // ============================== for test ==============================
                        if (LR_Util::tolower(this->inp_->abs_gauge) == "velocity")
                        { //// TEST the formula v/omega rather than v/(e_a-e_i)
                          // spectrum.test_transition_dipoles_velocity_omega();
                          // spectrum.write_transition_dipole(out_dir +
                          //     "trans_dipole_" + spin_types[is] + "_vomega_tda.dat");
                        }
                        // ============================== for test ==============================
                    }
                }
            }
            if (this->inp_->bse_tda == "both" || this->inp_->bse_tda == "full")
            {
                for (int is = 0; is < this->full_X.size(); ++is)
                {
                    LR::LR_Spectrum<T> spectrum(
                        this->lr_.dim.nspin, this->lr_.dim.nbasis, this->lr_.dim.nocc, this->lr_.dim.nvirt, *this->pw_rho, *this->lr_.gs.psi, *this->ucell_,
                        this->kv, this->kv.wk, this->gd(), this->orb_cutoff_, this->tcb(), this->lr_.amp.para_x, this->lr_.amp.para_c,
                        this->lr_.gs.para_mat, &this->full_ene[is * this->lr_.dim.nstates], this->lr_.gs.eig.c,
                        this->full_X[is].template data<T>(), this->lr_.dim.nstates, false /*openshell*/,
                        LR_Util::tolower(this->inp_->abs_gauge), GlobalV::MY_RANK, output_dir);
                    if (LR_Util::tolower(this->inp_->abs_gauge) == "velocity")
                    {
                        spectrum.set_vmo(this->velocity_mo.data());
                    }
                    spectrum.set_Y(this->full_Y[is].template data<T>());
                    spectrum.set_full(true);
                    spectrum.cal_spectrum();
                    const std::string channel = this->inp_->bse_spin_types[is] + "_full";
                    spectrum.transition_analysis(channel, legacy_energy_precision);
                    if (this->inp_->bse_spin_types[is] != "triplet")        // triplets has no transition dipole and no contribution to the spectrum
                    {
                        const std::string dipole_filename = output_dir + "trans_dipole_" + channel + ".dat";
                        spectrum.write_transition_dipole(dipole_filename, legacy_energy_precision);
                    }
                }
            }
        }
    }
    ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, "ESolver_BSE::after_all_runners");
    ModuleBase::timer::end("ESolver_BSE", "after_all_runners");
}

template <typename T, typename TR>
void ESolver_BSE<T, TR>::ipa_solver()
{ // if ipa, assign X as identity matrix directly
    ModuleBase::TITLE("ESolver_BSE", "ipa_solver");
    ModuleBase::timer::start("ESolver_BSE", "ipa_solver");
    std::cout << "Independent particle approximation is used, assign X as identity matrix directly." << std::endl;
    assert(this->inp_->bse_tda == "tda");
    std::vector<double> ev(this->lr_.dim.nk * this->lr_.dim.nocc[0] * this->lr_.dim.nvirt[0], 0.0);
    for (int ik = 0; ik < this->lr_.dim.nk; ++ik)
    {
        for (int i = 0; i < this->lr_.dim.nocc[0]; ++i)
        {
            for (int a = 0; a < this->lr_.dim.nvirt[0]; ++a)
            {
                int index = ik * this->lr_.dim.nocc[0] * this->lr_.dim.nvirt[0] + i * this->lr_.dim.nvirt[0] + a;
                ev[index] = this->eig_gw(ik, this->lr_.dim.nocc[0] + a) - this->eig_gw(ik, i);
            }
        }
    }

    std::vector<int> indices(ev.size());
    std::iota(indices.begin(), indices.end(), 0); // [0, 1, 2, ..., size-1]

    std::sort(indices.begin(), indices.end(), [&](int lhs, int rhs) { return ev[lhs] < ev[rhs]; });
    std::sort(ev.begin(), ev.end());
    std::copy_n(ev.data(), this->lr_.dim.nstates, this->tda_ene.data());
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for (std::size_t istate = 0; istate < this->lr_.dim.nstates; ++istate)
    {
        int sorted_index = indices[istate];
        int ik = sorted_index / (this->lr_.dim.nocc[0] * this->lr_.dim.nvirt[0]);
        int loffset_X = (istate * this->lr_.dim.nk + ik) * this->lr_.amp.para_x[0].size();
        int i = (sorted_index / this->lr_.dim.nvirt[0]) % this->lr_.dim.nocc[0];
        int a = sorted_index % this->lr_.dim.nvirt[0];
        int col_loc = this->lr_.amp.para_x[0].icloc(i);
        int row_loc = this->lr_.amp.para_x[0].irloc(a);
        if (col_loc == -1 || row_loc == -1)
        {
            continue;
        }
        this->lr_.amp.x[0].template data<T>()[loffset_X + col_loc * this->lr_.amp.para_x[0].nrloc() + row_loc] = 1.0;
    }
    ModuleBase::timer::end("ESolver_BSE", "ipa_solver");
    ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, "IPA solver");
}

template <typename T, typename TR>
void ESolver_BSE<T, TR>::lri_init()
{
    ModuleBase::TITLE("ESolver_BSE", "LRI init");
    using TA = int;
    using TC = std::array<int, 3>;
    using TAC = std::pair<TA, TC>;
    // start reading Ws and Cs
    std::map<TA, std::map<TAC, RI::Tensor<T>>> Cs_in;
    std::map<TA, std::map<TAC, RI::Tensor<T>>> Vs_in;
    std::map<TA, std::map<TAC, RI::Tensor<T>>> Ws_in;
    // if (GlobalV::MY_RANK == 0) // comment to read from all processes to avoid communication
    // {
    Cs_in = LRI_CV_Tools::read_Cs_ao_all<T>(this->rpa_dir);
    if (this->inp_->ri_hartree_benchmark == "aims-librpa")
    {
        Vs_in = LR_IO::read_coulomb_mat_general_k<T, T>(this->rpa_dir, Cs_in, this->kRlist);
    }
    else if (this->inp_->ri_hartree_benchmark == "none" || this->inp_->ri_hartree_benchmark == "abacus-librpa")
    {
        Vs_in = LR_IO::read_coulomb_mat_k<T, T>(this->rpa_dir, Cs_in, this->kRlist);
    }
    Ws_in = LR_IO::read_Ws<T, T>(Vs_in, this->kRlist.Rlist);
    // if (GlobalV::MY_RANK == 0)
    // {
    //     LR_IO::write_lri_R_max_norm(Vs_in, *this->ucell_, this->out_dir + "V_R_max_norm.dat");
    //     LR_IO::write_lri_R_max_norm(Ws_in, *this->ucell_, this->out_dir + "W_R_max_norm.dat");
    // }
    // }
#ifdef __MPI
    MPI_Barrier(MPI_COMM_WORLD);
#endif
    this->mo_lri->init(Cs_in, Vs_in, Ws_in, this->exx_info.info_ri);
    malloc_trim(0);
    ModuleBase::TITLE("ESolver_BSE", "Finish LRI init");
}

template <typename T, typename TR>
void ESolver_BSE<T, TR>::read_ks_wfc()
{
    assert(this->lr_.gs.psi != nullptr);
    this->pelec->ekb.create(this->kv.get_nks(), this->lr_.dim.nbands);
    this->pelec->wg.create(this->kv.get_nks(), this->lr_.dim.nbands);
    this->eig_gw.create(this->kv.get_nks(), this->lr_.dim.nbands);

    int ncore = 0; // skip core bands
    int nbands_file = 0;
    int nk_file = 0;
    int nspin_file = 0;
    int nocc_file = 0;
    int nspin_tmp = this->inp_->nspin == 2 ? 2 : 1;
    LR_IO::parse_band_out_file(this->rpa_dir, nbands_file, nk_file, nspin_file, nocc_file);
    if (nk_file != this->lr_.dim.nk)
    {
        ModuleBase::WARNING_QUIT(
            "ESolver_BSE", "Inconsistence: The nk in `band_out` is " + std::to_string(nk_file) + ", while BSE::nk is " +
                               std::to_string(this->lr_.dim.nk));
    }
    std::vector<double> eig_gw_info;
    if (this->inp_->bse_use_fine_kgrid)
    {
        eig_gw_info = LR_IO::read_energy_qp_from_band_files(
            this->kv, this->lr_.dim.nocc[0], this->lr_.dim.nvirt[0], ncore, this->rpa_dir, this->lr_.dim.nk, nspin_tmp, nspin_file);
        LR_IO::read_librpa_eigenvectors_from_band_files<T>(
            *this->lr_.gs.psi, *this->psi_ks_global, this->rpa_dir, ncore, nbands_file, nspin_tmp, nspin_file,
            GlobalV::MY_RANK, this->lr_.gs.para_mat);
    }
    else
    {
        eig_gw_info =
            LR_IO::read_energy_qp(this->lr_.dim.nocc[0], this->lr_.dim.nvirt[0], this->rpa_dir, ncore, this->lr_.dim.nk, nspin_tmp, nspin_file);
        LR_IO::read_librpa_eigenvectors<T>(
            *this->lr_.gs.psi, *this->psi_ks_global, this->rpa_dir, ncore, nbands_file, nspin_tmp, nspin_file,
            GlobalV::MY_RANK, this->lr_.gs.para_mat);
    }
    int cbm_k(0), vbm_k(0), direct_k(0);
    for (int iks = 0; iks < this->kv.get_nks(); ++iks)
    {
        for (int ib = 0; ib < this->lr_.dim.nbands; ++ib)
        {
            this->pelec->wg(iks, ib) = eig_gw_info[iks * this->lr_.dim.nbands * 3 + ib * 3 + 0];
            this->pelec->ekb(iks, ib) = eig_gw_info[iks * this->lr_.dim.nbands * 3 + ib * 3 + 1];
            this->eig_gw(iks, ib) = eig_gw_info[iks * this->lr_.dim.nbands * 3 + ib * 3 + 2];
        }
        double cbm = this->eig_gw(iks, this->lr_.dim.nocc[0]);
        for (int ib = this->lr_.dim.nocc[0]; ib < this->lr_.dim.nbands; ++ib)
        { // in case of non-ordered bands
            double e = this->eig_gw(iks, ib);
            if (e < cbm)
            {
                cbm = e;
            }
        }
        double vbm = this->eig_gw(iks, this->lr_.dim.nocc[0] - 1);
        for (int ib = 0; ib < this->lr_.dim.nocc[0] - 1; ++ib)
        {
            double e = this->eig_gw(iks, ib);
            if (e > vbm)
            {
                vbm = e;
            }
        }
        if (iks == 0)
        {
            this->cbm_energy = cbm;
            this->vbm_energy = vbm;
            this->direct_gap = cbm - vbm;
        }
        else
        {
            if (this->cbm_energy > cbm)
            {
                this->cbm_energy = cbm;
                cbm_k = iks;
            }
            if (this->vbm_energy < vbm)
            {
                this->vbm_energy = vbm;
                vbm_k = iks;
            }
            if (this->direct_gap > cbm - vbm)
            {
                this->direct_gap = cbm - vbm;
                direct_k = iks;
            }
        }
    }
    std::cout << "VBM energy (eV): " << this->vbm_energy * ModuleBase::Ry_to_eV << " at k " << vbm_k << std::endl;
    std::cout << "CBM energy (eV): " << this->cbm_energy * ModuleBase::Ry_to_eV << " at k " << cbm_k << std::endl;
    std::cout << "Indirect gap (eV): " << (this->cbm_energy - this->vbm_energy) * ModuleBase::Ry_to_eV << std::endl;
    std::cout << "Direct gap (eV): " << this->direct_gap * ModuleBase::Ry_to_eV << " at k " << direct_k << std::endl;

    this->lr_.gs.eig = std::move(this->pelec->ekb);
}

template <typename T, typename TR>
void ESolver_BSE<T, TR>::init_pot(const Charge &chg_gs)
{
    using ST = LR::PotHxcLR::SpinType;
    switch (this->lr_.dim.nspin)
    {
    case 1:
    case 2:
    {
        const Parallel_Grid& grid = this->pgrid();
        const std::shared_ptr<const LR::KernelXC> kernel = LR::build_xc_kernel(
            this->xc_kernel, *this->pw_rho, *this->ucell_, chg_gs, grid, this->lr_.dim.nspin, false, LR::KernelXC::NoGxc,
            this->inp_->lr_init_xc_kernel);
        // BSE multiplies its bare Coulomb matrix by the singlet factor in HamiltBSE.
        // S1_gs has weight one; S1 would apply that factor a second time on the grid path.
        this->lr_.pot.pot[0] =
            std::make_shared<LR::PotHxcLR>(kernel, *this->pw_rho, *this->ucell_, chg_gs.nrxx, this->lr_.dim.nspin, ST::S1_gs);
        break;
    }
    // case 2:
    //     this->lr_.pot.pot[0] = std::make_shared<PotHxcLR>(xc_kernel, *this->pw_rho, ucell, chg_gs, pgrid(), openshell ?
    //     ST::S2_updown : ST::S2_singlet, this->inp_->lr_init_xc_kernel); this->lr_.pot.pot[1] =
    //     std::make_shared<PotHxcLR>(xc_kernel, *this->pw_rho, ucell, chg_gs, pgrid(), openshell ? ST::S2_updown :
    //     ST::S2_triplet, this->inp_->lr_init_xc_kernel); break;
    default:
        throw std::invalid_argument("ESolver_BSE: nspin must be 1 or 2");
    }
}

template <typename T, typename TR>
void ESolver_BSE<T, TR>::allocate_eigen_infos()
{
    ModuleBase::TITLE("ESolver_BSE", "allocate_eigen_infos");

    for (int is = 0; is < this->lr_.dim.nspin; ++is)
    {
        Parallel_Blkcyclic px;
        LR_Util::setup_2d_division(
            px, /*nb2d=*/1, this->lr_.dim.nvirt[is], this->lr_.dim.nocc[is]
#ifdef __MPI
            ,
            this->lr_.amp.para_c.ictxt()
#endif
        );
        this->lr_.amp.para_x.emplace_back(std::move(px));
    }
    this->lr_.amp.nloc =
        this->lr_.dim.nk * (this->lr_.dim.openshell ? this->lr_.amp.para_x[0].size() + this->lr_.amp.para_x[1].size() : this->lr_.amp.para_x[0].size());

    int n_spin_types = this->inp_->bse_spin_types.size();
    if (this->inp_->bse_tda == "both" || this->inp_->bse_tda == "tda")
    {
        BSE_Util::print_mem_estimate(
            "TDA BSE eigen states", n_spin_types * static_cast<std::size_t>(this->lr_.dim.nstates) * (1 + this->lr_.amp.nloc),
            sizeof(T));
        this->tda_ene.resize(n_spin_types * this->lr_.dim.nstates);
        this->lr_.amp.x.resize(n_spin_types, LR_Util::newTensor<T>({this->lr_.dim.nstates, this->lr_.amp.nloc}));
        for (ct::Tensor &x : this->lr_.amp.x)
        {
            x.zero();
        }
    }
    if (this->inp_->bse_tda == "both" || this->inp_->bse_tda == "full")
    {
        BSE_Util::print_mem_estimate(
            "full BSE eigen states",
            n_spin_types * static_cast<std::size_t>(this->lr_.dim.nstates) * (1 + 2 * this->lr_.amp.nloc), sizeof(T));
        this->full_ene.resize(n_spin_types * this->lr_.dim.nstates);
        this->full_X.resize(n_spin_types, LR_Util::newTensor<T>({this->lr_.dim.nstates, this->lr_.amp.nloc}));
        this->full_Y.resize(n_spin_types, LR_Util::newTensor<T>({this->lr_.dim.nstates, this->lr_.amp.nloc}));
        for (ct::Tensor &x : this->full_X)
        {
            x.zero();
        }
        for (ct::Tensor& y : this->full_Y)
        {
            y.zero();
        }
    }
}

template class ESolver_BSE<double, double>;
template class ESolver_BSE<std::complex<double>, double>;
} // namespace ModuleESolver
