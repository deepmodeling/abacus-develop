#ifndef INPUT_PARAMETER_H
#define INPUT_PARAMETER_H
#include "md_parameter.h"
#include "source_base/vector3.h"

#include <cmath>
#include <string>
#include <vector>

// It stores all input parameters both defined in INPUT file and not defined in
// INPUT file
struct Input_para
{
    // ---------------------------------------------------------------
    // --------------       INPUT  Parameters         ----------------
    // ---------------------------------------------------------------
    // ==============   #Parameters (1.System)  =====================
    std::string suffix = "ABACUS";      ///< suffix of out put dir
    int ntype = 0;                      ///< number of atom types
    std::string calculation = "scf";    ///< "scf" : self consistent calculation.
                                        ///< "nscf" : non-self consistent calculation.
                                        ///< "relax" : cell relaxations
    bool socket_driver = false;         ///< run ABACUS as an i-PI socket client
    std::string esolver_type = "ksdft"; ///< the energy solver: ksdft, sdft, ofdft, tddft, lj, dp, nep, snap
    /* symmetry level:
      -1, no symmetry at all;
      0, only basic time reversal would be considered;
      1, point group symmetry would be considered*/
    std::string symmetry = "default";
    double symmetry_prec = 1.0e-6;                ///< LiuXh add 2021-08-12, accuracy for symmetry
    bool symmetry_autoclose = true;               ///< whether to close symmetry automatically
                                                  ///< when error occurs in symmetry analysis
    bool cal_force = false;                       ///< calculate the force
    bool cal_stress = false;                      ///< calculate the stress
    int kpar = 1;                                 ///< ecch pool is for one k point
    int bndpar = 1;                               ///< parallel for stochastic/deterministic bands
    std::string latname = "user_defined_lattice"; ///< lattice name
    std::string assume_isolated = "none";         ///< isolated-system correction
    int isolated_2d_axis = 2;                     ///< open lattice vector for PCC and MT slabs
    double ecutwfc = 0;                           ///< energy cutoff for wavefunctions
    double ecutrho = 0;                           ///< energy cutoff for charge/potential

    int nx = 0, ny = 0, nz = 0;    ///< three dimension of FFT wavefunc
    int ndx = 0, ndy = 0, ndz = 0; ///< three dimension of FFT smooth charge density

    double cell_factor = 1.2;              ///< LiuXh add 20180619
    double erf_ecut = 0;                   ///< the value of the constant energy cutoff
    double erf_height = 0;                 ///< the height of the energy step for reciprocal vectors
    double erf_sigma = 0.1;                ///< the width of the energy step for reciprocal vectors
    int fft_mode = 0;                      ///< fftw mode 0: estimate, 1: measure, 2: patient, 3: exhaustive
    std::string init_wfc = "atomic";       ///< "file", "atomic", "random", etc.
    std::string init_wfc_file_format = ""; ///< normalized file format: "txt" or "binary"
    int pw_seed = 0;                       ///< random seed for initializing wave functions
    std::string init_chg = "atomic";       ///< initial charge density source
    std::string init_exx = "none";         ///< "none","file": read Hexx(R) and E_exx from read_file_dir
    bool dm_to_rho = false;                ///< read density matrix from npz format and calculate charge density
    std::string chg_extrap = "default";    ///< xiaohui modify 2015-02-01
    bool init_vel = false;                 ///< read velocity from STRU or not  liuyu 2021-07-14

    std::string input_file = "INPUT";          ///< input file name
    std::string stru_file = "STRU";            ///< file contains atomic positions --
    std::vector<int> cell_replica = {1, 1, 1}; ///< replicate the input STRU along its lattice vectors
                                               ///< xiaohui modify 2015-02-01
    std::string kpoint_file = "KPT";           ///< file contains k-points -- xiaohui modify 2015-02-01
    std::string pseudo_dir = "";               ///< directory of pseudopotential
    std::string orbital_dir = "";              ///< directory of orbital file
    std::string read_file_dir = "auto";        ///< directory of files for reading
    std::string wannier_card = "none";              ///< input card for wannier functions.
    int mem_saver = 0;                              ///< 1: save psi when nscf calculation.
    int diago_proc = 0;                             ///< the number of procs used to diag. mohan add 2012-01-13
    int nbspline = -1;                              ///< the order of B-spline basis(>=0) if it is -1 (default)
    std::vector<double> kspacing = {0.0, 0.0, 0.0}; ///< kspacing for k-point generation
    std::vector<double> koffset = {0.0, 0.0, 0.0};  ///< koffset for kspacing-generated k-point mesh
    std::string kmesh_type = "gamma";               ///< k-point mesh type for kspacing-generated k-point mesh: gamma or mp
    double min_dist_coef = 0.2;                     ///< allowed minimum distance between two atoms

    std::string device = "cpu";
    std::string precision = "double";
    std::string gint_precision = "double";
    bool timer_enable_nvtx = false;

    // ==============   #Parameters (2.Electronic structure) ===========================
    std::string ks_solver = "default"; ///< xiaohui add 2013-09-01
    double lcao_sk_cut = 0.0; ///< relative cutoff for AO overlap eigenvalues
    std::string basis_type = "pw";     ///< xiaohui add 2013-09-01, for structural adjustment
    int nbands = 0;                    ///< number of bands
    double nelec = 0.0;                ///< total number of electrons
    double nelec_delta = 0.0;          ///< change in the number of total electrons
    double nupdown = 0.0;
    std::string dft_functional = "default"; ///< input DFT functional.
    std::string device_xc = "cpu"; ///< Device for Libxc LDA/GGA potential evaluation.
    int gga_grad = 0; ///< Noncollinear GGA: 0 original, 1 local axis, 2 regularized mapped-density LCA.
    double xc_temperature = 0.0;            ///< only relevant if finite temperature functional is used
    double pseudo_rcut = 15.0;              ///< cut-off radius for calculating msh
    bool pseudo_mesh = false;               ///< 0: use msh to normalize radial wave functions; 1:
                                            ///< use mesh, which is used in QE.
    int nspin = 1;                          ///< LDA ; LSDA ; non-linear spin
    int pw_diag_nmax = 50;
    /// Initial PW diagonalization threshold for cg, dav, dav_subspace,
    /// bpcg, ppcg and lobpcg; updated during SCF.
    double pw_diag_thr = 0.01;
    bool diago_smooth_ethr = false; ///< smooth ethr for iter methods
    int ppcg_rr_step = 1;           ///< full PPCG Rayleigh-Ritz interval
    int pw_diag_ndim = 4;           ///< dimension of workspace for Davidson diagonalization
    std::string lobpcg_locking = "hard"; ///< hard freezes converged vectors; soft keeps them in RR
    int diago_cg_prec = 1;          ///< mohan add 2012-03-31
    int diag_subspace = 0;          // 0: Lapack, 1: elpa, 2: scalapack
    bool use_k_continuity = false;  ///< whether to use k-point continuity for initializing wave functions

    std::string smearing_method = "gauss"; ///< "gauss",
                                           ///< "mp","methfessel-paxton"
                                           ///< "mv","marzari-vanderbilt","cold"
                                           ///< "fd","fermi-dirac"
    double smearing_sigma = 0.015;         ///<

    std::string mixing_mode = "broyden"; ///< "plain","broyden",...
    double mixing_beta = -1.0;           ///< 0 : no_mixing
    int mixing_ndim = 8;                 ///< used in Broyden method
    double mixing_restart = 0.0;         ///< mixing will restart once if drho is
                                         ///< smaller than mixing_restart
    double mixing_gg0 = 1.0;             ///< used in kerker method
    double mixing_beta_mag = -10.0;
    double mixing_gg0_mag = 0.0;
    double mixing_gg0_min = 0.1;
    double mixing_angle = -10.0;
    bool mixing_tau = false;  ///< whether to mix tau in mgga
    bool mixing_dftu = false; ///< whether to mix occ_mat in DFT+U
    bool mixing_dmr = false;  ///< whether to mix real space density matrix

    bool gamma_only = false;   ///< for plane wave.
    int scf_nmax = 100;        ///< number of max elec iter
    double scf_thr = -1.0;     ///< \sum |rhog_out - rhog_in |^2
    double scf_ene_thr = -1.0; ///< energy threshold for scf convergence, in eV
    int scf_thr_type = -1;     ///< type of the criterion of scf_thr, 1: reci drho, 2: real drho
                               //    bool final_scf = false;    ///< whether to do final scf
    bool scf_os_stop = false;  ///< whether to stop scf when oscillation is detected
    double scf_os_thr = -0.01; ///< drho threshold for oscillation
    int scf_os_ndim = 0;       ///< number of old iterations used for oscillation detection
    int sc_os_ndim = 5;        ///< number of old iterations used for oscillation detection in Spin-Constrained DFT

    bool lspinorb = false;   ///< consider the spin-orbit interaction
    bool noncolin = false;   ///< using non-collinear-spin
    double soc_lambda = 1.0; ///< The fraction of averaged SOC pseudopotential
                             ///< is given by (1-soc_lambda)
    int dfthalf_type = 0;    ///< DFT-1/2 type, 0:off, 1:shell DFT-1/2

    // ==============   #Parameters (3.LCAO) ===========================
    int nb2d = 0;                              ///< matrix 2d division.
    int lmaxmax = 2;                           ///< maximum of l channels used
    double lcao_ecut = 0.0;                    ///< ecut of two center integral
    double lcao_dk = 0.01;                     ///< delta k used in two center integral
    double lcao_dr = 0.01;                     ///< dr used in two center integral
    double lcao_rmax = 30.0;                   ///< rmax(a.u.) to make table.
    double search_radius = -1.0;               ///< 11.1
    int bx = 0, by = 0, bz = 0;                ///< big mesh ball. 0: auto set bx/by/bz
    int elpa_num_thread = -1;                  ///< Number of threads need to use in elpa
    int nstream = 4;                           ///< Number of streams in CUDA as per input data
    std::string bessel_nao_ecut = "default";   ///< energy cutoff for spherical bessel functions(Ry)
    double bessel_nao_tolerence = 1e-12;       ///< tolerance for spherical bessel root
    std::vector<double> bessel_nao_rcuts = {}; ///< No specific values provided for bessel_nao_rcuts
    bool bessel_nao_smooth = true;             ///< spherical bessel smooth or not
    double bessel_nao_sigma = 0.1;             ///< spherical bessel smearing_sigma
    // ==========================================================
    //  spherical bessel  Peize Lin added on 2022-12-15
    // ==========================================================
    //  the following are used when generating orb_matrix.dat
    //  int		bessel_nao_lmax;		///< lmax used in descriptor

    // ==============   #Parameters (4.Relaxation) ===========================
    std::string relax_method = "cg"; ///< geometry optimization method

    bool uses_simultaneous_relaxation() const { return relax_method == "cg"; }
    bool relax = false; ///< allow relaxation along the specific direction
    double relax_scale_force = 0.5;
    int relax_nmax = -1;       ///< number of max ionic iter
    double relax_cg_thr = 0.5; ///< threshold when cg to bfgs, pengfei add 2011-08-15
    double force_thr = -1;     ///< threshold of force in unit (Ry/Bohr)
    double force_thr_ev = -1;  ///< threshold of force in unit (eV/Angstrom)
    double force_zero_out = 0; ///< invalid force threshold, mohan add 2011-04-17
    double stress_thr = 0.5;   ///< Pengfei Li 2017-11-01 ///<LiuXh update 20180515
    double press1 = 0;
    double press2 = 0;
    double press3 = 0;
    double relax_bfgs_w1 = 0.01;     ///< wolfe condition 1
    double relax_bfgs_w2 = 0.5;      ///< wolfe condition 2
    double relax_bfgs_rmax = 0.2;    ///< trust radius max
    double relax_bfgs_rmin = 1e-05;  ///< trust radius min
    double relax_bfgs_init = 0.5;    ///< initial move
    std::string fixed_axes = "None"; ///< which axes are fixed
    bool fixed_ibrav = false;        ///< whether to keep type of lattice; must be used
                                     ///< along with latname
    bool fixed_atoms = false;        ///< whether to fix atoms during vc-relax

    // ==============   #Parameters (5.Molecular dynamics) ===========================
    MD_para mdp;
    // FIXME(liuyu): ref_cell_factor is currently DISABLED. Setting any
    // non-1.0 value triggers WARNING_QUIT in read_input_md.cpp.
    // The reference-cell mechanism has design problems: when
    // ref_cell_factor > 1, PW_Basis::lat0/tpiba/G/GGT/omega hold
    // reference-cell values, but external code (sum_rho, get_local_pp_energy,
    // cal_delta_escf, makov_payne, wfc IO, DFPT, OFDFT) reads them as
    // physical-cell quantities, producing wrong results in variable-cell
    // (NPT) calculations. To re-enable, PW_Basis must be refactored to
    // separate reference-cell grid (FFT dims nx/ny/nz) from physical-cell
    // lattice quantities (lat0/tpiba/G/GGT/omega).
    double ref_cell_factor = 1;         ///< construct a reference cell bigger than the
                                        ///< initial cell liuyu 2023-03-21
    std::vector<int> cal_syns = {0, 8}; ///< calculate asynchronous S matrix to output {enable, precision}
    double dmax = 0.01;                 ///< maximum displacement of all atoms in one step (bohr)

    // ==============   #Parameters (6.OFDFT) ===========================
    // OFDFT  sunliang added on 2022-05-05
    std::string of_kinetic = "wt";  ///< Kinetic energy functional, such as TF, VW, WT, TF+
    std::string of_method = "tn";   ///< optimization method, include cg1, cg2, tn (default), bfgs
    std::string of_conv = "energy"; ///< select the convergence criterion,
                                    ///< potential, energy (default), or both
    double of_tole = 1e-06;         ///< tolerance of the energy change (in Ry) for
                                    ///< determining the convergence, default=2e-6 Ry
    double of_tolp = 1e-05;         ///< tolerance of potential for determining the
                                    ///< convergence, default=1e-5 in a.u.
    double of_tf_weight = 1.0;      ///< weight of TF KEDF
    double of_vw_weight = 1.0;      ///< weight of vW KEDF
    double of_wt_alpha = 5. / 6.;   ///< parameter alpha of WT KEDF
    double of_wt_beta = 5. / 6.;    ///< parameter beta of WT KEDF
    double of_extwt_kappa = 1.0 / (2.0 * std::pow(4. / 3., 1. / 3.) - 1.0);
    ///< parameter kappa of EXT-WT KEDF
    double of_wt_rho0 = 0.0;                     ///< set the average density of system, in Bohr^-3
    bool of_hold_rho0 = false;                   ///< If set to 1, the rho0 will be fixed even if the volume of
                                                 ///< system has changed, it will be set to 1 automatically if
                                                 ///< of_wt_rho0 is not zero.
    double of_lkt_a = 1.3;                       ///< parameter a of LKT KEDF
    bool of_full_pw = true;                      ///< If set to 1, ecut will be ignored while collecting
                                                 ///< planewaves, so that all planewaves will be used.
    int of_full_pw_dim = 0;                      ///< If of_full_pw = 1, the dimension of FFT will be restricted to
                                                 ///< be (0) either odd or even; (1) odd only; (2) even only.
    bool of_read_kernel = false;                 ///< If set to 1, the kernel of WT KEDF will be
                                                 ///< filled from file of_kernel_file, not from
                                                 ///< formula. Only usable for WT KEDF.
    std::string of_kernel_file = "WTkernel.txt"; ///< The name of WT kernel file.
    double of_xwm_kappa = 0.0;                   ///< The parameter kappa of XWM KEDF
    double of_xwm_rho_ref = 0.0;                 ///< The reference density of XWM KEDF

    // ML KEDF, sunliang added on 2022-11-07
    bool of_ml_gene_data = false; ///< Generate training data or not
    // device
    std::string of_ml_device = "cpu"; ///< Run NN on GPU or CPU
    int of_ml_feg = 0;                ///< The Free Electron Gas limit: 0: no, 3: yes
    // kernel
    int of_ml_nkernel = 1;               ///< Number of kernels
    std::vector<int> of_ml_kernel = {1}; ///< Type of kernel, 1 for wt, 2 for yukawa, and 3 for TKK
    std::vector<double> of_ml_kernel_scaling = {
        1.0}; ///< Scaling parameter of kernel, w(r-r') = lambda^3 * w(lambda (r-r')), lambda = 1/scaling
    std::vector<double> of_ml_yukawa_alpha = {1.0};        ///< Parameter alpha of yukawa kernel
    std::vector<std::string> of_ml_kernel_file = {"none"}; ///< The file of TKK
    // semi-local descriptors
    bool of_ml_gamma = false; ///< Descriptor: gamma = (rho / rho0)^(1/3)
    bool of_ml_p = false;     ///< Descriptor: p = |nabla rho|^2 / [2 (3 pi^2)^(1/3) rho^(4/3)]^2
    bool of_ml_q = false;     ///< Descriptor: q = nabla^2 rho / [4 (3 pi^2)^(2/3) rho^(5/3)]
    bool of_ml_tanhp = false; ///< Descriptor: tanhp = tanh(chi_p * p)
    bool of_ml_tanhq = false; ///< Descriptor: tanhq = tanh(chi_q * q)
    double of_ml_chi_p = 1.0; ///< Hyperparameter: tanhp = tanh(chi_p * p)
    double of_ml_chi_q = 1.0; ///< Hyperparameter: tanhq = tanh(chi_q * q)
    // non-local descriptors
    // of_ml_gammanl should be a vector of bool, but here we use a vector of int for convinience
    std::vector<int> of_ml_gammanl = {0};      ///< Descriptor: gammanl = int{gamma(r') * w(r-r') dr'}
    std::vector<int> of_ml_pnl = {0};          ///< Descriptor: pnl = int{p(r') * w(r-r') dr'}
    std::vector<int> of_ml_qnl = {0};          ///< Descriptor: qnl = int{q(r') * w(r-r') dr'}
    std::vector<int> of_ml_xi = {0};           ///< Descriptor: xi = int{rho(r')^(1/3) * w(r-r') dr'} / rho^(1/3)
    std::vector<int> of_ml_tanhxi = {0};       ///< Descriptor: tanhxi = tanh(chi_xi * xi)
    std::vector<int> of_ml_tanhxi_nl = {0};    ///< Descriptor: tanhxi_nl = int{tanhxi(r') * w(r-r') dr'}
    std::vector<int> of_ml_tanh_pnl = {0};     ///< Descriptor: tanh_pnl = tanh(chi_pnl * pnl)
    std::vector<int> of_ml_tanh_qnl = {0};     ///< Descriptor: tanh_qnl = tanh(chi_qnl * qnl)
    std::vector<int> of_ml_tanhp_nl = {0};     ///< Descriptor: tanhp_nl = int{tanhp(r') * w(r-r') dr'}
    std::vector<int> of_ml_tanhq_nl = {0};     ///< Descriptor: tanhq_nl = int{tanhq(r') * w(r-r') dr'}
    std::vector<double> of_ml_chi_xi = {1.0};  ///< Hyperparameter: tanhpxi = tanh(chi_xi * xi)
    std::vector<double> of_ml_chi_pnl = {1.0}; ///< Hyperparameter: tanh_pnl = tanh(chi_pnl * pnl)
    std::vector<double> of_ml_chi_qnl = {1.0}; ///< Hyperparameter: tanh_qnl = tanh(chi_qnl * qnl)
    bool of_ml_local_test = false;             ///< Test: read in the density, and output the F and Pauli potential

    // ==============   #Parameters (7.stochastic DFT) ===========================
    int method_sto = 2;        ///< different methods for sdft, 1: slow, less memory 2:
                               ///< fast, more memory
    int npart_sto = 1;         ///< for method_sto = 2, reduce memory
    int nbands_sto = 256;      ///< number of stochastic bands //qianrui 2021-2-5
    int nche_sto = 100;        ///< number of orders for Chebyshev expansion in
                               ///< stochastic DFT ///<qinarui 2021-2-5
    double emin_sto = 0;       ///< Emin to normalize H
    double emax_sto = 0;       ///< Emax to normalize H
    int seed_sto = 0;          ///< random seed for sDFT
    double initsto_ecut = 0.0; ///< maximum ecut to init stochastic bands
    int initsto_freq = 0;      ///< frequency to init stochastic orbitals when running md
    bool ml_exx = false;       ///< use ML EXX or not

    // ==============   #Parameters (8.DeepKS) ===========================
    //==========================================================
    // DeepKS -- added by caoyu and mohan
    //==========================================================
    int deepks_out_labels = 0;                    ///< (need libnpy) prints energy and force labels and
                                                  ///< descriptors for training, wenfei 2022-1-12
    int deepks_out_freq_elec = 0;                 ///< (need libnpy) frequency of electronic iteration to output
                                                  ///< descriptors and labels, default is 0, which means no output until convergence
    int deepks_out_freq_exx = 0;                  ///< (need libnpy and libtorch) EXX outer-loop label frequency
    bool deepks_pair = false; ///< (need libnpy and libtorch) same-density paired labels, requires deepks_out_labels=1
    bool deepks_pair_fixed_dm = false; ///< (need libnpy and libtorch) evaluate paired labels from native DM(k) files
    std::string deepks_pair_base = "none";        ///< (need libnpy and libtorch) base functional for paired labels
    std::string deepks_pair_target = "none";      ///< (need libnpy and libtorch) target functional for paired labels
    bool deepks_scf = false;                      ///< (need libnpy and libtorch) if set to true, a trained model
                                                  ///< would be needed to calculate V_delta and F_delta
    int deepks_bandgap = 0;                       ///< for bandgap label. QO added 2021-12-15
    std::vector<int> deepks_band_range = {-1, 0}; ///< the range of bands to calculate bandgap
    int deepks_v_delta = 0;                       ///< for v_delta label. xuan added
    bool deepks_grad = false;                     ///< (need libnpy and libtorch) output descriptor-gradient label intermediates for DeePKS training
    bool deepks_equiv = false;                    ///< whether to use equivariant version of DeePKS
    bool deepks_out_unittest = false;             ///< if set to true, prints intermediate quantities that shall
                                                  ///< be used for making unit test
    std::string deepks_model = "None";            ///< needed when deepks_scf=1

    int bessel_descriptor_lmax = 2;                 ///< lmax used in descriptor
    std::string bessel_descriptor_ecut = "default"; ///< energy cutoff for spherical bessel functions(Ry)
    double bessel_descriptor_tolerence = 1e-12;     ///< tolerance for spherical bessel root
    double bessel_descriptor_rcut = 6.0;            ///< radial cutoff for spherical bessel functions(a.u.)
    bool bessel_descriptor_smooth = true;           ///< spherical bessel smooth or not
    double bessel_descriptor_sigma = 0.1;           ///< spherical bessel smearing_sigma

    // ==============   #Parameters (9.rt-tddft) ===========================
    double td_dt = -1.0;                         ///< time step for propagation
    int td_max_halvings = 0;                     ///< Maximum depth of PW real-time interval bisection; zero disables retries.
    int td_scf_nmax = 100;                       ///< SCF limit per real-time propagation attempt, independent of initial-state SCF.
    int estep_per_md = 1;                        ///< number of electronic steps per MD step
    std::string lin_solver = "gmres";            ///< linear solver for real-time propagation
    std::string td_orthonormal = "cholesky";     ///< Orthonormalization for PW real-time propagation.
    bool td_out_stat = false;                    ///< Output PW real-time conservation diagnostics.
    std::string td_out_mag = "voronoi";          ///< RT-TDDFT spinor magnetic moment partition.
    bool td_out_torque = false;                  ///< Output XC and SOC spin angular momentum torques.
    bool td_out_spincur = false;                 ///< Output the macroscopic spin angular momentum current.
    int lin_gmres_restart = 20;                  ///< Maximum Arnoldi steps per GMRES cycle.
    bool td_cn_init = true;                      ///< CN subspace initial guess and residual reuse.
    bool lin_reconstruct = true;                 ///< Explicit GMRES residual reconstruction with periodic audits.
    std::string lin_precond = "kinetic_recycle"; ///< right preconditioner for PW propagation
    double lin_thr = 0.0;                        ///< zero selects the precision-dependent tolerance
    int lin_maxiter = 500;                       ///< maximum iterations per linear solve
    double td_force_dt = 0.02;                   ///<"fs"
    bool td_vext = false;                        ///< add extern potential or not
    int td_vg_nl = 2;                            ///< Nonlocal electromagnetic coupling in PW velocity gauge.
    bool td_nl_motion = true;                    ///< Include atomic velocity phases in PW nonlocal projectors.
    // std::string td_vext_dire = "1";   ///< vext direction
    std::vector<int> td_vext_dire = {1}; ///< vector of vext direction

    bool init_vecpot = false;              ///< initialize the vector potential, though file or integral
    double td_print_eij = -1.0;            ///< threshold to output Eij elements
    int td_edm = 0;                        ///< 0: new edm method   1: old edm method
    int propagator = 0;                    ///< method of propagator
    std::string td_exp_method = "lanczos"; ///< PW ETRS exponential backend.
    int td_exp_order = 4; ///< Fixed Taylor polynomial order.
    double td_exp_thr = 0.0; ///< Zero selects the precision-dependent exponential tolerance.
    int td_exp_krylov_dim = 32; ///< Maximum Lanczos dimension before frozen-operator subdivision.
    int td_stype = 0;                ///< 0 length, 1 velocity, 2 hybrid, 3 periodic Gaussian dipoles
    std::vector<double> td_efield_amp = {0.25}; ///< Electric-field scales in td_ttype order (V/Angstrom).
    std::vector<double> td_dipole_moment;       ///< Signed source moments in td_ttype order (e*Bohr).
    std::vector<double> td_dipole_position;  ///< Cartesian triplets (Bohr), in dipole occurrence order.
    std::vector<double> td_dipole_width;     ///< Gaussian standard deviation (Bohr) for each dipole.
    std::vector<int> td_ttype = {0}; ///< type of time domain
    ///<  0  Gauss type function.
    ///<  1  trapezoid type function.
    ///<  2  Trigonometric functions, sin^2.
    ///<  3  heaviside function.
    ///<  4  supersine function.
    int td_tstart = 1;
    int td_tend = 1000;

    ///< space domain parameters
    ///< length gauge
    double td_lcut1 = 0.0;
    double td_lcut2 = 1.0;

    ///< time domain parameters
    ///< Gauss
    std::vector<double> td_gauss_freq = {22.13}; ///< time(fs)^-1
    std::vector<double> td_gauss_phase = {0.0};
    std::vector<double> td_gauss_sigma = {30.0}; ///< time(fs)
    std::vector<double> td_gauss_t0 = {100.0};

    ///< trapezoid
    std::vector<double> td_trape_freq = {1.60}; ///< time(fs)^-1
    std::vector<double> td_trape_phase = {0.0};
    std::vector<double> td_trape_t1 = {1875.0};
    std::vector<double> td_trape_t2 = {5625.0};
    std::vector<double> td_trape_t3 = {7500.0};

    // Trigonometric
    std::vector<double> td_trigo_freq1 = {1.164656}; // time(fs)^-1
    std::vector<double> td_trigo_freq2 = {0.029116}; // time(fs)^-1
    std::vector<double> td_trigo_phase1 = {0.0};
    std::vector<double> td_trigo_phase2 = {0.0};

    // Heaviside
    std::vector<double> td_heavi_t0 = {100.0};

    // Supersine
    std::vector<double> td_supsine_freq = {0.18737028625}; ///< time(fs)^-1
    std::vector<double> td_supsine_phase = {0.0};          ///< rad
    std::vector<double> td_supsine_sigma = {0.75};
    std::vector<int> td_supsine_tstart = {1};
    std::vector<int> td_supsine_tend = {1000};

    bool ocp = false;
    std::vector<double> ocp_kb = {}; ///< OCP kb values

    // ==============   #Parameters (10.lr-tddft) ===========================
    std::vector<int> lr_nac_pairs;                   ///< Optional pairs with S0=0 and LR roots counted from one.
    std::string lr_nac_spin = "singlet";             ///< Closed-shell spin manifold for NAC output.
    int lr_nstates = 1;                              ///< the number of 2-particle states to be solved
    int lr_target_state = 0;                         ///< which excited state the geometry relaxation follows (0-based)
    std::string lr_target_spin = "singlet";          ///< nspin=1 LR channel, or relaxation target at nspin=2: singlet / triplet / updown
    double lr_degen_thr = 0.0; ///< Maximum multiplet energy spread in Ry. Zero disables grouping.
    std::string lr_degen_mode = "state";       ///< what a relaxation follows when the target state sits in a degenerate multiplet: state / average
    std::string lr_grad_solver = "cg";               ///< the linear solver of the Z-vector equation for LR-TDDFT gradients: cg / lapack / scalapack / scalapack_chol / elpa
    double lr_grad_thr = 1e-6;                       ///< NAC CG residual tolerance in Ry.
    int lr_grad_maxiter = 100;                       ///< Maximum NAC CG iterations.
    std::vector<std::string> lr_init_xc_kernel = {}; ///< The method to initalize the xc kernel
    int nocc = -1;                                   ///< the number of occupied orbitals to form the 2-particle basis
    int nvirt = 1;                              ///< the number of virtual orbitals to form the 2-particle basis (nocc + nvirt <= nbands)
    std::string xc_kernel = "LDA";              ///< exchange correlation (XC) kernel for LR-TDDFT
    std::string lr_solver = "dav";              ///< the eigensolver for LR-TDDFT
    double lr_thr = 1e-2;                       ///< convergence threshold of the LR-TDDFT eigensolver
    bool out_wfc_lr = false;                    ///< whether to output the eigenvectors (excitation amplitudes) in the particle-hole basis
    bool lr_unrestricted = false;               ///< whether to use the unrestricted construction for LR-TDDFT
    std::vector<double> abs_wavelen_range = {}; ///< the range of wavelength(nm) to output the absorption spectrum
    double abs_broadening = 0.01;               ///< the broadening (eta) for LR-TDDFT absorption spectrum
    std::string abs_gauge = "velocity";         ///< optical gauge: length, velocity, or none to skip the spectrum
    std::string ri_hartree_benchmark = "none"; ///< LR RI Hartree benchmark with FHI-aims or ABACUS input.
    std::vector<int> aims_nbasis = {};          ///< the number of basis functions for each atom type used in FHI-aims (for benchmark)
    std::string bse_tda = "tda";                ///< TDA type can be: "tda", "full", "both"
    std::vector<std::string> bse_spin_types = {"singlet", "triplet"}; ///< spin types for close-shell case to be calculated
    bool bse_mem_save = false;                                        ///< whether to save memory by adding V and W to BSE matrix directly
    bool bse_ri_hartree = true;                                       ///< whether to use RI approximation for Hartree term in BSE
    int bse_use_fine_kgrid = 0;          ///< 0: coarse k-grid; 1: uniform fine k-grid; 2: non-uniform fine k-grid
    int bse_q_approx_mode = 0;           ///< q→kpair mapping mode: 0=exact, 1=coarse q grid, 2=mixed, 3=truncate
    double bse_q_approx_threshold = 0.1; ///< threshold radius (in unit of 2*pi/lat0) for exact q in mode 2, or |q| truncation in mode 3
    bool out_bse_ab = false;             ///< whether to output the AB matrix to file
    int bse_continue = 0;                ///< which step to continue from previous BSE calculation
                                         ///< 0: new; 1: continue from A_V; 2: A_V and A_W; 3: A_V, A_W and B_V; 4: A_V, A_W, B_V and B_W
    int plot_istate = 0;                 ///< the index of excited state to be plotted (starting from 0)
    std::string exciton_plot_type = "average"; ///< exciton density plot type: "average" or "conditional"
    std::string exciton_plot_format = "cube";  ///< average: "cube", "slice", or "both"; conditional: "slice"
    std::vector<double> exciton_fixed_coordinate = {
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0};                     ///< fixed hole and electron coordinates (Bohr): hx hy hz ex ey ez
    std::string exciton_slice_plane = "ab";                ///< cross-section plane for conditional density: "ab", "bc", "ca"
    double exciton_slice_pos = 0.0;                        ///< offset along perpendicular direction (Bohr) for slice
    int exciton_slice_npoints = 200;                       ///< grid points per dimension for slice
    std::vector<int> exciton_slice_range = {-1, 2, -1, 2}; ///< cell range: ustart uend vstart vend

    // ==============   #Parameters (10b.dfpt) ===========================
    std::vector<int> dfpt_qmesh = {1, 1, 1}; ///< Monkhorst-Pack q mesh for DFPT (gamma-centered)
    std::string dfpt_qfile = "";              ///< file containing the DFPT q-point list; empty means dfpt_qmesh
    bool dfpt_compute_q0 = false;             ///< compute epsilon_inf and Born effective charges at q = 0
    bool dfpt_loto = false;                   ///< apply the LO-TO nonanalytic correction at q = 0
    bool dfpt_out_dyn = false;                ///< write the raw (pre-ASR, pre-LO-TO) dynamical matrix in QE dyn format
    double dfpt_conv_thr = 1.0e-8;            ///< convergence threshold of the DFPT first-order density
    int dfpt_max_iter = 100;                  ///< max iterations of the DFPT first-order density mixing
    double dfpt_lin_conv_thr = -1.0;          ///< Sternheimer linear-solver threshold; <=0 inherits dfpt_conv_thr
    int dfpt_lin_max_iter = 0;                ///< Sternheimer linear-solver iteration cap; <=0 inherits dfpt_max_iter
    double dfpt_mix_beta = 0.4;               ///< mixing coefficient of the DFPT first-order density
    std::string dfpt_asr = "no";              ///< acoustic sum rule on the Gamma dynamical matrix: no | simple | crystal
    std::string dfpt_mix_type = "v_sc_broyden"; ///< mixing scheme: rho_plain | rho_kerker | rho_broyden | v_sc_plain | v_sc_broyden
    double dfpt_kerker_a2 = 1.0;                ///< Kerker screening parameter a^2 in 1/lat0^2 (kerker only)
    int dfpt_broyden_ndim = 8;                  ///< Broyden history depth (broyden variants)

    // ==============   #Parameters (11.Output) ===========================
    std::vector<int> out_stru = {1, 1};       ///< output mode and optional MD structure-frame cadence
    int out_freq_elec = 0;                    ///< the frequency of electronic iter to output charge and wavefunction
    int out_freq_ion = 0;                     ///< the frequency ( >= 0 ) of ionic step to output charge density;
                                              ///< 0: output only when ion steps are finished
    int out_freq_td_compat = 0;               ///< legacy alias out_freq_td for out_freq_ion in RT-TDDFT
    std::vector<int> out_chg = {0, 3};        ///< output charge density. 0: no; 1: yes
    bool out_occ_mat = true;                  ///< output DFT+U occupation matrices;
                                              ///< frequency controlled by out_freq_ion/out_freq_elec
    std::vector<int> out_xc_r = {-1, 3};      ///< output xc(r). -1: no; >=0: output the order of xc(r)
    std::vector<int> out_pot = {0, 8};        ///< output potential
    std::vector<int> out_sol = {0, 8};        ///< output the implicit-solvent dielectric function and cavity
    int out_wfc_pw = 0;                       ///< 0: no; 1: txt; 2: dat
    std::vector<int> out_band = {0, 8};       ///< band calculation pengfei 2014-10-13
    std::vector<int> out_dos = {0, 6};        ///< DOS/PDOS output: [enable, precision]
    std::vector<int> out_ldos = {0, 3};       ///< ldos calculation
    bool out_mul = false;                     ///< qifeng add 2019-9-10
    bool out_proj_band = false;               ///< projected band structure calculation jiyy add 2022-05-11
    std::string out_level = "ie";             ///< control the output information.
    std::vector<int> out_dmr = {0, 8};        ///< output DM(R): [format, precision]; 0 = off, 1 = csr, 2 = npz
    std::vector<int> out_dmk = {0, 8};        ///< output density matrix in reciprocal space DM(k)
    bool out_bandgap = false;                 ///< QO added for bandgap printing
    std::vector<int> out_hsk = {0, 8};        ///< output H(k) and S(k): format and text precision
    std::vector<int> out_hsr = {0, 8};        ///< output H(R) and S(R): format and text precision
    std::vector<int> out_mat_hs = {0, 8};     ///< legacy alias for text H(k) and S(k) output
    std::vector<int> out_mat_tk = {0, 8};     ///< output T(k) matrix in local basis.
    std::vector<int> out_mat_l = {0, 8};      ///< output L matrix in local basis.
    std::vector<int> out_mat_p = {0, 8};      ///< output momentum matrix in local basis.
    std::vector<int> out_mat_hs2 = {0, 8};    ///< legacy alias for text H(R) and S(R) output
    std::vector<int> out_mat_h_t = {0, 8};    ///< legacy alias for out_mat_tk (kinetic T(k) matrix)
    std::vector<int> out_mat_vnlk = {0, 8};   ///< output nonlocal pseudopotential Vnl(k) matrix
    std::vector<int> out_mat_vlk = {0, 8};    ///< output local pseudopotential Vl(k) matrix
    std::vector<int> out_mat_vhk = {0, 8};    ///< output Hartree Vh(k) matrix
    std::vector<int> out_mat_vxck = {0, 8};   ///< output XC Vxc(k) matrix
    std::vector<int> out_mat_exxk = {0, 8};   ///< output exact-exchange Vexx(k) matrix
    std::vector<int> out_mat_exx = {0, 16};   ///< output Hexx(R) CSR matrix for EXX restart; [0] flag, [1] precision
    std::vector<int> out_mat_h_vnl = {0, 8};  ///< legacy alias for out_mat_vnlk
    std::vector<int> out_mat_h_vl = {0, 8};   ///< legacy alias for out_mat_vlk
    std::vector<int> out_mat_h_vh = {0, 8};   ///< legacy alias for out_mat_vhk
    std::vector<int> out_mat_h_vxc = {0, 8};  ///< legacy alias for out_mat_vxck
    std::vector<int> out_mat_h_exx = {0, 8};  ///< legacy alias for out_mat_exxk
    std::vector<int> out_mat_dh = {0, 8};     ///< output dH/dR matrices with precision
    std::vector<int> out_mat_dh_t = {0, 8};   ///< output kinetic dH/dR (dT/dR) matrices
    std::vector<int> out_mat_dh_vl = {0, 8};  ///< output local pseudopotential dH/dR (dV^L/dR) matrices
    std::vector<int> out_mat_dh_vnl = {0, 8}; ///< output nonlocal pseudopotential dH/dR (dV^NL/dR) matrices
    std::vector<int> out_mat_dh_vh = {0, 8};  ///< output Hartree dH/dR (dV^H/dR) matrices
    std::vector<int> out_mat_dh_vxc = {0, 8}; ///< output XC dH/dR (dV^XC/dR) matrices
    std::vector<int> out_mat_ds = {0, 8};     ///< output dS/dR matrices with precision
    std::vector<int> out_mat_xc = {0, 8};     ///< output exchange-correlation matrix in
                                              ///< KS-orbital representation: [enable, precision]
    std::vector<int> out_mat_xc2 = {0, 8};    ///< output Vxc(R) matrix with precision
    bool out_eband = false;                   ///< output the band energy terms separately
    bool out_eband_terms_compat = false;      ///< legacy alias out_eband_terms for out_eband
    bool out_hsr_npz = false;                 ///< output H(R) and S(R) matrices in npz format
    bool out_dm_npz_compat = false;           ///< legacy alias out_dm_npz mapped to out_dmr format 2
    int out_app_flag = 0;                   ///< 0: fixed filename, truncated and overwritten at every write;
                                            ///< 1: append to the same fixed file; 2: write to subdirectory
                                            ///< (PSI/, CHG/, POT/, ELF/, DOS/, DIP/, MAT/) with a g{step} suffix
                                            ///< liuyu 2023-03-20, modified 2025-10-16
    std::vector<int> out_mat_t = {0, 8};     ///< output T(R) matrix with precision
    bool out_element_info = false;           ///< output information of all elements
    std::vector<int> out_mat_r = {0, 8};     ///< output r(R) matrix with precision
    int out_wfc_lcao = 0;                    ///< output the wave functions in local basis.
    bool out_dipole = false;                 ///< output the dipole or not
    bool out_efield = false;                 ///< output the efield or not
    int out_current = 0;                     ///< output the current or not
    bool out_current_k = false;              ///< output tddft current for all k points
    bool out_vecpot = false;                 ///< output the vector potential or not
    std::vector<int> cal_symm_repr = {0, 3}; ///< output the symmetry representation matrix
    bool rpa = false;                        ///< rpa calculation
    bool rpa_out_vel = false;                ///< whether to output velocity matrix for librpa
    std::string rpa_outdir = "";              ///< output directory for librpa; empty means OUT.<suffix>/librpa/
    std::vector<int> out_pchg = {};          ///< specify the bands to be calculated for partial charge
    std::vector<int> out_wfc_norm = {};      ///< specify the bands to be calculated for norm of wfc
    std::vector<int> out_wfc_re_im = {};     ///< specify the bands to be calculated for real and imaginary parts of wfc
    bool if_separate_k = false; ///< whether to write partial charge for all k-points to individual files or merge them
    std::vector<int> out_elf = {0, 3}; ///< output the electron localization function (ELF). 0: no; 1: yes
    int out_spillage = 0;       ///< output the spillage of the wave function
    std::string spillage_outdir = "./"; ///< output directory for spillage

    // ==============   #Parameters (12.Postprocess) ===========================
    double dos_emin_ev = -15.0;
    double dos_emax_ev = 15.0;
    double dos_edelta_ev = 0.03;
    double dos_scale = 0.01;
    double dos_sigma = 0.07;                      ///< pengfei 2014-10-13
    int dos_nche = 100;                           ///< orders of Chebyshev expansions for dos
    std::vector<double> stm_bias = {1.0, 0.1, 1}; ///< bias voltage for STM (start value, step, number)
    std::vector<double> ldos_line = {
        0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 100}; ///< start and end point of the line (direct coordinates) and number of points

    bool cal_cond = false;      ///< calculate electronic conductivities
    double cond_che_thr = 1e-8; ///< control the error of Chebyshev expansions
                                ///< for conductivities
    double cond_dw = 0.1;       ///< d\omega for conductivities
    double cond_wcut = 10;      ///< cutoff \omega for conductivities
    double cond_dt = 0.02;      ///< dt to integrate conductivities
    int cond_dtbatch = 0;       ///< exp(iH*dt*cond_dtbatch) is expanded with Chebyshev expansion.
    int cond_smear = 1;         ///< smearing method for conductivities 1: Gaussian 2: Lorentzian
    double cond_fwhm = 0.4;     ///< FWHM for conductivities
    bool cond_nonlocal = true;  ///< if calculate nonlocal effects
    bool cond_mgga_vel = true;  ///< if calculate meta-GGA velocity correction

    bool berry_phase = false; ///< berry phase calculation: calculate berry phase or not
    int gdir = 3;             ///< berry phase calculation: calculate the polarization in
                              ///< the direction of the lattice vector

    ///<==========================================================
    ///< Wannier functions
    ///<==========================================================
    bool towannier90 = false;               ///< add by jingan for wannier90: use wannier90
                                            ///< code interface or not
    std::string nnkpfile = "seedname.nnkp"; ///< add by jingan for wannier90: the wannier90 code
                                            ///< nnkp file name
    std::string wannier_spin = "up";        ///< add by jingan for wannier90: calculate
                                            ///< spin in wannier90 code interface
    int wannier_method = 1;                 ///< different implementation methods under Lcao basis set
    bool out_wannier_mmn = true;            ///< add by renxi for wannier90: output .mmn file or not
    bool out_wannier_amn = true;            ///< output .amn file or not
    bool out_wannier_unk = false;           ///< output UNK. file or not
    bool out_wannier_eig = true;            ///< output .eig file or not
    bool out_wannier_spn = false;           ///< output formatted spin matrices for Wannier90
    bool out_wannier_wvfn_formatted = true; ///< output UNK. file in text format or in binary format

    // ==============   #Parameters (13.Model) ===========================
    // ==========================================================
    //  efield and dipole correction
    //  Yu Liu add 2022-05-18
    // ==========================================================
    bool efield_flag = false;   ///< add electric field
    bool dip_cor_flag = false;  ///< dipole correction
    int efield_dir = 2;         ///< the direction of the electric field or dipole correction
    double efield_pos_max = -1; ///< position of the maximum of the saw-like
                                ///< potential along crystal axis efield_dir
    double efield_pos_dec = -1; ///< zone in the unit cell where the saw-like potential decreases
    double efield_amp = 0;      ///< amplitude of the electric field

    // ==========================================================
    //  gatefield (compensating charge)
    //  Yu Liu add 2022-09-13
    // ==========================================================
    bool gate_flag = false;    ///< compensating charge or not
    double zgate = 0.5;        ///< position of charged plate
    bool block = false;        ///< add a block potential or not
    double block_down = 0.45;  ///< low bound of the block
    double block_up = 0.55;    ///< high bound of the block
    double block_height = 0.1; ///< height of the block

    //    implicit solvation model       Menglin Sun added on 2022-04-04
    int imp_sol = 0;         ///< 0: vacuum, 1: legacy solvation, 2: SCCS
    double eb_k = 80;        ///< the relative permittivity of the bulk solvent
    double tau = 1.0798e-05; ///< the effective surface tension parameter
    double sigma_k = 0.6;    ///< the width of the diffuse cavity
    double nc_k = 0.00037;   ///< the cut-off charge density
    std::string sccs_preset = "custom";
    double sccs_epsilon = 1.0; // Environ env_static_permittivity default
    double sccs_rho_min = 1e-4;
    double sccs_rho_max = 5e-3;
    double sccs_gamma = 0.0;    // dyn/cm
    double sccs_pressure = 0.0; // GPa
    int sccs_maxiter = 200;
    double sccs_tol_rms = 1e-10;
    double sccs_tol_max = 1e-8;
    double sccs_surface_eta = 1e-8; // Bohr^-1
    double sccs_lowpass_p1 = -1.0;  // PCC switching-derivative filter slope
    double sccs_lowpass_p2 = -1.0;  // PCC switching-derivative filter offset
    double sccs_start_drho = 0.0;
    int sccs_start_nmax = 30;
    int sccs_debug = 0; // 0: silent, 1: iteration summary, 2: full diagnostics
    std::string sccs_solvent_mode = "electronic";
    std::vector<double> sccs_corespread = {0.5}; // Bohr: one value or one per atom
    double sccs_solvent_radius = 0.0;            // Bohr: solvent-aware cavity, 0 is off
    double sccs_radial_scale = 2.0;              // solvent-aware probe radius over sccs_solvent_radius
    double sccs_radial_spread = 0.5;             // Bohr: erfc spread of the solvent-aware probe
    double sccs_filling_thr = 0.825;             // probe solute fraction that fills a point
    double sccs_filling_spread = 0.02;           // erfc width of the solvent-aware filling

    // ==============  #Parameters (14.vdW Correction) ===========================
    // ==========================================================
    //  Peize Lin add 2014-03-31, jiyy update 2019-08-01
    // ==========================================================
    std::string vdw_method = "none";                        ///< the method of calculating vdw (none; d2; d3_0; d3_bj; d4)
    std::string vdw_s6 = "default";                         ///< scale parameter of d2/d3_0/d3_bj
    std::string vdw_s8 = "default";                         ///< scale parameter of d3_0/d3_bj
    std::string vdw_a1 = "default";                         ///< damping parameter of d3_0/d3_bj
    std::string vdw_a2 = "default";                         ///< rs8 for d3_0 or a2 for d3_bj
    double vdw_d = 20.0;                                    ///< damping parameter of d2
    bool vdw_abc = false;                                   ///< third-order term?
    std::string vdw_C6_file = "default";                    ///< filename of C6
    std::string vdw_C6_unit = "Jnm6/mol";                   ///< unit of C6, Jnm6/mol or eVA6
    std::string vdw_R0_file = "default";                    ///< filename of R0
    std::string vdw_R0_unit = "A";                          ///< unit of R0, A or Bohr
    std::string vdw_cutoff_type = "radius";                 ///< expression model of periodic structure, radius or period
    std::string vdw_cutoff_radius = "default";              ///< radius cutoff for periodic structure
    std::string vdw_radius_unit = "Bohr";                   ///< unit of radius cutoff for periodic structure
    double vdw_cutoff_width2 = 0.05;                        ///< smooth cutoff width for two-body dispersion, Bohr
    double vdw_cutoff_width3 = 0.0;                         ///< smooth cutoff width for three-body dispersion, Bohr
    double vdw_cn_thr = 40.0;                               ///< radius cutoff for cn
    std::string vdw_cn_thr_unit = "Bohr";                   ///< unit of cn_thr, Bohr or Angstrom
    std::string vdw_d4_xc = "default";                      ///< functional name passed to DFT-D4
    std::string vdw_d4_model = "d4";                        ///< DFT-D4 dispersion model (d4 or d4s)
    double rvv10_b = 6.3;                                   ///< rVV10 parameter b
    double rvv10_c = 0.0093;                                ///< rVV10 parameter C
    ModuleBase::Vector3<int> vdw_cutoff_period = {3, 3, 3}; ///< periods of periodic structure

    // =================   #Parameters (15.exx)  =================
    //  exx, Peize Lin add 2018-06-20
    // ==========================================================
    std::string exx_method = "libri";         ///< LCAO exchange engine
    int exx_rirs_alpha = 16;                  ///< interpolation points per AO
    std::string exx_rirs_precision = "normal"; ///< atomic quadrature and fit support
    int exx_rirs_gpu_cache_mb = 128;          ///< resident interaction blocks in MiB per GPU
    std::vector<std::string> exx_fock_alpha = {"default"};  ///< fraction of Fock exchange 1/r in hybrid functionals
    std::vector<std::string> exx_fock_lambda = {"default"}; ///< used to compensate for divergence points at G=0 in the
                                                            ///< evaluation of Fock exchange using lcao_in_pw method
    std::vector<std::string> exx_erfc_alpha = {"default"};  ///< fraction of exchange erfc(wr)/r in hybrid functionals
    std::vector<std::string> exx_erfc_omega = {"default"};  ///< range-separation parameter in HSE functional
    bool exx_separate_loop = true;                          ///< if 1, a two-step method is employed, else it will start
                                                            ///< with a GGA-Loop, and then Hybrid-Loop
    std::string exx_singularity_correction = "default";     ///< set the scheme of Coulomb singularity correction
    int exx_hybrid_step = 100;                              ///< the maximal electronic iteration number in
                                                            ///< the evaluation of Fock exchange
    double exx_mixing_beta = 1.0;                           ///< mixing_beta for outer-loop when exx_separate_loop=1
    double exx_ewald_lambda = 1.0;               ///< Gaussian decay coefficient for Ewald full Coulomb in RI-EXX
    int exx_ewald_dim = 3;                      ///< number of periodic directions in the Ewald sums, 2 or 3
    std::string exx_real_number = "default";                ///< exx calculated in real or complex
    std::string device_exx = "cpu";                        ///< computing device for LCAO EXX tensor contractions
    double exx_pca_threshold = 0.0001;                      ///< threshold to screen on-site ABFs in exx
    double exx_c_threshold = 0.0001;                        ///< threshold to screen C matrix in exx
    double exx_v_threshold = 0.1;                           ///< threshold to screen C matrix in exx
    double exx_dm_threshold = 0.0001;                       ///< threshold to screen density matrix in exx
    double exx_c_grad_threshold = 0.0001;                   ///< threshold to screen nabla C matrix in exx
    double exx_v_grad_threshold = 0.1;                      ///< threshold to screen nabla V matrix in exx
    double exx_c_grad_r_threshold = 0.0001;                 ///< threshold to screen nabla C * R matrix in exx
    double exx_v_grad_r_threshold = 0.1;                    ///< threshold to screen nabla V * R matrix in exx
    std::string exx_ccp_rmesh_times = "default";            ///< how many times larger the radial mesh required for
                                                            ///< calculating Columb potential is to that of atomic orbitals
    int exx_opt_orb_lmax = 0;                               ///< the maximum l of the spherical Bessel functions for opt ABFs
    double exx_opt_orb_ecut = 0.0;                          ///< the cut-off of plane wave expansion for opt ABFs
    double exx_opt_orb_tolerence = 0.0;                     ///< the threshold when solving for the zeros of spherical Bessel
                                                            ///< functions for opt ABFs
    bool exx_symmetry_realspace = true;    ///< whether to reduce the real-space sector in when using symmetry=1 in EXX calculation
    double rpa_ccp_rmesh_times = 10.0;     ///< how many times larger the radial mesh required for
                                           ///< calculating Columb potential is to that of atomic orbitals
    std::string rpa_cut_coulomb = "hard";  ///< post-SCF cut kernel: hard or log_erfc
    std::string rpa_cut_radius = "legacy"; ///< legacy radius or BvK inscribed radius
    double rpa_cut_width = 1.091868692359; ///< multiplicative log-erfc width
    double exx_cs_inv_thr = -1;            ///< threshold to inverse Vq in abfs for generating Cs
    double shrink_abfs_pca_thr = -1;       ///< threshold to shrink auxiliary basis for GW/RPA
    double shrink_LU_inv_thr = 1e-6; ///< threshold to get inverse of overlap matrix by LU decomposition in auxiliary basis representation
    bool out_ri_cv = false;          ///< Whether to output the coefficient tensor C and ABFs-representation Coulomb matrix V
    bool out_unshrinked_v = false;   ///< whether to output the large Vq matrix in unshrinked auxiliary basis
    int out_librpa_ver = 0;          ///< 0: legacy ABACUS LibRPA text files; 1: LibRPA reader-v1 binary files
    bool exx_coul_moment = false;    ///< whether to use moment method for Coulomb calculation
    bool exx_rotate_abfs = false;    ///< whether to rotate auxiliary basis for Coulomb calculation
    double exx_multip_moments_threshold = 1e-10; ///< threshold to screen multipole moments in Coulomb calculation
    // ==============   #Parameters (16.dft+u) ======================
    //    DFT+U       Xin Qu added on 2020-10-29
    int dft_plus_u = 0;                    ///< 0: standard DFT calculation (default)
    bool dft_plus_dmft = false;            ///< true:DFT+DMFT; false: standard DFT calcullation(default)
    std::string dftu_dc = "fll";          ///< Full DC: fll, amf or fixed-alpha mixed
    double dftu_alpha = 1.0;              ///< used only by mixed; explicit INPUT required
    bool yukawa_potential = false;         ///< default: false
    double yukawa_lambda = -1.0;           ///< default: -1.0, which means we calculate lambda
    double uramping_eV = -1.0;             ///< U-Ramping method (eV)
    int init_occ_mat = 0;                  ///< mode of occupation-matrix initialization: 0: no;
                                           ///< 1: read the initial matrix from file, then update it in SCF;
                                           ///< 2: read the matrix from file and keep it fixed
    int omc = 0;                           ///< legacy alias for init_occ_mat
    double onsite_radius = 0.0;            ///< radius of the sphere for onsite projection (Bohr)
    std::vector<double> hubbard_u_eV = {}; ///< Hubbard Coulomb interaction parameter U(ev)
    std::vector<int> l_channel = {};       ///< which correlated orbitals need corrected ; d:2 ,f:3, do not
                                           ///< need correction:-1

    // ==============   #Parameters (17.non-collinear spin-constrained DFT) =========
    /**
     * 0: none spin-constrained DFT;
     * 1: constrain atomic spin;
     */
    bool sc_mag_switch = false;     ///< the switch to open the DeltaSpin function, 0: no
                                    ///< spin-constrained DFT; 1: constrain atomic magnetization
    bool decay_grad_switch = false; ///< the switch to use the local approximation of gradient
                                    ///< decay, 0: no local approximation; 1: apply the method
    double sc_thr = 1e-06;          ///< threshold for spin-constrained DFT in uB
    int nsc = 100;                  ///< maximum number of inner lambda loop
    int nsc_min = 2;                ///< minimum number of inner lambda loop
    double alpha_trial = 0.01;      ///< initial trial step size for lambda in eV/uB^2
    double sccut = 3.0;             ///< restriction of step size in eV/uB
    double sc_scf_thr = 1e-3;       ///< minimum number of outer scf loop before initial lambda loop
    double sc_drop_thr = 1e-3;      ///< threshold for lambda-loop threshold cutoff in spin-constrained DFT
    std::string sc_lambda_strategy =
        "bfgs"; ///< lambda update strategy: bfgs, bfgs2, linear_response, augmented_lagrangian, hybrid_delayed, linear_scan
    bool sc_direction_only = false; ///< only optimize the direction of magnetization
    // linear_scan parameters
    double sc_scan_lambda_start = 0.0; ///< start value for lambda scan (eV/uB)
    double sc_scan_lambda_end = 1.0;   ///< end value for lambda scan (eV/uB)
    int sc_scan_steps = 20;            ///< number of steps in lambda scan

    // ==============   #Parameters (18.Quasiatomic Orbital analysis) =========
    ///<==========================================================
    ///< variables for Quasiatomic Orbital analysis
    ///<==========================================================
    bool qo_switch = false;       ///< 0: no QO analysis; 1: QO analysis
    std::string qo_basis = "szv"; ///< type of QO basis function: hydrogen: hydrogen-like basis,
                                  ///< pswfc: read basis from pseudopotential
    double qo_thr = 1e-06;
    std::vector<std::string> qo_strategy = {};   ///< No specific values provided for qo_strategy
    std::vector<double> qo_screening_coeff = {}; ///< No specific values provided for qo_screening_coeff

    // ==============   #Parameters (19.PEXSI) =====================
    int pexsi_npole = 40;
    bool pexsi_inertia = true;
    int pexsi_nmax = 80;
    bool pexsi_comm = true;
    bool pexsi_storage = true;
    int pexsi_ordering = 0;
    int pexsi_row_ordering = 1;
    int pexsi_nproc = 1;
    bool pexsi_symm = true;
    bool pexsi_trans = false;
    int pexsi_method = 1;
    int pexsi_nproc_pole = 1;
    double pexsi_temp = 0.015;
    double pexsi_gap = 0;
    double pexsi_delta_e = 20.0;
    double pexsi_mu_lower = -10;
    double pexsi_mu_upper = 10;
    double pexsi_mu = 0.0;
    double pexsi_mu_thr = 0.05;
    double pexsi_mu_expand = 0.3;
    double pexsi_mu_guard = 0.2;
    double pexsi_elec_thr = 0.001;
    double pexsi_zero_thr = 1e-10;

    // ==============   #Parameters (20.Test) ====================
    bool out_alllog = false;        ///< output all logs.
    int nurse = 0;                  ///< used for debug.
    bool t_in_h = true;             ///< calculate the T or not.
    bool vl_in_h = true;            ///< calculate the vloc or not.
    bool vnl_in_h = true;           ///< calculate the vnl or not.
    bool vh_in_h = true;            ///< calculate the hartree potential or not
    bool vion_in_h = true;          ///< calculate the local ionic potential or not
                                    ///< //only relevant when vl_in_h = 1
    bool test_force = false;        ///< test the force.
    bool test_stress = false;       ///< test the stress.
    bool test_skip_ewald = false;   ///< variables for test only
    int test_atom_input = false;    ///< variables for test_atom_input only
    int test_symmetry = false;      ///< variables for test_lattice only
    int test_wf = 0;                ///< variables for test_wf only
    int test_grid = false;          ///< variables for test_grid only
    int test_charge = false;        ///< variables for test_vloc only
    int test_energy = false;        ///< variables for test_energy only
    int test_gridt = false;         ///< variables for test_gridt only
    int test_pseudo_cell = false;   ///< variables for test_pseudo_cell only
    int test_pp = 0;                ///< variables for test_pp only
    int test_relax_method = false;  ///< variables for test_relax_method only
    int test_deconstructor = false; ///< variables for test_deconstructor only

    // ==============   #Parameters (21.RDMFT) =====================
    // RDMFT    jghan added on 2024-07-06
    bool rdmft = false;               // rdmft, reduced density matrix funcional theory
    double rdmft_power_alpha = 0.656; // the alpha parameter of power-functional, g(occ_number) = occ_number^alpha
    // double rdmft_wp22_omega;                 // the omega parameter of wp22-functional = exx_erfc_omega

    // ==============   #Parameters (22.EXX PW) =====================
    // EXX for planewave basis, rhx0820 2025-03-10
    bool exxace = true;                   // exxace, exact exchange for planewave basis, https://doi.org/10.1021/acs.jctc.6b00092
    bool exx_gamma_extra = true;          // gamma point extrapolation for exx, https://doi.org/10.1103/PhysRevB.79.205114
    std::string exx_thr_type = "density"; ///< threshold type for exx outer loop
    double exx_ene_thr = 1e-5;            ///< threshold when exx_thr_type = energy
    double ecutexx = 0.0;                 ///< energy cutoff for exx calculation, Ry
    int exx_batch_size = 0;               ///< band chunk width of the EXX batched path, 0 = all bands

    // ====   #Parameters (23.XC external parameterization) ========
    /*
     * the following two sets of parameters are for the XC parameterization.
     * The first element should be the LibXC id, to assign the analytical
     * form of the eXchange and Correlation part of the functional.
     *
     * Starting from the second parameter, the parameters are the coefficients
     * of the functional. For example the M06-L functional, one should refer
     * to the source file (source code of LibXC)
     *
     * src/mgga_x_m06l.c
     *
     * the implementation can be found in the file
     *
     * src/maple2c/mgga_exc/mgga_x_m06l.c.
     *
     * There are 18 parameters for the exchange part, so the whole length of
     * the xc_exch_ext should be 19. (MGGA_X_M06L, id = 203)
     *
     * Likewise, the correlation part can be found in corresponding files.
     *
     * These vectors are empty unless the user explicitly requests an
     * override. This leaves the version-specific default parameters under
     * Libxc's control.
     */
    std::vector<double> xc_exch_ext = {};
    std::vector<double> xc_corr_ext = {};

    // ==============   #Parameters (24.td-ofdft) ===========================
    bool of_cd = false;        ///< add CD potential or not
    double of_mCD_alpha = 1.0; ///< parameter of modified CD potential

    // ==============   #Parameters (25.uncommon hardware) ==================
    int dsp_count = 4; ///< count of DSP hardwares in one node
};
#endif
