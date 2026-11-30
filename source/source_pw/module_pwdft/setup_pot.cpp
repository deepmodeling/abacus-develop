#include "source_pw/module_pwdft/setup_pot.h"

#include "source_estate/module_charge/chg_symm.h"
#include "source_lcao/module_deltaspin/spin_constrain.h"
#include "source_pw/module_proj/onsite_proj.h"
#include "source_pw/module_pwdft/vnl_pw.h"
#include "source_pw/module_pwdft/vsep_pw.h"

#include <vector>

template <typename T, typename Device>
void pw::setup_pot(
    const int istep,
    UnitCell &ucell,                                    // unitcell
    const K_Vectors &kv,                                // kpoints
    Structure_Factor &sf,                               // structure factors
    elecstate::ElecState *pelec,                        // pointer of electrons
    const Parallel_Grid &para_grid,                     // parallel of FFT grids
    const Charge &chr,                                  // charge density
    pseudopot_cell_vl &locpp,                           // local pseudopotentials
    pseudopot_cell_vnl &ppcell,                         // non-local pseudopotentials
    VSep *vsep_cell,                                    // U-1/2 method
    psi::Psi<T, Device> *kspw_psi,                      // electronic wave functions
    psi::Psi<std::complex<double>, Device> *onsite_psi, // persistent double-precision mirror
    hamilt::HamiltBase *p_hamilt,                       // hamiltonian
    ModulePW::PW_Basis_K *pw_wfc,                       // pw for wfc
    const ModulePW::PW_Basis *pw_rhod,                  // pw for rhod
    const std::string &out_dir,
    const Input_para &inp) // input parameters
{
    ModuleBase::TITLE("pw", "setup_pot");

    //----------------------------------------------------------
    //! 0) DFT-1/2 calculations, sep potential need to generate
    // before effective potential calculation
    //----------------------------------------------------------
    if (inp.dfthalf_type > 0)
    {
        vsep_cell->generate_vsep_r(pw_rhod[0], sf.strucFac, ucell.sep_cell);
    }

    //----------------------------------------------------------
    //! 1) Renew local pseudopotential
    //----------------------------------------------------------
    elecstate::init_scf(ucell, para_grid, sf.strucFac, locpp.numeric, istep, out_dir, inp, pelec);

    //----------------------------------------------------------
    //! 2) Symmetrize the charge density (rho)
    //----------------------------------------------------------

    //! Density symmetrization should be behind init_scf, because charge should be
    //! initialized first. liuyu comment: it should be
    //! located between init_rho and v_of_rho?
    for (int is = 0; is < inp.nspin; is++)
    {
        module_charge::cal_rhog_symm(is, chr, pw_rhod, ucell.symm);
    }

    //----------------------------------------------------------
    //! 3) Calculate the effective potential with rho
    //----------------------------------------------------------
    //! liuyu move here 2023-10-09
    //! D in uspp need vloc, thus behind init_scf()
    //! calculate the effective coefficient matrix
    //! for non-local pseudopotential projectors
    ModuleBase::matrix veff = pelec->pot->get_eff_v();

    ppcell.cal_effective_D(veff, pw_rhod, ucell);

    //----------------------------------------------------------
    //! 4) Onsite projectors
    //----------------------------------------------------------
    const bool spinor_rt = inp.esolver_type == "tddft" && inp.nspin == 4;
    // The RT observer owns endpoint projection setup, including spinor precision conversion.
    if (inp.onsite_radius > 0 && !spinor_rt)
    {
        projectors::OnsiteProjector<double, Device> *onsite_p =
            projectors::OnsiteProjector<double, Device>::get_instance();
        const std::vector<int> no_correlated_shells;
        const std::vector<int> &correlated_l = inp.dft_plus_u > 0 ? inp.l_channel : no_correlated_shells;
        onsite_p->init(
            inp.orbital_dir, &ucell, *onsite_psi, kv, *(pw_wfc), sf, inp.onsite_radius, correlated_l,
            PARAM.globalv.nqx, PARAM.globalv.dq, pelec->wg, pelec->ekb);
    }

    //----------------------------------------------------------
    //! 5) Spin-constrained algorithms
    //----------------------------------------------------------
    if (inp.sc_mag_switch)
    {
        spinconstrain::SpinConstrain<std::complex<double>> &sc =
            spinconstrain::SpinConstrain<std::complex<double>>::getScInstance();
        sc.init_sc(
            inp.sc_thr, inp.nsc, inp.nsc_min, inp.alpha_trial, inp.sccut, inp.sc_drop_thr, ucell, inp.sc_direction_only,
            nullptr, // parallel orbitals
            inp.nspin, kv, p_hamilt, kspw_psi,
#ifdef __LCAO
            nullptr, // density matrix, not useful in LCAO, mohan note 2025-11-03
#endif
            pelec, pw_wfc);
    }

    return;
}

template void pw::setup_pot<std::complex<float>, base_device::DEVICE_CPU>(
    const int istep,                                                  // ionic step
    UnitCell &ucell,                                                  // unitcell
    const K_Vectors &kv,                                              // kpoints
    Structure_Factor &sf,                                             // structure factors
    elecstate::ElecState *pelec,                                      // pointer of electrons
    const Parallel_Grid &para_grid,                                   // parallel of FFT grids
    const Charge &chr,                                                // charge density
    pseudopot_cell_vl &locpp,                                         // local pseudopotentials
    pseudopot_cell_vnl &ppcell,                                       // non-local pseudopotentials
    VSep *vsep_cell,                                                  // U-1/2 method
    psi::Psi<std::complex<float>, base_device::DEVICE_CPU> *kspw_psi, // electronic wave functions
    psi::Psi<std::complex<double>, base_device::DEVICE_CPU> *onsite_psi,
    hamilt::HamiltBase *p_hamilt,      // hamiltonian
    ModulePW::PW_Basis_K *pw_wfc,      // pw for wfc
    const ModulePW::PW_Basis *pw_rhod, // pw for rhod
    const std::string &out_dir,
    const Input_para &inp); // input parameters

template void pw::setup_pot<std::complex<double>, base_device::DEVICE_CPU>(
    const int istep,                                                   // ionic step
    UnitCell &ucell,                                                   // unitcell
    const K_Vectors &kv,                                               // kpoints
    Structure_Factor &sf,                                              // structure factors
    elecstate::ElecState *pelec,                                       // pointer of electrons
    const Parallel_Grid &para_grid,                                    // parallel of FFT grids
    const Charge &chr,                                                 // charge density
    pseudopot_cell_vl &locpp,                                          // local pseudopotentials
    pseudopot_cell_vnl &ppcell,                                        // non-local pseudopotentials
    VSep *vsep_cell,                                                   // U-1/2 method
    psi::Psi<std::complex<double>, base_device::DEVICE_CPU> *kspw_psi, // electronic wave functions
    psi::Psi<std::complex<double>, base_device::DEVICE_CPU> *onsite_psi,
    hamilt::HamiltBase *p_hamilt,      // hamiltonian
    ModulePW::PW_Basis_K *pw_wfc,      // pw for wfc
    const ModulePW::PW_Basis *pw_rhod, // pw for rhod
    const std::string &out_dir,
    const Input_para &inp); // input parameters

#if ((defined __CUDA) || (defined __ROCM))

template void pw::setup_pot<std::complex<float>, base_device::DEVICE_GPU>(
    const int istep,                                                  // ionic step
    UnitCell &ucell,                                                  // unitcell
    const K_Vectors &kv,                                              // kpoints
    Structure_Factor &sf,                                             // structure factors
    elecstate::ElecState *pelec,                                      // pointer of electrons
    const Parallel_Grid &para_grid,                                   // parallel of FFT grids
    const Charge &chr,                                                // charge density
    pseudopot_cell_vl &locpp,                                         // local pseudopotentials
    pseudopot_cell_vnl &ppcell,                                       // non-local pseudopotentials
    VSep *vsep_cell,                                                  // U-1/2 method
    psi::Psi<std::complex<float>, base_device::DEVICE_GPU> *kspw_psi, // electronic wave functions
    psi::Psi<std::complex<double>, base_device::DEVICE_GPU> *onsite_psi,
    hamilt::HamiltBase *p_hamilt,      // hamiltonian
    ModulePW::PW_Basis_K *pw_wfc,      // pw for wfc
    const ModulePW::PW_Basis *pw_rhod, // pw for rhod
    const std::string &out_dir,
    const Input_para &inp); // input parameters

template void pw::setup_pot<std::complex<double>, base_device::DEVICE_GPU>(
    const int istep,                                                   // ionic step
    UnitCell &ucell,                                                   // unitcell
    const K_Vectors &kv,                                               // kpoints
    Structure_Factor &sf,                                              // structure factors
    elecstate::ElecState *pelec,                                       // pointer of electrons
    const Parallel_Grid &para_grid,                                    // parallel of FFT grids
    const Charge &chr,                                                 // charge density
    pseudopot_cell_vl &locpp,                                          // local pseudopotentials
    pseudopot_cell_vnl &ppcell,                                        // non-local pseudopotentials
    VSep *vsep_cell,                                                   // U-1/2 method
    psi::Psi<std::complex<double>, base_device::DEVICE_GPU> *kspw_psi, // electronic wave functions
    psi::Psi<std::complex<double>, base_device::DEVICE_GPU> *onsite_psi,
    hamilt::HamiltBase *p_hamilt,      // hamiltonian
    ModulePW::PW_Basis_K *pw_wfc,      // pw for wfc
    const ModulePW::PW_Basis *pw_rhod, // pw for rhod
    const std::string &out_dir,
    const Input_para &inp); // input parameters

#endif
