#ifndef SETUP_EXX_NAO_H
#define SETUP_EXX_NAO_H

#include "source_cell/unitcell.h" // use unitcell
#include "source_cell/klist.h" // k points
#include "source_io/module_parameter/input_parameter.h" // Input_para
#include "source_basis/module_ao/parallel_orbitals.h" // parallel orbitals
#include "source_basis/module_ao/orb_read.h" // orb
#include "source_estate/module_charge/chg_mix.h" // use charge mixing
#include "source_estate/elecstate.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_hamilt/module_xc/exx_info.h" // for Exx_Info

#if defined(__CUDA) && defined(__MPI)
#include "module_ri_rs/exchange.h"
#endif

// for EXX
#ifdef __EXX
// Exx_LRI_Interface forward declaration, full definition in exx_lri_interface.h (moved to .cpp)
// mohan add 20260605
template <typename TK, typename TR> class Exx_LRI_Interface;
#endif

template <typename TK>
class Exx_NAO
{
    public:

    Exx_NAO();
    ~Exx_NAO();

#if defined(__CUDA) && defined(__MPI)
    std::unique_ptr<rirs::Exchange<TK>> real_space;
#endif

#ifdef __EXX
    std::shared_ptr<Exx_LRI_Interface<TK, double>> exd = nullptr;
    std::shared_ptr<Exx_LRI_Interface<TK, std::complex<double>>> exc = nullptr;
#endif

    void init(const UnitCell& ucell, Exx_Info& exx_info);

    /// Current outer iteration for initializing the density from wave functions.
    int outer_step() const;

    /// Update the exchange operator for this electronic iteration.
    void iter_init(int istep, const UnitCell& cell, const module_dm::DensityMatrix<TK, double>& dm,
                   const K_Vectors& kv, const Parallel_Orbitals& pv, int iter, const elecstate::ElecState& state);

    /// Transfer the exchange energy paired with the Hamiltonian to the electronic state.
    void set_energy(elecstate::ElecState& state, const Parallel_Orbitals& pv, int iter,
                    bool nscf, const General_Exx_Info& info);

    /// @brief whether Hexx(R) should be loaded from file at the current ionic step
    bool need_load_hexx(const Input_para& inp) const;

    void before_runner(
            UnitCell& ucell, // unitcell
            K_Vectors &kv, // k points
            const LCAO_Orbitals &orb, // orbital info
            const Parallel_Orbitals &pv, // parallel orbitals
            const Input_para& inp,
            Exx_Info& exx_info);

    void before_scf(
            const UnitCell &ucell, // unitcell
            const K_Vectors &kv,
            const LCAO_Orbitals &orb, // orbital info
            const Parallel_Orbitals& pv,
            Charge_Mixing* p_chgmix,
            const int istep,
            const Input_para& inp,
            Exx_Info& exx_info);


};


#endif
