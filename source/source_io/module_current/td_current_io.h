#ifndef TD_CURRENT_IO_H
#define TD_CURRENT_IO_H

#include "source_estate/elecstate_lcao.h"
#include "source_estate/module_dm/density_matrix.h"
#include "source_psi/psi.h"
#include "source_lcao/module_op/velocity_op.h"
#include "source_lcao/setup_exx.h"
#include "source_lcao/module_rt/td_info.h"
#include "source_hamilt/module_xc/exx_info.h" // for Exx_Info
#ifdef __EXX
#include <RI/global/Tensor.h>
#endif

namespace ModuleIO
{
#ifdef __LCAO
/// @brief func to output current, only used in tddft
template <typename TR>
void write_current_eachk(const UnitCell& ucell,
                        const int istep,
                        const psi::Psi<std::complex<double>>* psi,
                        const elecstate::ElecState* pelec,
                        const K_Vectors& kv,
                        const TwoCenterIntegrator* intor,
                        const Parallel_Orbitals* pv,
                        const LCAO_Orbitals& orb,
                        const Velocity_op<TR>* cal_current,
                        TD_info* td_p,
                        Record_adj& ra);
template <typename TR>
void write_current(const UnitCell& ucell,
                const int istep,
                const psi::Psi<std::complex<double>>* psi,
                const elecstate::ElecState* pelec,
                const K_Vectors& kv,
                const TwoCenterIntegrator* intor,
                const Parallel_Orbitals* pv,
                const LCAO_Orbitals& orb,
                const Velocity_op<TR>* cal_current,
                TD_info* td_p,
                Record_adj& ra);
/// @brief func to output current calculated using i[r,H] directly
template <typename TR>
void write_current(
    const UnitCell& ucell,
    const Grid_Driver& GridD,
    const int istep,
    const psi::Psi<std::complex<double>>* psi,
    const elecstate::ElecState* pelec,
    const K_Vectors& kv,
    const Parallel_Orbitals* pv,
    const LCAO_Orbitals& orb,
    TD_info* td_p,
    const hamilt::HContainer<TR>* sR,
    const std::vector<hamilt::HContainer<TR>*>& spin_hR,
    const Exx_NAO<std::complex<double>>& exx_nao,
    const Exx_Info& exx_info
);
void set_rR_from_hR(const UnitCell& ucell,
                    const Grid_Driver& GridD,
                    const LCAO_Orbitals& orb,
                    const Parallel_Orbitals* pv,
                    Position_op& r_calculator,
                    const hamilt::HContainer<std::complex<double>>* hR,
                    ModuleBase::Vector3<hamilt::HContainer<double>*>& rR);
template <typename TR>
void sum_HR(
    const UnitCell& ucell,
    const Parallel_Orbitals& pv,
    const K_Vectors& kv,
    const hamilt::HContainer<TR>* hR,
    hamilt::HContainer<std::complex<double>>* full_hR,
    const Exx_NAO<std::complex<double>>& exx_nao,
    const Exx_Info& exx_info,
    const TD_info& td_info
);

template <typename Tadd, typename Tfull>
void add_HR(const hamilt::HContainer<Tadd>* hR, hamilt::HContainer<Tfull>* full_hR);

void init_from_adj(const UnitCell& ucell,
                   const Grid_Driver& GridD,
                   const LCAO_Orbitals& orb,
                   const Parallel_Orbitals* pv,
                   std::vector<AdjacentAtomInfo>& adjs_all,
                   ModuleBase::Vector3<hamilt::HContainer<double>*>& rR);
template <typename TR, typename TA>
void init_from_hR(const hamilt::HContainer<TR>* hR, hamilt::HContainer<TA>* aimR);
template <typename TR>
void cal_velocity_basis_k(const UnitCell& ucell,
                          TD_info* td_p,
                          const LCAO_Orbitals& orb,
                          const Parallel_Orbitals* pv,
                          const K_Vectors& kv,
                          const ModuleBase::Vector3<hamilt::HContainer<double>*>& rR,
                          const hamilt::HContainer<TR>& sR,
                          const std::vector<const hamilt::HContainer<std::complex<double>>*>& spin_hR,
                          std::vector<ModuleBase::Vector3<std::complex<double>*>>& velocity_basis_k);

void cal_velocity_matrix(const psi::Psi<std::complex<double>>* psi,
                         const Parallel_Orbitals* pv,
                         const K_Vectors& kv,
                         const std::vector<ModuleBase::Vector3<std::complex<double>*>>& velocity_basis_k,
                         std::vector<std::array<ModuleBase::ComplexMatrix, 3>>& velocity_k,
                         const ModuleBase::DdlaContext* ddla);
template <typename TR>
void cal_current_comm_k(const UnitCell& ucell,
                        const Grid_Driver& GridD,
                        const LCAO_Orbitals& orb,
                        const Parallel_Orbitals* pv,
                        const K_Vectors& kv,
                        TD_info* td_p,
                        const hamilt::HContainer<TR>& sR,
                        const std::vector<const hamilt::HContainer<std::complex<double>>*>& spin_hR,
                        const psi::Psi<std::complex<double>>* psi,
                        const elecstate::ElecState* pelec,
                        std::vector<ModuleBase::Vector3<double>>& current_k);
#endif // __LCAO
} // namespace ModuleIO
#endif 
