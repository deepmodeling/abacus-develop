#include "td_info.h"

#include "source_base/atom_basis_view.h"
#include "source_base/basis_flattened_indexing.h"
#include "source_base/parallel_blkcyc.h"
#include "source_base/libm/libm.h"
#include "source_io/module_parameter/input_parameter.h"

bool TD_info::out_mat_R = false;
int TD_info::out_current = 0;
bool TD_info::out_current_k = false;
bool TD_info::evolve_once = false;

TD_info::TD_info(const UnitCell* ucell_in,
                 const BasisFlattenedIndexing& basis,
                 const Parallel_Blkcyclic& layout,
                 const LCAO_Orbitals& orb,
                 const elecstate::TDFieldManager& field_manager,
                 const Input_para& inp,
                 bool use_lapack,
                 const module_rt::TD_OverlapGrad& dsr,
                 const module_rt::TD_MovingGauge* moving_gauge)
    : basis_(basis), layout_(layout), field_manager_(field_manager),
      rt_overlap_(inp.cal_force && inp.nspin != 4
                  && (inp.td_stype == 2 || (inp.td_stype == 0 && inp.td_edm == 0))),
      first_edm_step_(inp.td_edm == 0 && inp.td_stype != 2 ? (inp.init_wfc == "file" ? 0 : 1) : -1),
      use_lapack_(use_lapack), dsr_(dsr), moving_gauge_(moving_gauge)
{
    if (out_current == 2 || field_manager_.gauge() == 2)
    {
        const int nlocal = layout.nrglb();
        r_calculator.init(*ucell_in, layout, orb, inp.cal_force, nlocal);
    }
    return;
}

bool TD_info::use_rt_overlap() const
{
#ifdef __MPI
    return rt_overlap_;
#else
    return false;
#endif
}

bool TD_info::use_rt_edm() const
{
    return first_edm_step_ >= 0 && field_manager_.current_step() >= first_edm_step_;
}

AtomBasisView TD_info::row_basis(const int iat) const
{
    return AtomBasisView::rows(basis_, layout_, iat);
}

AtomBasisView TD_info::col_basis(const int iat) const
{
    return AtomBasisView::cols(basis_, layout_, iat);
}
TD_info::~TD_info()
{
    if (field_manager_.gauge() == 1)
    {
        this->destroy_HS_R_td_sparse();
    }
    for (int dir = 0; dir < 3; dir++)
    {
        if (this->current_term[dir] != nullptr)
        {
            delete this->current_term[dir];
        }
    }
}

const ModuleBase::Vector3<double>& TD_info::endpoint_A() const
{
    return field_manager_.A_right_ha();
}

void TD_info::update_field()
{
    // update hybrid gauge phase
    if (field_manager_.gauge() == 2)
    {
        for (module_rt::HybridPhaseMap::value_type& phase_pair : phase_hybrid)
        {
            const ModuleBase::Vector3<int>& r_index = phase_pair.first;
            ModuleBase::Vector3<double> dR = double(r_index.x) * a1 + double(r_index.y) * a2 + double(r_index.z) * a3;
            const double arg_td = endpoint_A() * dR * lat0;
            double sinp, cosp;
            ModuleBase::libm::sincos(arg_td, &sinp, &cosp);
            phase_pair.second = std::complex<double>(cosp, sinp);
        }
    }
}

template <typename TR>
void TD_info::initialize_phase_hybrid(const UnitCell& ucell, const hamilt::HContainer<TR>* hR)
{
    this->a1 = ucell.a1;
    this->a2 = ucell.a2;
    this->a3 = ucell.a3;
    this->lat0 = ucell.lat0;
    for (int i = 0; i < hR->size_atom_pairs(); ++i)
    {
        hamilt::AtomPair<TR>& tmp = hR->get_atom_pair(i);
        for (int ir = 0; ir < tmp.get_R_size(); ++ir)
        {
            const ModuleBase::Vector3<int> r_index = tmp.get_R_index(ir);
            if (phase_hybrid.count(r_index))
                continue;

            ModuleBase::Vector3<double> dR = double(r_index.x) * a1 + double(r_index.y) * a2 + double(r_index.z) * a3;
            const double arg_td = endpoint_A() * dR * lat0;
            double sinp, cosp;
            ModuleBase::libm::sincos(arg_td, &sinp, &cosp);
            phase_hybrid[r_index] = std::complex<double>(cosp, sinp);
        }
    }
}
void TD_info::initialize_current_term(const hamilt::HContainer<std::complex<double>>* HR)
{
    ModuleBase::TITLE("TD_info", "initialize_current_term");
    ModuleBase::timer::start("TD_info", "initialize_current_term");

    for (int dir = 0; dir < 3; dir++)
    {
        delete this->current_term[dir];
        this->current_term[dir] = new hamilt::HContainer<std::complex<double>>(*HR);
    }

    ModuleBase::timer::end("TD_info", "initialize_current_term");
}

void TD_info::destroy_HS_R_td_sparse(void)
{
    std::map<Abfs::Vector3_Order<int>, std::map<size_t, std::map<size_t, std::complex<double>>>> empty_HR_sparse_td_vel_up;
    std::map<Abfs::Vector3_Order<int>, std::map<size_t, std::map<size_t, std::complex<double>>>> empty_HR_sparse_td_vel_down;
    HR_sparse_td_vel[0].swap(empty_HR_sparse_td_vel_up);
    HR_sparse_td_vel[1].swap(empty_HR_sparse_td_vel_down);
}

template void TD_info::initialize_phase_hybrid<std::complex<double>>(const UnitCell& ucell,
                                                                     const hamilt::HContainer<std::complex<double>>* hR);
template void TD_info::initialize_phase_hybrid<double>(const UnitCell& ucell, const hamilt::HContainer<double>* hR);
