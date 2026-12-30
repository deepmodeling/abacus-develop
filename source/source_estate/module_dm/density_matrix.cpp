#include "density_matrix.h"

#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>

#include "source_io/module_parameter/parameter.h"
#include "source_base/libm/libm.h"
#include "source_base/memory_recorder.h"
#include "source_base/timer.h"
#include "source_base/tool_title.h"
#include "source_base/tool_quit.h"
#include "source_base/constants.h"
#include "source_cell/klist.h"

namespace module_dm
{

//----------------------------------------------------
// density matrix class
//----------------------------------------------------

// destructor
template <typename TK, typename TR>
DensityMatrix<TK, TR>::~DensityMatrix()
{
    this->clear_dmr();
}

template <typename TK, typename TR>
void DensityMatrix<TK, TR>::clear_dmr()
{
    for (hamilt::HContainer<TR>*& it: this->dmr)
    {
        delete it;
    }
    this->dmr.clear();
    this->_dmr_ready = false;
}

template <typename TK, typename TR>
DensityMatrix<TK, TR>::DensityMatrix(const Parallel_Orbitals* paraV_in,
                                     const int spin_mult,
                                     const std::vector<ModuleBase::Vector3<double>>& kvec_d,
                                     const int nk,
                                     const int nspin)
    : pv(paraV_in), spin_mult(spin_mult), nspin(nspin > 0 ? nspin : spin_mult),
      _kvec_d(kvec_d), _nk((nk > 0 && nk <= _kvec_d.size()) ? nk : _kvec_d.size())
{
    ModuleBase::TITLE("DensityMatrix", "resize_DMK");
    const int nks = _nk * this->spin_mult;
    this->dmk.resize(nks);
    // Keep the local element count in size_t: nrloc*ncloc is about 2.55e9
    // for NLOCAL = 377884 on 56 ranks, which is above INT_MAX (issue #8342).
    const std::size_t local_size = dmk_element_count(this->pv);
    for (int ik = 0; ik < nks; ik++)
    {
        this->dmk[ik].resize(local_size);
    }
    ModuleBase::Memory::record("DensityMatrix::DMK", this->dmk.size() * local_size * sizeof(TK));
}

template <typename TK, typename TR>
DensityMatrix<TK, TR>::DensityMatrix(const Parallel_Orbitals* paraV_in,
                                     const int nspin_in,
                                     const std::vector<ModuleBase::Vector3<double>>& kvec_d,
                                     std::vector<std::vector<TK>>&& blocks)
    : _kvec_d(kvec_d), pv(paraV_in), nspin(nspin_in)
{
    if (nspin != 1 && nspin != 2 && nspin != 4)
    {
        throw std::invalid_argument("DensityMatrix: invalid spin setting");
    }
    spin_mult = nspin == 2 ? 2 : 1;
    if (kvec_d.size() > std::numeric_limits<int>::max() / spin_mult || blocks.size() != spin_mult * kvec_d.size())
    {
        throw std::invalid_argument("DensityMatrix: DMK count does not match the k points and spin setting");
    }
    _nk = static_cast<int>(kvec_d.size());
    const std::size_t local_size = dmk_element_count(pv);
    for (const std::vector<TK>& block : blocks)
    {
        if (block.size() != local_size)
        {
            throw std::invalid_argument("DensityMatrix: DMK block does not match the local orbital layout");
        }
    }
    dmk = std::move(blocks);
    ModuleBase::Memory::record("DensityMatrix::DMK", dmk.size() * local_size * sizeof(TK));
}

template <typename TK, typename TR>
DensityMatrix<TK, TR>::DensityMatrix(const Parallel_Orbitals* paraV_in, const int spin_mult, const int nspin)
    : pv(paraV_in), spin_mult(spin_mult), nspin(nspin > 0 ? nspin : spin_mult),
      _kvec_d({ModuleBase::Vector3<double>(0, 0, 0)}), _nk(1)
{
    ModuleBase::TITLE("DensityMatrix", "resize_gamma");
    this->dmk.resize(this->spin_mult);
    // Same size_t reason as the multi-k constructor above.
    const std::size_t local_size = dmk_element_count(this->pv);
    for (int ik = 0; ik < this->spin_mult; ik++)
    {
        this->dmk[ik].resize(local_size);
    }
    ModuleBase::Memory::record("DensityMatrix::DMK", this->dmk.size() * local_size * sizeof(TK));
}


// switch_dmr
template <typename TK, typename TR>
void DensityMatrix<TK, TR>::switch_dmr(const int mode)
{
    ModuleBase::TITLE("DensityMatrix", "switch_dmr");
    ModuleBase::timer::start("DensityMatrix", "switch_dmr");
    if (this->spin_mult == 2)
    {
        switch(mode)
        {
        case 0:
            // switch to original density matrix
            if (!this->dmr_tmp.empty() && this->dmr_origin.size() != 0)
            {
                this->dmr[0]->allocate(this->dmr_origin.data(), false);
                this->dmr_tmp.clear();
            }
            // else: do nothing
            break;
        case 1:
            // switch to total magnetization density matrix, dmr_up + dmr_down
            if(this->dmr_tmp.empty())
            {
                const std::size_t size = this->dmr[0]->get_nnr();
                this->dmr_tmp.resize(size);
                this->dmr_origin.resize(size);
                for (std::size_t i = 0; i < size; ++i)
                {
                    this->dmr_origin[i] = this->dmr[0]->get_wrapper()[i];
                    this->dmr_tmp[i] = this->dmr_origin[i] + this->dmr[1]->get_wrapper()[i];
                }
                this->dmr[0]->allocate(this->dmr_tmp.data(), false);
            }
            else
            {
                const std::size_t size = this->dmr[0]->get_nnr();
                for (std::size_t i = 0; i < size; ++i)
                {
                    this->dmr_tmp[i] = this->dmr_origin[i] + this->dmr[1]->get_wrapper()[i];
                }
            }
            break;
        case 2:
            // switch to magnetization density matrix, dmr_up - dmr_down
            if(this->dmr_tmp.empty())
            {
                const std::size_t size = this->dmr[0]->get_nnr();
                this->dmr_tmp.resize(size);
                this->dmr_origin.resize(size);
                for (std::size_t i = 0; i < size; ++i)
                {
                    this->dmr_origin[i] = this->dmr[0]->get_wrapper()[i];
                    this->dmr_tmp[i] = this->dmr_origin[i] - this->dmr[1]->get_wrapper()[i];
                }
                this->dmr[0]->allocate(this->dmr_tmp.data(), false);
            }
            else
            {
                const std::size_t size = this->dmr[0]->get_nnr();
                for (std::size_t i = 0; i < size; ++i)
                {
                    this->dmr_tmp[i] = this->dmr_origin[i] - this->dmr[1]->get_wrapper()[i];
                }
            }
            break;
        default:
            ModuleBase::WARNING_QUIT("density_matrix.cpp", "Unknown mode in switch_dmr");
        }
    }
    ModuleBase::timer::end("DensityMatrix", "switch_dmr");
}



// T of HContainer can be double or complex<double>
template class DensityMatrix<double, double>;               // Gamma-Only case
template class DensityMatrix<std::complex<double>, double>; // Multi-k case
template class DensityMatrix<std::complex<double>, std::complex<double>>; // For EXX in future

} // namespace module_dm
