#include "cal_pdos_lcao.h"
#include "cal_pdos.h"
#include "dos_energy_grid.h"
#include "project_pdos_lcao.h"
#include "source_base/constants.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"
#include "source_lcao/hamilt_lcao.h"

#include <cmath>
#include <exception>

namespace
{
const double* overlap_at(hamilt::Hamilt<double>* ham, int ik, int nspin)
{
    return dynamic_cast<const hamilt::HamiltLCAO<double, double>*>(ham)->getSk();
}

const std::complex<double>* overlap_at(hamilt::Hamilt<std::complex<double>>* ham, int ik, int nspin)
{
    if (nspin == 4)
    {
        hamilt::HamiltLCAO<std::complex<double>, std::complex<double>>* lcao
            = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, std::complex<double>>*>(ham);
        lcao->updateSk(ik, 1);
        return lcao->getSk();
    }
    hamilt::HamiltLCAO<std::complex<double>, double>* lcao
        = dynamic_cast<hamilt::HamiltLCAO<std::complex<double>, double>*>(ham);
    lcao->updateSk(ik, 1);
    return lcao->getSk();
}
}

namespace ModuleIO
{
template <typename T>
std::vector<ModuleBase::matrix> cal_pdos(
    const psi::Psi<T>* psi, hamilt::Hamilt<T>* p_ham,
    const Parallel_Orbitals& pv, const K_Vectors& kv, int nspin0, int nbands,
    const ModuleBase::matrix& ekb, const double& emax, const double& emin,
    const double& de, const double& sigma, int nlocal, int nspin,
    ModuleBase::PdosMethod method)
{
    int npoints = 0;
    int count = 0;
    try
    {
        const DosEnergyGrid grid = make_dos_energy_grid(emin, emax, de);
        npoints = grid.npoints;
        count = checked_dos_count(nlocal, npoints);
        checked_dos_count(nspin0, count);
    }
    catch (const std::exception& e) { ModuleBase::WARNING_QUIT("cal_pdos", e.what()); }
    std::vector<ModuleBase::matrix> spectra(nspin0);
    for (ModuleBase::matrix& spectrum : spectra) { spectrum.create(nlocal, npoints, true); }
    const Parallel_Blkcyclic& layout = pv.para_2d();
    std::vector<double> gaussian(npoints);
    const int saved_k = psi->get_current_k();
    try
    {
        for (int ik = 0; ik < kv.get_nks(); ++ik)
        {
            const T* sk = overlap_at(p_ham, ik, nspin);
            psi->fix_k(ik);
            const T* pointer = psi->get_pointer();
            const size_t local_count = static_cast<size_t>(psi->get_nbasis()) * psi->get_nbands();
            const std::vector<T> coefficients(pointer, pointer + local_count);
            const std::vector<double> weights = project_pdos_lcao(sk, coefficients, layout, nbands, method);
            const int spin = kv.isk[ik];
            for (int ib = 0; ib < nbands; ++ib)
            {
                const double energy = ekb(ik, ib) * ModuleBase::Ry_to_eV;
                cal_pdos_gaussian(gaussian, energy, emin, de, sigma, kv.wk[ik]);
                for (int io = 0; io < nlocal; ++io)
                {
                    if (!layout.in_this_processor(io, ib)) { continue; }
                    const int index = layout.irloc(io) + layout.nrloc() * layout.icloc(ib);
                    const double weight = weights[index];
                    double* spectrum = spectra[spin].c + static_cast<size_t>(io) * npoints;
                    BlasConnector::axpy(npoints, weight, gaussian.data(), 1, spectrum, 1);
                }
            }
        }
    }
    catch (const std::exception& e) { ModuleBase::WARNING_QUIT("cal_pdos", e.what()); }
    psi->fix_k(saved_k);
    for (ModuleBase::matrix& spectrum : spectra) { Parallel_Reduce::reduce_all(spectrum.c, count); }
    return spectra;
}

template std::vector<ModuleBase::matrix> cal_pdos(
    const psi::Psi<double>*, hamilt::Hamilt<double>*, const Parallel_Orbitals&,
    const K_Vectors&, int, int, const ModuleBase::matrix&, const double&, const double&,
    const double&, const double&, int, int, ModuleBase::PdosMethod);
template std::vector<ModuleBase::matrix> cal_pdos(
    const psi::Psi<std::complex<double>>*, hamilt::Hamilt<std::complex<double>>*, const Parallel_Orbitals&,
    const K_Vectors&, int, int, const ModuleBase::matrix&, const double&, const double&,
    const double&, const double&, int, int, ModuleBase::PdosMethod);
}
