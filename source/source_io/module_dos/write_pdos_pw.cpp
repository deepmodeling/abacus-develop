#include "write_pdos_pw.h"

#include "cal_dos.h"
#include "cal_pdos.h"
#include "write_pdos_text.h"
#include "source_base/parallel_common.h"
#include "source_io/module_output/write_notice.h"
#include "source_base/constants.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_pw/module_proj/direct_pdos.h"
#include "source_pw/module_proj/nao_pdos.h"

#include <cmath>
#include <exception>
#include <limits>

void ModuleIO::write_pdos_pw(const UnitCell& cell,
                            const psi::Psi<std::complex<double>>& wavefunctions,
                            const ModulePW::PW_Basis_K& basis,
                            const K_Vectors& kv,
                            const ModuleBase::matrix& eigenvalues,
                            const elecstate::Efermi& fermi,
                            const Input_para& input,
                            const System_para& system,
                            const DosOutput& output,
                            int istep,
                            std::ofstream& log)
{
    ModuleBase::timer::start("ModuleIO", "write_pdos_pw");
    if (output.method == PdosMethod::Mulliken)
    {
        ModuleBase::WARNING_QUIT("write_pdos_pw", "PW Mulliken PDOS is not implemented.");
    }
    if (output.method != PdosMethod::Direct || system.use_uspp || basis.gamma_only || wavefunctions.get_npol() != 1
        || wavefunctions.get_nk() != kv.get_nks() || input.bndpar != 1)
    {
        ModuleBase::WARNING_QUIT("write_pdos_pw",
            "PW PDOS requires norm-conserving collinear wavefunctions, full G storage, mem_saver 0 and bndpar 1.");
    }
    double emin = 0.0;
    double emax = 0.0;
    const int nbands = wavefunctions.get_nbands();
    const int nks = kv.get_nks();
    prepare_dos(log, fermi, eigenvalues, nks, nbands, input.dos_edelta_ev, input.dos_scale,
                emax, emin, system.dos_setemax, input.dos_emax_ev, system.dos_setemin,
                input.dos_emin_ev, system.two_fermi);
    if (!std::isfinite(emin) || !std::isfinite(emax) || emax < emin)
    {
        ModuleBase::WARNING_QUIT("write_pdos_pw", "Invalid PDOS energy range.");
    }
    const int npoints = static_cast<int>(std::floor((emax - emin) / input.dos_edelta_ev)) + 1;
    const double qmax = std::sqrt(basis.gk_ecut) * cell.tpiba;
    projectors::NaoPdos nao_projectors;
    nao_projectors.build(cell, input.orbital_dir, qmax, system.dq, system.myrank, log);
    const std::vector<projectors::PdosOrbital>& orbitals = nao_projectors.orbitals();
    const int norbitals = orbitals.size();
    const int nspin = input.nspin;
    const size_t spectra_count = static_cast<size_t>(nspin) * norbitals * npoints;
    if (spectra_count > static_cast<size_t>(std::numeric_limits<int>::max()))
    {
        ModuleBase::WARNING_QUIT("write_pdos_pw", "PDOS array is too large; reduce the energy mesh or orbital basis.");
    }
    std::vector<ModuleBase::matrix> spectra(nspin);
    for (ModuleBase::matrix& spectrum : spectra) { spectrum.create(norbitals, npoints, true); }
    const int saved_k = wavefunctions.get_current_k();
    const int stride = wavefunctions.get_nbasis();
    std::vector<double> gaussian(npoints);
    for (int ik = 0; ik < nks; ++ik)
    {
        wavefunctions.fix_k(ik);
        const int npw = basis.npwk[ik];
        std::vector<ModuleBase::Vector3<double>> gk(npw);
        for (int ig = 0; ig < npw; ++ig) { gk[ig] = basis.getgpluskcar(ik, ig); }
        const std::vector<std::complex<double>> phi = nao_projectors.evaluate(cell, gk);
        const std::vector<double> weights = projectors::direct_pdos(
            phi, wavefunctions.get_pointer(), npw, norbitals, nbands, stride);
        // Pool weights are replicated. Only one rank per pool accumulates
        // spectra before the world reduction, avoiding NPROC_IN_POOL factors.
        if (kv.para_k.rank_in_pool != 0) { continue; }
        const int spin = kv.isk[ik];
        for (int ib = 0; ib < nbands; ++ib)
        {
            const double eigenvalue = eigenvalues(ik, ib) * ModuleBase::Ry_to_eV;
            cal_pdos_gaussian(gaussian, eigenvalue, emin, input.dos_edelta_ev,
                              input.dos_sigma, kv.wk[ik]);
            for (int io = 0; io < norbitals; ++io)
            {
                const double weight = weights[io + ib * norbitals];
                double* orbital_spectrum = spectra[spin].c + static_cast<size_t>(io) * npoints;
                BlasConnector::axpy(npoints, weight, gaussian.data(), 1, orbital_spectrum, 1);
            }
        }
    }
    wavefunctions.fix_k(saved_k);
    const int spectrum_size = norbitals * npoints;
    for (ModuleBase::matrix& spectrum : spectra)
    {
        Parallel_Reduce::reduce_all(spectrum.c, spectrum_size);
    }
    std::string error;
    if (system.myrank == 0)
    {
        std::vector<PdosAtom> atoms(cell.nat);
        for (int io = 0; io < norbitals; ++io)
        {
            const projectors::PdosOrbital& orbital = orbitals[io];
            PdosAtom& atom = atoms[orbital.atom];
            if (atom.channels.empty())
            {
                atom.first = io;
                atom.species = cell.atoms[orbital.species].label;
            }
            atom.channels.emplace_back(orbital.l, orbital.m);
        }
        try
        {
            if (output.format == 2)
            {
                const std::string path = system.global_dos_dir + "pdos.npy";
                write_pdos_npy(atoms, spectra, nspin, emin, input.dos_edelta_ev, path);
                write_notice(log, "PDOS", path);
            }
            else
            {
                write_pdos_text(atoms, spectra.data(), nspin, npoints, emin,
                    input.dos_edelta_ev, system.global_dos_dir, istep,
                    input.out_app_flag, input.out_dos[1], log);
            }
        }
        catch (const std::exception& e) { error = e.what(); }
    }
    Parallel_Common::bcast_string(error);
    if (!error.empty()) { ModuleBase::WARNING_QUIT("write_pdos_pw", error); }
    ModuleBase::timer::end("ModuleIO", "write_pdos_pw");
}
