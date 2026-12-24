#include "write_pdos_pw.h"

#include "cal_dos.h"
#include "source_base/constants.h"
#include "source_base/fs_compat.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/parallel_reduce.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_pw/module_proj/lowdin_pdos.h"
#include "source_pw/module_proj/nao_pdos.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>

namespace
{
void check_stream(const std::ofstream& stream, const std::string& path, std::ofstream& log)
{
    if (!stream)
    {
        ModuleBase::WARNING_QUIT("write_pdos_pw", "Cannot write PW PDOS file: " + path);
    }
    const std::string absolute_path = ModuleBase::absolute_path_for_log(path);
    log << " Write PW PDOS to file: " << absolute_path << std::endl;
}
} // namespace

void ModuleIO::write_pdos_pw(const UnitCell& cell,
                            const psi::Psi<std::complex<double>>& wavefunctions,
                            const ModulePW::PW_Basis_K& basis,
                            const K_Vectors& kv,
                            const ModuleBase::matrix& eigenvalues,
                            const ModuleBase::matrix& occupations,
                            const elecstate::Efermi& fermi,
                            const Input_para& input,
                            const System_para& system,
                            std::ofstream& log)
{
    ModuleBase::timer::start("ModuleIO", "write_pdos_pw");
    if (system.use_uspp || basis.gamma_only || wavefunctions.get_npol() != 1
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
    std::vector<double> spectra(spectra_count, 0.0);
    const size_t total_count = static_cast<size_t>(nspin) * npoints;
    std::vector<double> total(total_count, 0.0);
    double statistics[4] = {0.0, 0.0, 0.0, 0.0};
    int rank_min = norbitals;
    int rank_max = 0;
    double overlap_min = std::numeric_limits<double>::max();
    double overlap_max = 0.0;
    double weight_max = 0.0;
    const double rtol = 1.0e-10;
    const std::complex<double> one(1.0, 0.0);
    const std::complex<double> zero(0.0, 0.0);
    const int saved_k = wavefunctions.get_current_k();
    const int stride = wavefunctions.get_nbasis();
    const double gaussian_norm = std::sqrt(ModuleBase::TWO_PI) * input.dos_sigma;
    std::vector<double> gaussian(npoints);
    for (int ik = 0; ik < nks; ++ik)
    {
        wavefunctions.fix_k(ik);
        const int npw = basis.npwk[ik];
        std::vector<ModuleBase::Vector3<double>> gk(npw);
        for (int ig = 0; ig < npw; ++ig) { gk[ig] = basis.getgpluskcar(ik, ig); }
        const std::vector<std::complex<double>> phi = nao_projectors.evaluate(cell, gk);
        const size_t square = static_cast<size_t>(norbitals) * norbitals;
        std::vector<std::complex<double>> overlap(square, zero);
        const size_t projection_count = static_cast<size_t>(norbitals) * nbands;
        std::vector<std::complex<double>> projections(projection_count, zero);
        if (npw > 0)
        {
            BlasConnector::gemm_cm('C', 'N', norbitals, norbitals, npw, one, phi.data(), npw,
                                   phi.data(), npw, zero, overlap.data(), norbitals);
            BlasConnector::gemm_cm('C', 'N', norbitals, nbands, npw, one, phi.data(), npw,
                                   wavefunctions.get_pointer(), stride, zero, projections.data(), norbitals);
        }
        const int overlap_size = overlap.size();
        const int projections_size = projections.size();
        Parallel_Reduce::reduce_pool(overlap.data(), overlap_size);
        Parallel_Reduce::reduce_pool(projections.data(), projections_size);
        const projectors::LowdinPdos pdos = projectors::lowdin_pdos(overlap, projections, norbitals, nbands, rtol);
        rank_min = std::min(rank_min, pdos.rank);
        rank_max = std::max(rank_max, pdos.rank);
        overlap_min = std::min(overlap_min, pdos.smallest_eigenvalue);
        overlap_max = std::max(overlap_max, pdos.largest_eigenvalue);
        // Pool overlaps are replicated. Only one rank per pool accumulates
        // spectra before the world reduction, avoiding NPROC_IN_POOL factors.
        if (kv.para_k.rank_in_pool != 0) { continue; }
        const int spin = kv.isk[ik];
        for (int ib = 0; ib < nbands; ++ib)
        {
            double projected_norm = 0.0;
            for (int io = 0; io < norbitals; ++io)
            {
                projected_norm += pdos.weights[io + ib * norbitals];
            }
            if (!std::isfinite(projected_norm) || projected_norm > 1.0 + 1.0e-5)
            {
                ModuleBase::WARNING_QUIT("write_pdos_pw", "Projected state norm exceeds one; check PW normalization.");
            }
            weight_max = std::max(weight_max, projected_norm);
            statistics[0] += occupations(ik, ib);
            statistics[1] += occupations(ik, ib) * projected_norm;
            statistics[2] += kv.wk[ik];
            statistics[3] += kv.wk[ik] * projected_norm;
            const double eigenvalue = eigenvalues(ik, ib) * ModuleBase::Ry_to_eV;
            for (int ie = 0; ie < npoints; ++ie)
            {
                const double energy = emin + ie * input.dos_edelta_ev;
                const double x = (energy - eigenvalue) / input.dos_sigma;
                gaussian[ie] = kv.wk[ik] * std::exp(-0.5 * x * x) / gaussian_norm;
                total[spin * npoints + ie] += gaussian[ie];
            }
            for (int io = 0; io < norbitals; ++io)
            {
                const size_t offset = (static_cast<size_t>(spin) * norbitals + io) * npoints;
                const double weight = pdos.weights[io + ib * norbitals];
                double* orbital_spectrum = spectra.data() + offset;
                BlasConnector::axpy(npoints, weight, gaussian.data(), 1, orbital_spectrum, 1);
            }
        }
    }
    wavefunctions.fix_k(saved_k);
    const int spectra_size = spectra.size();
    const int total_size = total.size();
    Parallel_Reduce::reduce_all(spectra.data(), spectra_size);
    Parallel_Reduce::reduce_all(total.data(), total_size);
    Parallel_Reduce::reduce_all(statistics, 4);
    Parallel_Reduce::reduce_min(rank_min);
    Parallel_Reduce::reduce_max(rank_max);
    Parallel_Reduce::reduce_min(overlap_min);
    Parallel_Reduce::reduce_max(overlap_max);
    Parallel_Reduce::reduce_max(weight_max);
    if (system.myrank == 0)
    {
        for (int spin = 0; spin < nspin; ++spin)
        {
            double ef = fermi.ef * ModuleBase::Ry_to_eV;
            if (system.two_fermi)
            {
                const double spin_fermi = spin == 0 ? fermi.ef_up : fermi.ef_dw;
                ef = spin_fermi * ModuleBase::Ry_to_eV;
            }
            const std::string tag = std::to_string(spin + 1) + ".txt";
            const std::string orbital_path = system.global_dos_dir + "pw_pdos_s" + tag;
            std::ofstream out(orbital_path.c_str());
            out << std::setprecision(12) << std::scientific;
            out << "# PW NAO Lowdin PDOS; energy in eV, PDOS in states/eV/cell\n"
                << "# E_Fermi_eV " << ef << "\n"
                << "# energy_eV atom species l zeta m pdos\n";
            for (int io = 0; io < norbitals; ++io)
            {
                const projectors::PdosOrbital& orbital = orbitals[io];
                const int m = orbital.m % 2 == 0 ? -orbital.m / 2 : (orbital.m + 1) / 2;
                for (int ie = 0; ie < npoints; ++ie)
                {
                    const size_t index = (static_cast<size_t>(spin) * norbitals + io) * npoints + ie;
                    const double energy = emin + ie * input.dos_edelta_ev;
                    out << energy << ' ' << orbital.atom + 1 << ' ' << cell.atoms[orbital.species].label
                        << ' ' << orbital.l << ' ' << orbital.zeta + 1 << ' ' << m << ' ' << spectra[index] << '\n';
                }
            }
            out.close();
            check_stream(out, orbital_path, log);
            const std::string total_path = system.global_dos_dir + "pw_pdos_totals" + tag;
            std::ofstream sums(total_path.c_str());
            sums << std::setprecision(12) << std::scientific;
            sums << "# E_Fermi_eV " << ef << "\n# energy_eV tdos projected_dos residual_dos\n";
            for (int ie = 0; ie < npoints; ++ie)
            {
                double projected = 0.0;
                for (int io = 0; io < norbitals; ++io)
                {
                    const size_t index = (static_cast<size_t>(spin) * norbitals + io) * npoints + ie;
                    projected += spectra[index];
                }
                const double tdos = total[spin * npoints + ie];
                const double energy = emin + ie * input.dos_edelta_ev;
                sums << energy << ' ' << tdos << ' ' << projected << ' ' << tdos - projected << '\n';
            }
            sums.close();
            check_stream(sums, total_path, log);
        }
        const std::string diagnostics_path = system.global_dos_dir + "pw_pdos_projection.txt";
        std::ofstream diagnostics(diagnostics_path.c_str());
        diagnostics << std::setprecision(12) << "# Normalized atomic overlap; relative pseudoinverse threshold\n"
                    << "relative_threshold " << rtol << "\norbitals " << norbitals
                    << "\nrank_min " << rank_min << "\nrank_max " << rank_max
                    << "\noverlap_eigenvalue_min " << overlap_min << "\noverlap_eigenvalue_max " << overlap_max
                    << "\nmaximum_state_projectability " << weight_max << '\n';
        if (statistics[0] > 0.0)
        {
            diagnostics << "occupied_spilling " << 1.0 - statistics[1] / statistics[0] << '\n';
        }
        if (statistics[2] > 0.0)
        {
            diagnostics << "all_bands_spilling " << 1.0 - statistics[3] / statistics[2] << '\n';
        }
        diagnostics.close();
        check_stream(diagnostics, diagnostics_path, log);
    }
    ModuleBase::timer::end("ModuleIO", "write_pdos_pw");
}
