#include "band_window.h"

#include "elecstate.h"
#include "source_base/constants.h"
#include "source_base/module_parallel/para_band_output.h"
#include "source_base/module_parallel/para_bridge.h"
#include "source_base/module_parallel/para_mpi_func.h"
#include "source_base/tool_quit.h"
#include "source_io/module_parameter/input_parameter.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <numeric>
#include <sstream>

namespace elecstate
{
namespace
{

int boundary_group_start(const ModuleBase::matrix& ekb,
                         const int ik,
                         const double degeneracy_tolerance)
{
    int first = ekb.nc - 1;
    while (first > 0)
    {
        const double splitting = std::abs(ekb(ik, first - 1) - ekb(ik, first));
        if (splitting > degeneracy_tolerance)
        {
            break;
        }
        --first;
    }
    return first;
}

void append_finding(std::ostringstream& output, const BandWindowFinding& finding)
{
    output << "spin=" << finding.spin + 1 << ", k-point=" << finding.kpoint << ", direct=(" << std::fixed
           << std::setprecision(3) << finding.direct[0] << "," << finding.direct[1] << "," << finding.direct[2]
           << ")\n";
    output << "Highest computed band: " << finding.highest_band << "\n";
    output << std::setprecision(6) << "Band energy: " << finding.energy * ModuleBase::Ry_to_eV << " eV\n";
    output << "Fermi energy: " << finding.fermi_energy * ModuleBase::Ry_to_eV << " eV\n";
    output << "Weighted occupation: " << finding.weighted_occupation << "\n";
    output << "Normalized occupation: " << finding.normalized_occupation << "\n";
    if (finding.first_band_in_group < finding.highest_band)
    {
        output << "Boundary group: bands " << finding.first_band_in_group << "-" << finding.highest_band << "\n";
    }
    if (finding.partial)
    {
        output << "The highest computed band is partially occupied.\n";
    }
}

void append_findings(std::ostringstream& output,
                     const std::vector<BandWindowFinding>& findings,
                     const int max_reported_kpoints)
{
    const int report_count = std::min(static_cast<int>(findings.size()), max_reported_kpoints);
    for (int i = 0; i < report_count; ++i)
    {
        append_finding(output, findings[i]);
        output << "\n";
    }
    const int omitted = static_cast<int>(findings.size()) - report_count;
    if (omitted > 0)
    {
        output << omitted << " additional affected k-point(s) omitted from this summary.\n\n";
    }
}

} // namespace

BandWindowReport analyze_band_window(const ModuleBase::matrix& ekb,
                                     const ModuleBase::matrix& wg,
                                     const std::vector<BandWindowKPoint>& kpoints,
                                     const BandWindowConfig& config)
{
    if (ekb.nr != wg.nr || ekb.nc != wg.nc || ekb.nr != static_cast<int>(kpoints.size()) || ekb.nc <= 0)
    {
        ModuleBase::WARNING_QUIT("analyze_band_window", "inconsistent eigenvalue, occupation, and k-point layouts");
    }
    if (config.nspin != 1 && config.nspin != 2 && config.nspin != 4)
    {
        ModuleBase::WARNING_QUIT("analyze_band_window", "nspin must be 1, 2, or 4");
    }

    BandWindowReport report;
    const double degeneracy_tolerance =
        std::max(1.0e-4 / ModuleBase::Ry_to_eV, 0.1 * config.smearing_sigma);
    const double energy_margin = 5.0 * config.smearing_sigma;

    for (int ik = 0; ik < ekb.nr; ++ik)
    {
        const BandWindowKPoint& kpoint = kpoints[ik];
        if (kpoint.weight <= 0.0)
        {
            ModuleBase::WARNING_QUIT("analyze_band_window", "k-point weights must be positive");
        }

        const int top = ekb.nc - 1;
        // K_Vectors::wk already includes the spin-degeneracy normalization.
        const double normalized_occupation = wg(ik, top) / kpoint.weight;
        if (normalized_occupation <= config.empty_occupation_tolerance
            || ekb(ik, top) >= kpoint.fermi_energy + energy_margin)
        {
            continue;
        }

        const bool partial = normalized_occupation < config.full_occupation_threshold;
        const bool warn = !config.converged
                          || (normalized_occupation > config.partial_occupation_threshold && partial);
        const int first = boundary_group_start(ekb, ik, degeneracy_tolerance);
        const bool report_full = config.converged && !partial && first < top;
        if (!warn && !report_full)
        {
            continue;
        }

        BandWindowFinding finding;
        finding.spin = kpoint.spin;
        finding.kpoint = kpoint.index;
        finding.direct = kpoint.direct;
        finding.highest_band = top + 1;
        finding.first_band_in_group = first + 1;
        finding.energy = ekb(ik, top);
        finding.fermi_energy = kpoint.fermi_energy;
        finding.weighted_occupation = wg(ik, top);
        finding.normalized_occupation = normalized_occupation;
        finding.partial = partial;
        if (warn)
        {
            report.warnings.push_back(finding);
        }
        else
        {
            report.infos.push_back(finding);
        }
    }
    return report;
}

std::string format_band_window_summary(const BandWindowReport& report)
{
    std::ostringstream output;
    if (!report.warnings.empty())
    {
        output << "[BAND-WINDOW WARNING] Occupied states reach the NBANDS boundary at "
               << report.warnings.size() << " k-point(s).\n"
               << "The current band window may be incomplete. See the running log and warning log for details.\n"
               << "Increase NBANDS and compare the occupations of existing and newly included states.\n";
    }
    return output.str();
}

std::string format_band_window_details(const BandWindowReport& report,
                                       const bool converged,
                                       const int max_reported_kpoints)
{
    std::ostringstream output;
    if (!report.warnings.empty())
    {
        output << "[BAND-WINDOW WARNING]\n";
        if (!converged)
        {
            output << "SCF did not converge, and the highest computed band has non-negligible occupation.\n";
        }
        output << "The current band window may truncate occupied states.\n"
               << "The continuation outside the computed window is unknown.\n\n";
        append_findings(output, report.warnings, max_reported_kpoints);
        output << "Increase NBANDS and repeat the calculation.\n"
               << "Compare the occupations of the existing bands and the newly included states, especially near "
                  "the Fermi level.\n"
               << "Repeat this check until no occupied state reaches the band-window boundary, and verify that "
                  "the density and total energy are stable.\n";
    }

    if (!report.infos.empty())
    {
        if (!report.warnings.empty())
        {
            output << "\n";
        }
        output << "[BAND-WINDOW INFO]\n"
               << "The highest computed band is occupied and belongs to a near-degenerate group reaching the "
                  "NBANDS boundary.\n"
               << "The current spectrum alone cannot establish whether this group continues into uncomputed "
                  "states.\n\n";
        append_findings(output, report.infos, max_reported_kpoints);
        output << "Consider a verification calculation with more bands.\n"
               << "Compare the occupations of the shared states and the newly included states before deciding "
                  "whether the current NBANDS is sufficient.\n";
    }
    return output.str();
}

namespace
{
struct BandWindowData
{
    ModuleBase::matrix ekb;
    ModuleBase::matrix wg;
    std::vector<BandWindowKPoint> kpoints;
};

std::vector<double> gather_band_window_records(const ModuleBase::matrix& ekb,
                                               const ModuleBase::matrix& wg,
                                               const K_Vectors* klist,
                                               const int global_nbands,
                                               bool& is_root)
{
    const Parallel::ParaWorld band_world = Parallel::make_band_world();
    const Parallel::ParaWorld pw_world = Parallel::make_pw_world();
    const Parallel::ParaBandOutput band_output(ekb.nc, global_nbands, band_world);
    const ModuleBase::matrix local_ekb = band_output.gather_matrix(ekb);
    const ModuleBase::matrix local_wg = band_output.gather_matrix(wg);

    const int record_size = 6 + 2 * global_nbands;
    std::vector<double> local_records;
    const bool contribute = pw_world.rank() == 0 && band_world.rank() == 0;
    if (contribute)
    {
        local_records.reserve(static_cast<std::size_t>(ekb.nr) * record_size);
        for (int ik = 0; ik < ekb.nr; ++ik)
        {
            local_records.push_back(static_cast<double>(klist->ik2iktot[ik]));
            local_records.push_back(klist->wk[ik]);
            local_records.push_back(klist->kvec_d[ik].x);
            local_records.push_back(klist->kvec_d[ik].y);
            local_records.push_back(klist->kvec_d[ik].z);
            local_records.push_back(static_cast<double>(klist->isk[ik]));
            for (int ib = 0; ib < global_nbands; ++ib)
            {
                local_records.push_back(local_ekb(ik, ib));
            }
            for (int ib = 0; ib < global_nbands; ++ib)
            {
                local_records.push_back(local_wg(ik, ib));
            }
        }
    }

#ifdef __MPI
    const Parallel::ParaWorld world = Parallel::ParaWorld::make_mpi("band_window", MPI_COMM_WORLD);
#else
    const Parallel::ParaWorld world = Parallel::ParaWorld::serial("band_window");
#endif
    int local_count = static_cast<int>(local_records.size());
    std::vector<int> counts(world.size(), 0);
    Parallel::allgather_int(local_count, counts.data(), world);
    std::vector<int> offsets(world.size(), 0);
    for (int rank = 1; rank < world.size(); ++rank)
    {
        offsets[rank] = offsets[rank - 1] + counts[rank - 1];
    }
    const int total_count = std::accumulate(counts.begin(), counts.end(), 0);
    std::vector<double> gathered(static_cast<std::size_t>(total_count), 0.0);
    Parallel::allgatherv_double(local_records.data(),
                                local_count,
                                gathered.data(),
                                counts.data(),
                                offsets.data(),
                                world);
    is_root = world.rank() == 0;
    return gathered;
}

BandWindowData unpack_band_window_records(const std::vector<double>& records,
                                          const K_Vectors* klist,
                                          const Efermi& efermi,
                                          const int global_nbands,
                                          const int nspin)
{
    const int nkstot = klist->get_nkstot();
    const int record_size = 6 + 2 * global_nbands;
    BandWindowData data;
    data.ekb.create(nkstot, global_nbands);
    data.wg.create(nkstot, global_nbands);
    data.kpoints.resize(nkstot);
    std::vector<bool> filled(nkstot, false);
    std::size_t cursor = 0;
    while (cursor < records.size())
    {
        const std::size_t record_start = cursor;
        const int global_k = static_cast<int>(records[cursor++]);
        if (global_k < 0 || global_k >= nkstot || filled[global_k])
        {
            ModuleBase::WARNING_QUIT("unpack_band_window_records", "invalid or duplicate global k-point record");
        }
        BandWindowKPoint& kpoint = data.kpoints[global_k];
        kpoint.weight = records[cursor++];
        kpoint.direct[0] = records[cursor++];
        kpoint.direct[1] = records[cursor++];
        kpoint.direct[2] = records[cursor++];
        kpoint.spin = static_cast<int>(records[cursor++]);
        kpoint.index = global_k + 1;
        if (nspin == 2 && kpoint.spin == 1)
        {
            kpoint.index = global_k - klist->get_nkstot_nospin() + 1;
        }
        if (efermi.two_efermi)
        {
            kpoint.fermi_energy = kpoint.spin == 0 ? efermi.ef_up : efermi.ef_dw;
        }
        else
        {
            kpoint.fermi_energy = efermi.ef;
        }
        for (int ib = 0; ib < global_nbands; ++ib)
        {
            data.ekb(global_k, ib) = records[cursor++];
        }
        for (int ib = 0; ib < global_nbands; ++ib)
        {
            data.wg(global_k, ib) = records[cursor++];
        }
        if (cursor - record_start != static_cast<std::size_t>(record_size))
        {
            ModuleBase::WARNING_QUIT("unpack_band_window_records", "inconsistent global k-point record size");
        }
        filled[global_k] = true;
    }
    if (std::find(filled.begin(), filled.end(), false) != filled.end())
    {
        ModuleBase::WARNING_QUIT("unpack_band_window_records", "incomplete distributed band-window data");
    }
    return data;
}

void write_band_window_report(const BandWindowReport& report,
                              const BandWindowConfig& config,
                              std::ostream& running_log,
                              std::ostream& warning_log,
                              std::ostream& screen_log)
{
    if (!report.warnings.empty())
    {
        screen_log << format_band_window_summary(report) << std::flush;
        BandWindowReport warning_report;
        warning_report.warnings = report.warnings;
        warning_log << format_band_window_details(warning_report, config.converged, config.max_reported_kpoints)
                    << std::flush;
    }
    if (!report.warnings.empty() || !report.infos.empty())
    {
        running_log << format_band_window_details(report, config.converged, config.max_reported_kpoints)
                    << std::flush;
    }
}
} // namespace

void report_band_window(const ElecState* pelec,
                        const Input_para& input,
                        const bool converged,
                        std::ostream& running_log,
                        std::ostream& warning_log,
                        std::ostream& screen_log)
{
    const bool scf_calculation = input.calculation == "scf" || input.calculation == "relax"
                                 || input.calculation == "cell-relax" || input.calculation == "md";
    if (!scf_calculation || input.esolver_type != "ksdft" || input.smearing_method == "fixed")
    {
        return;
    }
    if (pelec == nullptr || input.nbands <= 0)
    {
        ModuleBase::WARNING_QUIT("report_band_window", "invalid band-window diagnostic input");
    }
    if (pelec->skip_weights)
    {
        return;
    }
    if (pelec->klist == nullptr)
    {
        ModuleBase::WARNING_QUIT("report_band_window", "invalid band-window diagnostic input");
    }

    BandWindowConfig config;
    config.converged = converged;
    config.nspin = input.nspin;
    config.smearing_sigma = input.smearing_sigma;
    bool is_root = false;
    const std::vector<double> records = gather_band_window_records(pelec->ekb, pelec->wg, pelec->klist,
                                                                    input.nbands, is_root);
    if (!is_root)
    {
        return;
    }
    const BandWindowData data = unpack_band_window_records(records, pelec->klist, pelec->eferm,
                                                            input.nbands, config.nspin);
    const BandWindowReport report = analyze_band_window(data.ekb, data.wg, data.kpoints, config);
    write_band_window_report(report, config, running_log, warning_log, screen_log);
}
} // namespace elecstate
