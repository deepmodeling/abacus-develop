#include "band_window.h"

#include "source_base/constants.h"
#include "source_base/matrix.h"
#include "source_base/module_parallel/para_band_output.h"
#include "source_base/module_parallel/para_bridge.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>

namespace elecstate
{
namespace
{

const int max_reported_kpoints = 4;

// Each global k point needs only its highest-band occupation and a flag for
// near-degeneracy of the highest two bands.
std::vector<double> gather_band_window_records(const ModuleBase::matrix& ekb,
                                               const ModuleBase::matrix& wg,
                                               const K_Vectors* klist,
                                               const int nbands,
                                               const double smearing_sigma,
                                               bool& is_root)
{
    const Parallel::ParaBandOutput band_output(ekb.nc, nbands, Parallel::make_band_world());
    const ModuleBase::matrix local_ekb = band_output.gather_matrix(ekb);
    const ModuleBase::matrix local_wg = band_output.gather_matrix(wg);
    const int nkstot = klist->get_nkstot();
    std::vector<double> records(2 * nkstot, 0.0);

    const double absolute_thr = 1.0e-4 / ModuleBase::Ry_to_eV;
    const double smearing_thr = 0.1 * smearing_sigma;
    const double degeneracy_thr = std::max(absolute_thr, smearing_thr);
    const bool contribute = klist->para_k.rank_in_pool == 0 && band_output.band_group() == 0;
    // The representative rank of pool 0 is the global root.
    is_root = contribute && klist->para_k.my_pool == 0;
    if (contribute)
    {
        for (int ik = 0; ik < ekb.nr; ++ik)
        {
            const int global_k = klist->ik2iktot[ik];
            const int top = nbands - 1;
            if (klist->wk[ik] > 0.0)
            {
                records[2 * global_k] = local_wg(ik, top) / klist->wk[ik];
            }
            if (nbands > 1)
            {
                const double splitting = std::abs(local_ekb(ik, top - 1) - local_ekb(ik, top));
                records[2 * global_k + 1] = splitting <= degeneracy_thr ? 1.0 : 0.0;
            }
        }
    }
    const int record_count = static_cast<int>(records.size());
    Parallel_Reduce::reduce_all(records.data(), record_count);
    return records;
}

} // namespace

std::pair<int, int> analyze_band_window(const std::vector<double>& records,
                                        const int nkstot,
                                        const int nspin,
                                        const bool converged,
                                        std::ostream& warning_details,
                                        std::ostream& info_details)
{
    if (nkstot <= 0 || records.size() != static_cast<std::size_t>(2 * nkstot))
    {
        ModuleBase::WARNING_QUIT("analyze_band_window", "inconsistent band-window record size");
    }

    const double empty_occ_thr = 1.0e-4;
    const double partial_occ_thr = 1.0e-3;
    const double full_occ_thr = 0.99;
    int warning_count = 0;
    int info_count = 0;
    for (int global_k = 0; global_k < nkstot; ++global_k)
    {
        const double occupation = records[2 * global_k];
        if (occupation <= empty_occ_thr)
        {
            continue;
        }
        const bool partial = occupation < full_occ_thr;
        const bool warn = !converged || (occupation > partial_occ_thr && partial);
        const bool degenerate = records[2 * global_k + 1] > 0.5;
        const bool report_full = converged && !partial && degenerate;
        if (!warn && !report_full)
        {
            continue;
        }

        std::ostream& details = warn ? warning_details : info_details;
        int& count = warn ? warning_count : info_count;
        ++count;
        if (count == 1)
        {
            if (warn)
            {
                details << "[BAND-WINDOW WARNING]\n";
                if (!converged)
                {
                    details << "SCF did not converge.\n";
                }
                details << "The current band window may truncate occupied states.\n";
            }
            else
            {
                details << "[BAND-WINDOW INFO]\n"
                        << "The highest two computed bands are occupied and near-degenerate.\n"
                        << "The group may continue into uncomputed states.\n";
            }
            details << std::fixed << std::setprecision(6);
        }
        if (count <= max_reported_kpoints)
        {
            int kpoint = global_k + 1;
            int spin = 1;
            if (nspin == 2)
            {
                const int spin_kpoints = nkstot / 2;
                spin = global_k / spin_kpoints + 1;
                kpoint = global_k % spin_kpoints + 1;
            }
            details << "spin=" << spin << ", k-point=" << kpoint << ", normalized occupation=" << occupation << "\n";
        }
    }

    if (warning_count > max_reported_kpoints)
    {
        warning_details << warning_count - max_reported_kpoints << " additional affected k-point(s) omitted.\n";
    }
    if (warning_count > 0)
    {
        warning_details << "Increase NBANDS and repeat the calculation.\n"
                        << "Compare the occupations of the existing and newly included states.\n";
    }
    if (info_count > max_reported_kpoints)
    {
        info_details << info_count - max_reported_kpoints << " additional affected k-point(s) omitted.\n";
    }
    if (info_count > 0)
    {
        info_details << "Consider a verification calculation with more bands and compare the occupations.\n";
    }
    return std::make_pair(warning_count, info_count);
}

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
    if (pelec == nullptr || input.nbands <= 0 || pelec->klist == nullptr)
    {
        ModuleBase::WARNING_QUIT("report_band_window", "invalid band-window diagnostic input");
    }
    if (pelec->skip_weights)
    {
        return;
    }

    bool is_root = false;
    const std::vector<double> records = gather_band_window_records(
        pelec->ekb, pelec->wg, pelec->klist, input.nbands, input.smearing_sigma, is_root);
    std::ostringstream warning_details;
    std::ostringstream info_details;
    const std::pair<int, int> counts = analyze_band_window(
        records, pelec->klist->get_nkstot(), input.nspin, converged, warning_details, info_details);
    if (!is_root)
    {
        return;
    }
    if (counts.first > 0)
    {
        screen_log << "[BAND-WINDOW WARNING] Occupied states reach the NBANDS boundary at " << counts.first
                   << " k-point(s). See the running log and warning log for details.\n"
                   << "Increase NBANDS and compare the occupations of existing and newly included states.\n"
                   << std::flush;
        warning_log << warning_details.str() << std::flush;
        running_log << warning_details.str();
    }
    if (counts.first > 0 && counts.second > 0)
    {
        running_log << "\n";
    }
    if (counts.second > 0)
    {
        running_log << info_details.str();
    }
    running_log << std::flush;
}
} // namespace elecstate
