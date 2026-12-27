#include "band_window.h"

#include "source_base/matrix.h"
#include "source_base/module_parallel/para_band_output.h"
#include "source_base/module_parallel/para_bridge.h"
#include "source_base/parallel_reduce.h"
#include "source_base/tool_quit.h"

#include <iomanip>
#include <sstream>

namespace elecstate
{
namespace
{

const int max_reported_kpoints = 4;

// With smearing, the highest computed band should be nearly empty.
std::vector<double> gather_top_occupations(const ModuleBase::matrix& wg,
                                           const K_Vectors* klist,
                                           const int nbands,
                                           bool& is_root)
{
    const Parallel::ParaBandOutput band_output(wg.nc, nbands, Parallel::make_band_world());
    const ModuleBase::matrix local_wg = band_output.gather_matrix(wg);
    const int nkstot = klist->get_nkstot();
    std::vector<double> occupations(nkstot, 0.0);

    const bool contribute = klist->para_k.rank_in_pool == 0 && band_output.band_group() == 0;
    // The representative rank of pool 0 is the global root.
    is_root = contribute && klist->para_k.my_pool == 0;
    if (contribute)
    {
        const int top = nbands - 1;
        for (int ik = 0; ik < wg.nr; ++ik)
        {
            if (klist->wk[ik] > 0.0)
            {
                const int global_k = klist->ik2iktot[ik];
                occupations[global_k] = local_wg(ik, top) / klist->wk[ik];
            }
        }
    }
    Parallel_Reduce::reduce_all(occupations.data(), nkstot);
    return occupations;
}

} // namespace

std::string analyze_band_window(const std::vector<double>& occupations, const int nspin)
{
    const int nkstot = static_cast<int>(occupations.size());
    const double empty_occ_thr = 1.0e-4;
    std::ostringstream warning_details;
    warning_details << "[BAND-WINDOW WARNING]\n"
                    << "The highest computed band has non-negligible occupation.\n"
                    << "The current band window may truncate occupied states.\n"
                    << std::fixed << std::setprecision(6);
    int warning_count = 0;
    for (int global_k = 0; global_k < nkstot; ++global_k)
    {
        const double occupation = occupations[global_k];
        if (occupation <= empty_occ_thr)
        {
            continue;
        }

        ++warning_count;
        if (warning_count <= max_reported_kpoints)
        {
            int kpoint = global_k + 1;
            int spin = 1;
            if (nspin == 2)
            {
                const int spin_kpoints = nkstot / 2;
                spin = global_k / spin_kpoints + 1;
                kpoint = global_k % spin_kpoints + 1;
            }
            warning_details << "spin=" << spin << ", k-point=" << kpoint << ", normalized occupation=" << occupation
                            << "\n";
        }
    }

    if (warning_count == 0)
    {
        return std::string();
    }
    if (warning_count > max_reported_kpoints)
    {
        warning_details << warning_count - max_reported_kpoints << " additional affected k-point(s) omitted.\n";
    }
    warning_details << "Increase NBANDS and repeat the calculation.\n"
                    << "Compare the occupations of the existing and newly included states.\n";
    return warning_details.str();
}

void report_band_window(const ElecState* pelec,
                        const Input_para& input,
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
    const std::vector<double> occupations = gather_top_occupations(pelec->wg, pelec->klist, input.nbands, is_root);
    const std::string warning = analyze_band_window(occupations, input.nspin);
    if (!is_root || warning.empty())
    {
        return;
    }
    screen_log << warning << std::flush;
    warning_log << warning << std::flush;
    running_log << warning << std::flush;
}
} // namespace elecstate
