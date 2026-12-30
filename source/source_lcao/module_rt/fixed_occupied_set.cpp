#include "fixed_occupied_set.h"

#include "source_base/parallel_blkcyc.h"
#include "source_base/parallel_device.h"

#include <algorithm>
#include <cmath>
#include <ostream>
#include <sstream>
#include <stdexcept>

namespace module_rt
{
void FixedOccupiedSet::prepare(ModuleBase::matrix& wg,
                               const std::vector<double>& wk,
                               double cutoff,
                               const Parallel_Blkcyclic& layout,
                               std::ostream& log)
{
    if (!bands_.empty())
    {
        if (wg.nc != nbands_ || wg.nr != static_cast<int>(bands_.size())
            || !std::equal(weights_.begin(), weights_.end(), wg.c))
        {
            throw std::logic_error("RT occupation weights changed after freezing");
        }
        return;
    }
    if (wg.nc <= 0 || wg.nr <= 0 || wk.size() < static_cast<std::size_t>(wg.nr)
        || !(cutoff >= 0.0 && cutoff < 1.0))
    {
        throw std::invalid_argument("Invalid RT occupation layout or cutoff");
    }
    const std::size_t size = static_cast<std::size_t>(wg.nr) * wg.nc;
    std::vector<double> accepted(wg.c, wg.c + size);
    std::vector<OccupiedBands> bands(wg.nr);
    double discarded = 0.0;
    int smallest = wg.nc;
    int largest = 0;
    for (int ik = 0; ik < wg.nr; ++ik)
    {
        if (!std::isfinite(wk[ik]) || wk[ik] < 0.0)
        {
            throw std::invalid_argument("Invalid RT k-point weight");
        }
        // ABACUS includes both k weight and spin multiplicity in wk.
        const double threshold = cutoff * wk[ik];
        for (int ib = 0; ib < wg.nc; ++ib)
        {
            double& weight = accepted[static_cast<std::size_t>(ik) * wg.nc + ib];
            if (!std::isfinite(weight) || weight < 0.0)
            {
                throw std::invalid_argument("Occupied propagation requires finite nonnegative occupation weights");
            }
            if (weight <= threshold)
            {
                discarded += weight;
                weight = 0.0;
            }
            else
            {
                bands[ik].indices.push_back(ib);
                bands[ik].weights.push_back(weight);
            }
        }
        const int count = bands[ik].indices.size();
        smallest = std::min(smallest, count);
        largest = std::max(largest, count);
    }
    if (largest == 0 && discarded > 0.0)
    {
        throw std::invalid_argument("td_occ_thr removed all occupied bands");
    }
#ifdef __MPI
    // Compare the full-width weights before entering any variable-size
    // collective. A disagreement at the cutoff could otherwise hang a pool.
    if (!layout.is_serial())
    {
        const MPI_Comm comm = layout.comm();
        std::vector<double> reference(wg.nc);
        double mismatch = 0.0;
        for (int ik = 0; ik < wg.nr; ++ik)
        {
            const double* row = accepted.data() + static_cast<std::size_t>(ik) * wg.nc;
            std::copy_n(row, wg.nc, reference.begin());
            Parallel_Common::bcast_data(reference.data(), wg.nc, comm, 0);
            if (!std::equal(reference.begin(), reference.end(), row))
            {
                mismatch = 1.0;
            }
        }
        Parallel_Common::reduce_data(&mismatch, 1, comm);
        if (mismatch != 0.0)
        {
            throw std::logic_error("Inconsistent RT occupations across the matrix process grid");
        }
    }
#endif
    std::ostringstream message;
    message.precision(15);
    message << " RT occupied set: occupied bands per k = " << smallest << " to " << largest
            << ", discarded electron weight = " << discarded;
    log << message.str() << std::endl;
    std::copy(accepted.begin(), accepted.end(), wg.c);
    weights_.swap(accepted);
    bands_.swap(bands);
    nbands_ = wg.nc;
}

const OccupiedBands* FixedOccupiedSet::at(int ik) const
{
    return bands_.empty() ? nullptr : &bands_.at(ik);
}
} // namespace module_rt
