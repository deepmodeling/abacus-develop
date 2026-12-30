/** @file lr_state_io.cpp
 * @brief Save LR excitation energies and amplitudes for spectra and NACs.
 */
#include "lr_core.h"
#include "nacv_tools.h"
#include "source_base/parallel_cell.h"
#include "source_base/tool_quit.h"
#include "source_io/module_parameter/input_parameter.h"
#include "utils/lr_util_print.h"
#include <complex>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

namespace LR
{
namespace
{
/**
 * @brief Serialize unfiltered state rows and confirm successful file completion.
 * @param[in] filename Output path, opened with truncation.
 * @param[in] lr_states Row-major excitation energies or TDA amplitudes.
 * @param[in] rows Number of states, or one for the excitation-energy row.
 * @param[in] columns Number of entries per row; may be zero on empty MPI ranks.
 * @return Absolute path of the successfully closed file.
 * @throw std::runtime_error For an open, write, close or path-resolution failure.
 */
template <typename T>
std::string write_nac_state_file(
    const std::string &filename,
    const T *lr_states,
    int rows,
    int columns)
{
    std::ofstream file(filename.c_str());
    if (!file.is_open())
    {
        throw std::runtime_error("Could not open LR state output: " + filename);
    }
    file << std::scientific << std::setprecision(17);
    for (int row = 0; row < rows; ++row)
    {
        for (int column = 0; column < columns; ++column)
        {
            const int index = row * columns + column;
            file << lr_states[index] << ' ';
        }
        file << '\n';
    }
    // close() flushes buffered output and retains write/flush/close failures.
    file.close();
    if (file.fail())
    {
        throw std::runtime_error("Could not complete LR state output: " + filename);
    }
#ifdef _WIN32
    char *absolute_path = ::_fullpath(nullptr, filename.c_str(), 0);
#else
    char *absolute_path = ::realpath(filename.c_str(), nullptr);
#endif
    if (absolute_path == nullptr)
    {
        throw std::runtime_error("Could not resolve LR state output path: " + filename);
    }
    const std::unique_ptr<char, decltype(&std::free)> resolved_path(absolute_path, &std::free);
    return std::string(resolved_path.get());
}
} // namespace

template <typename T>
void write_nac_states(
    const std::string &directory,
    const std::string &spin_label,
    const std::string &step_suffix,
    int rank,
    const double *omega_ry,
    const T *tda_amp,
    int nloc,
    int nstates,
    std::ostream &output)
{
    std::string confirmations;
    std::string failure;
    try
    {
        if (rank == 0)
        {
            const std::string filename = directory + "Excitation_Energy_" + spin_label + step_suffix + ".dat";
            const std::string written = write_nac_state_file(filename, omega_ry, 1, nstates);
            confirmations += "Write file: " + written + "\n";
        }
        const int output_rank = rank + 1;
        const std::string filename =
            directory + "Excitation_Amplitude_" + spin_label + step_suffix + "_" + std::to_string(output_rank) + ".dat";
        const std::string written = write_nac_state_file(filename, tda_amp, nstates, nloc);
        confirmations += "Write file: " + written + "\n";
    }
    catch (const std::runtime_error &error)
    {
        failure = error.what();
        failure += '\n';
    }
    const ModuleBase::CommunicationDomain domain = ModuleBase::world_comm_domain();
    const int local_failure = !failure.empty();
    const bool failed = domain.max(local_failure) != 0;
    // Only the writer logs warnings, including file errors from other ranks.
    const std::string &messages = failed ? failure : confirmations;
    const int maximum_count = std::numeric_limits<int>::max();
    const std::string gathered = domain.gather_text(messages, maximum_count);
    if (failed)
    {
        if (rank == 0)
        {
            failure = gathered;
        }
        else if (!local_failure)
        {
            failure = "LR state output failed on another MPI rank";
        }
        throw std::runtime_error(failure);
    }
    output << gathered;
}
template void write_nac_states<double>(
    const std::string &directory,
    const std::string &spin_label,
    const std::string &step_suffix,
    int rank,
    const double *omega_ry,
    const double *tda_amp,
    int nloc,
    int nstates,
    std::ostream &output);
template void write_nac_states<std::complex<double>>(
    const std::string &directory,
    const std::string &spin_label,
    const std::string &step_suffix,
    int rank,
    const double *omega_ry,
    const std::complex<double> *tda_amp,
    int nloc,
    int nstates,
    std::ostream &output);

template <typename T>
void Core<T>::write_states(int spin, const double *omega_ry, const std::string &suffix) const
{
    const Input_para &inp = *this->refs.inp;
    if (!inp.out_wfc_lr)
    {
        return;
    }
    const std::string &dir = *this->refs.out_dir;
    const std::string label = this->dim.openshell ? "openshell" : this->amp.spin_types[spin];
    const int rank = this->refs.my_rank;
    const int nloc = this->amp.nloc;
    const int nstates = this->dim.nstates;
    const T *tda_amp = this->amp.x[spin].template data<T>();
    std::ostream &log = *this->refs.log;
    if (!inp.lr_nac_pairs.empty())
    {
        try
        {
            write_nac_states(dir, label, suffix, rank, omega_ry, tda_amp, nloc, nstates, log);
        }
        catch (const std::runtime_error &error)
        {
            ModuleBase::WARNING_QUIT("LR::Core::write_states", error.what());
        }
        return;
    }

    if (rank == 0)
    {
        const std::string energy_file = dir + "Excitation_Energy_" + label + suffix + ".dat";
        if (!LR_Util::write_excitation_energy_file(energy_file, omega_ry, nstates))
        {
            const std::string message = "Failed to write " + energy_file;
            ModuleBase::WARNING_QUIT("LR::Core::solve", message);
        }
        log << " Write LR excitation energies to " << energy_file << '\n';
    }
    const std::string amp_file =
        dir + "Excitation_Amplitude_" + label + suffix + "_" + std::to_string(rank + 1) + ".dat";
    const int amp_digits = 8;
    const int written = LR_Util::write_value(amp_file, amp_digits, tda_amp, nstates, nloc);
    if (written != nstates * nloc)
    {
        const std::string message = "Failed to write " + amp_file;
        ModuleBase::WARNING_QUIT("LR::Core::solve", message);
    }
    log << " Write LR excitation amplitudes to " << amp_file << '\n';
}

template void Core<double>::write_states(int spin, const double *omega_ry, const std::string &suffix) const;
template void Core<std::complex<double>>::write_states(
    int spin, const double *omega_ry, const std::string &suffix) const;
} // namespace LR
