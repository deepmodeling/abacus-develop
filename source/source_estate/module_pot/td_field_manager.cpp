#include "td_field_manager.h"

#include "source_base/constants.h"
#include "source_base/math_integral.h"
#include "source_base/tool_quit.h"
#include "source_io/module_parameter/input_parameter.h"
#include "td_field_profiles.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <utility>

namespace
{

std::vector<std::string> restart_rows(std::istream& input)
{
    std::vector<std::string> rows;
    std::string line;
    while (std::getline(input, line))
    {
        const std::size_t comment = line.find('#');
        if (comment != std::string::npos)
        {
            line.erase(comment);
        }
        if (line.find_first_not_of(" \t\r\n") == std::string::npos)
        {
            continue;
        }
        rows.push_back(line);
        if (rows.size() > 3)
        {
            break;
        }
    }
    if (rows.size() != 3)
    {
        ModuleBase::WARNING_QUIT("TDFieldManager::read_restart", "Expected three data rows with 5, 3 and 3 fields.");
    }
    return rows;
}

int integration_subdivisions(const double omega, const double dt, const int gauge)
{
    // Length gauge samples only the beginning of each electronic step and does
    // not integrate the field in time.
    if (gauge == 0 || gauge == 3)
    {
        return 1;
    }

    // Preserve the legacy frequency-dependent resolution while enforcing the
    // positive, even number of subintervals required by Simpson integration.
    int subdivisions = static_cast<int>(100.0 * std::abs(omega) * dt / ModuleBase::PI);
    subdivisions += subdivisions % 2 == 0 ? 2 : 1;
    return std::max(2, subdivisions);
}

double angular_frequency(const double frequency)
{
    // User frequencies are supplied in fs^-1; profiles use atomic time.
    return frequency * 2.0 * ModuleBase::PI * ModuleBase::AU_to_FS;
}

double source_amplitude(const double amplitude, const bool periodic)
{
    // Convert electric-field amplitudes from V/Angstrom to atomic units. Dipole moments are already in e*Bohr.
    return periodic ? amplitude : amplitude * ModuleBase::BOHR_TO_A / ModuleBase::Hartree_to_eV;
}

} // namespace

namespace elecstate
{

TDFieldManager::TDFieldManager(const bool enabled,
                               const int gauge,
                               const int start_step,
                               const int end_step,
                               const double dt,
                               const double length_cut1,
                               const double length_cut2,
                               std::vector<TDField> fields)
    : enabled_(enabled), gauge_(gauge), start_step_(start_step), end_step_(end_step), dt_ha_(dt), interval_dt_ha_(dt),
      length_cut1_(length_cut1), length_cut2_(length_cut2), fields_(std::move(fields)), current_step_(-1), active_(false)
{
    field_vals_ha_.resize(fields_.size(), 0.0);
}

void TDFieldManager::sample_field(const int step)
{
    current_step_ = step;
    active_ = enabled_ && step >= start_step_ && step <= end_step_;
    std::fill(field_vals_ha_.begin(), field_vals_ha_.end(), 0.0);
    efield_ha_.set(0.0, 0.0, 0.0);
    if (file_source())
    {
        // File samples define the field independently of the analytic enable flag and time window.
        active_ = true;
        if (step == 0)
        {
            // Three actual rows give second-order initial E; shorter files fall back to two points or zero.
            // Padding with held values here would change the initial slope of a short file.
            if (A_samples_ha_.size() >= 3)
            {
                efield_ha_ = ((A_samples_ha_[0] - A_samples_ha_[1]) * 3.0 + (A_samples_ha_[2] - A_samples_ha_[1])) * (0.5 / dt_ha_);
            }
            else if (A_samples_ha_.size() == 2)
            {
                efield_ha_ = (A_samples_ha_[0] - A_samples_ha_[1]) * (1.0 / dt_ha_);
            }
            return;
        }
        // Clamping extends A as constant past EOF, while the centered stencil still spans 2*dt.
        const std::size_t last = A_samples_ha_.size() - 1;
        const std::size_t next = std::min(static_cast<std::size_t>(step + 1), last);
        const std::size_t previous = std::min(static_cast<std::size_t>(std::max(0, step - 1)), last);
        const double span = 2.0 * dt_ha_;
        efield_ha_ = (A_samples_ha_[previous] - A_samples_ha_[next]) * (1.0 / span);
        return;
    }
    if (!active_)
    {
        return;
    }
    for (std::size_t index = 0; index < fields_.size(); ++index)
    {
        const TDField& field = fields_[index];
        const double time_ha = step * dt_ha_;
        const TDFieldSample sample(step, 0, field.subdivisions(), time_ha);
        field_vals_ha_[index] = field.electric_field(sample);
        if (gauge_ != 3)
        {
            efield_ha_[field.direction()] += field_vals_ha_[index];
        }
    }
}

void TDFieldManager::prepare_sample(const int step)
{
    if (step < 0 || (uses_vector_potential() && step != 0))
    {
        ModuleBase::WARNING_QUIT("TDFieldManager::prepare_sample", "Use interval preparation after the initial vector-potential endpoint.");
    }
    // Initialization and the electronic loop may request the same sample.
    if (step == current_step_)
    {
        return;
    }
    if (step != current_step_ + 1)
    {
        ModuleBase::WARNING_QUIT("TDFieldManager::prepare_sample", "Invalid electronic-step sequence.");
    }
    sample_field(step);
    if (step == 0)
    {
        // Initial SCF uses A(0); integrating a future interval here would shift the initial Hamiltonian in time.
        if (file_source())
        {
            A_right_ha_ = A_samples_ha_.front();
        }
        A_left_ha_ = A_right_ha_;
        select_A_prop();
    }
}

void TDFieldManager::prepare_interval(const int left_step, const int sample_step)
{
    if (!uses_vector_potential() || left_step < 0 || sample_step != left_step + 1)
    {
        ModuleBase::WARNING_QUIT("TDFieldManager::prepare_interval", "Expected consecutive interval endpoints.");
    }
    // Solver setup and the electronic loop can request the same interval; integrate it only once.
    if (left_step == interval_left_ && sample_step == current_step_)
    {
        return;
    }
    if (left_step != interval_left_ + 1 || sample_step != left_step + 1 || current_step_ != left_step)
    {
        ModuleBase::WARNING_QUIT("TDFieldManager::prepare_interval", "Invalid field interval sequence.");
    }
    A_left_ha_ = A_right_ha_;
    if (file_source())
    {
        const std::size_t index = std::min(static_cast<std::size_t>(left_step + 1), A_samples_ha_.size() - 1);
        A_right_ha_ = A_samples_ha_[index];
    }
    if (A_samples_ha_.empty() && enabled_ && left_step >= start_step_ && left_step <= end_step_)
    {
        for (const TDField& field: fields_)
        {
            const int subdivisions = field.subdivisions();
            const double integration_dt = dt_ha_ / subdivisions;
            std::vector<double> samples(subdivisions + 1);
            for (int node = 0; node <= subdivisions; ++node)
            {
                const double time_ha = (left_step + static_cast<double>(node) / subdivisions) * dt_ha_;
                const TDFieldSample sample(left_step, node, subdivisions, time_ha);
                samples[node] = field.electric_field(sample);
            }
            double integral = 0.0;
            const int count = subdivisions + 1;
            ModuleBase::Integral::Simpson_Integral(count, samples.data(), integration_dt, integral);
            A_right_ha_[field.direction()] -= integral;
        }
    }
    interval_left_ = left_step;
    sample_field(sample_step);
    select_A_prop();
}

void TDFieldManager::read_restart(const std::string& file_dir)
{
    std::ifstream file((file_dir + "Restart_td.txt").c_str());
    if (!file)
    {
        ModuleBase::WARNING_QUIT("TDFieldManager::read_restart", "Cannot open Restart_td.txt.");
    }
    const std::vector<std::string> rows = restart_rows(file);
    std::istringstream state(rows[0]);
    std::istringstream left(rows[1]);
    std::istringstream right(rows[2]);
    int gauge = -1;
    int file_source = -1;
    double dt = 0.0;
    if (!(state >> current_step_ >> interval_left_ >> gauge >> dt >> file_source) || !(left >> A_left_ha_.x >> A_left_ha_.y >> A_left_ha_.z)
        || !(right >> A_right_ha_.x >> A_right_ha_.y >> A_right_ha_.z) || current_step_ < 0 || interval_left_ < -1
        || (!uses_vector_potential() && interval_left_ != -1) || (uses_vector_potential() && interval_left_ != current_step_ - 1)
        || file_source != !A_samples_ha_.empty() || gauge != gauge_ || !std::isfinite(dt) || std::abs(dt - dt_ha_) > 1.0e-12 * dt_ha_)
    {
        ModuleBase::WARNING_QUIT("TDFieldManager::read_restart", "Invalid or incompatible field restart state.");
    }
    state >> std::ws;
    left >> std::ws;
    right >> std::ws;
    if (!state.eof() || !left.eof() || !right.eof())
    {
        ModuleBase::WARNING_QUIT("TDFieldManager::read_restart", "Unexpected extra data in Restart_td.txt.");
    }
    for (int d = 0; d < 3; ++d)
    {
        if (!std::isfinite(A_left_ha_[d]) || !std::isfinite(A_right_ha_[d]))
        {
            ModuleBase::WARNING_QUIT("TDFieldManager::read_restart", "Non-finite restart vector potential.");
        }
    }
    sample_field(current_step_);
    select_A_prop();
}

TDFieldState TDFieldManager::field_state() const
{
    TDFieldState state;
    state.active = active_;
    state.dt = interval_dt_ha_;
    state.values = field_vals_ha_;
    state.left = A_left_ha_;
    state.right = A_right_ha_;
    state.propagation = A_prop_ha_;
    state.electric = efield_ha_;
    return state;
}

void TDFieldManager::bind_field(const TDFieldState& state)
{
    active_ = state.active;
    interval_dt_ha_ = state.dt;
    field_vals_ha_ = state.values;
    A_left_ha_ = state.left;
    A_right_ha_ = state.right;
    A_prop_ha_ = state.propagation;
    efield_ha_ = state.electric;
}

ModuleBase::Vector3<double> TDFieldManager::substep_a(const TDFieldState& full, int node, int parts) const
{
    if (node == 0)
    {
        return full.left;
    }
    if (node == parts)
    {
        return full.right;
    }
    const double fraction = static_cast<double>(node) / parts;
    if (file_source())
    {
        return full.left + (full.right - full.left) * fraction;
    }
    ModuleBase::Vector3<double> result = full.left;
    const int left_step = current_step_ - 1;
    if (uses_vector_potential() && enabled_ && left_step >= start_step_ && left_step <= end_step_)
    {
        // Anchor each prefix integral to the original left endpoint. A failed trial
        // never contributes to the field integral or changes the original right endpoint.
        for (const TDField& field: fields_)
        {
            const int count = field.subdivisions();
            std::vector<double> samples(count + 1);
            const int denominator = parts * count;
            for (int j = 0; j <= count; ++j)
            {
                const int numerator = node * j;
                const double time = (left_step + static_cast<double>(numerator) / denominator) * dt_ha_;
                const TDFieldSample sample(left_step, numerator, denominator, time);
                samples[j] = field.electric_field(sample);
            }
            double integral = 0.0;
            const double spacing = dt_ha_ * fraction / count;
            const int points = count + 1;
            ModuleBase::Integral::Simpson_Integral(points, samples.data(), spacing, integral);
            result[field.direction()] -= integral;
        }
    }
    return result;
}

TDFieldState TDFieldManager::subinterval(const TDFieldState& full, int index, int parts) const
{
    TDFieldState state = full;
    state.dt = dt_ha_ / parts;
    state.left = substep_a(full, index, parts);
    const int right = index + 1;
    state.right = substep_a(full, right, parts);
    state.propagation = (state.left + state.right) * 0.5;
    if (right == parts)
    {
        return state;
    }
    const int left_step = current_step_ - 1;
    state.active = enabled_ && left_step >= start_step_ && left_step <= end_step_;
    std::fill(state.values.begin(), state.values.end(), 0.0);
    state.electric.set(0.0, 0.0, 0.0);
    if (file_source())
    {
        state.active = true;
        state.electric = (full.left - full.right) * (1.0 / dt_ha_);
    }
    else if (state.active)
    {
        const double time = (left_step + static_cast<double>(right) / parts) * dt_ha_;
        const TDFieldSample sample(left_step, right, parts, time);
        for (std::size_t i = 0; i < fields_.size(); ++i)
        {
            state.values[i] = fields_[i].electric_field(sample);
            if (gauge_ != 3)
            {
                state.electric[fields_[i].direction()] += state.values[i];
            }
        }
    }
    return state;
}

double TDFieldManager::interval_dt_ha() const
{
    return interval_dt_ha_;
}

void TDFieldManager::write_restart(const std::string& file_dir) const
{
    std::ofstream file((file_dir + "Restart_td.txt").c_str());
    file << std::setprecision(17) << "# Hartree atomic units; step indices start at 0.\n"
         << "# gauge: 0=length, 1=velocity, 2=hybrid, 3=periodic dipoles; source: 0=field, 1=file\n"
         << "# step  left_step(-1=none)  gauge  dt  source\n"
         << current_step_ << " " << interval_left_ << " " << gauge_ << " " << dt_ha_ << " " << !A_samples_ha_.empty() << "\n"
         << A_left_ha_.x << " " << A_left_ha_.y << " " << A_left_ha_.z << "  # A_left: x y z\n"
         << A_right_ha_.x << " " << A_right_ha_.y << " " << A_right_ha_.z << "  # A_right: x y z\n";
    if (!file)
    {
        ModuleBase::WARNING_QUIT("TDFieldManager::write_restart", "Cannot write field restart.");
    }
}

void TDFieldManager::set_A_samples(const std::vector<ModuleBase::Vector3<double>>& samples_ha)
{
    if (current_step_ != -1 || samples_ha.empty())
    {
        ModuleBase::WARNING_QUIT("TDFieldManager::set_A_samples", "Supply nonempty endpoint samples before initialization.");
    }
    for (const ModuleBase::Vector3<double>& A: samples_ha)
    {
        for (int d = 0; d < 3; ++d)
        {
            if (!std::isfinite(A[d]))
            {
                ModuleBase::WARNING_QUIT("TDFieldManager::set_A_samples", "Non-finite endpoint sample.");
            }
        }
    }
    A_samples_ha_ = samples_ha;
}

void TDFieldManager::select_A_prop()
{
    // Both file rows and analytic integration define endpoints; PW propagation uses their average.
    A_prop_ha_ = (A_left_ha_ + A_right_ha_) * 0.5;
}

bool TDFieldManager::file_source() const
{
    return !A_samples_ha_.empty();
}

bool TDFieldManager::uses_vector_potential() const
{
    return gauge_ == 1 || gauge_ == 2;
}

int TDFieldManager::gauge() const
{
    return gauge_;
}
int TDFieldManager::current_step() const
{
    return current_step_;
}
double TDFieldManager::dt_ha() const
{
    return dt_ha_;
}
double TDFieldManager::length_cut1() const
{
    return length_cut1_;
}
double TDFieldManager::length_cut2() const
{
    return length_cut2_;
}
bool TDFieldManager::active() const
{
    return active_;
}
const std::vector<TDField>& TDFieldManager::fields() const
{
    return fields_;
}
const std::vector<double>& TDFieldManager::field_vals_ha() const
{
    return field_vals_ha_;
}
const ModuleBase::Vector3<double>& TDFieldManager::A_left_ha() const
{
    return A_left_ha_;
}
const ModuleBase::Vector3<double>& TDFieldManager::A_right_ha() const
{
    return A_right_ha_;
}
const ModuleBase::Vector3<double>& TDFieldManager::A_prop_ha() const
{
    return A_prop_ha_;
}
const ModuleBase::Vector3<double>& TDFieldManager::efield_ha() const
{
    return efield_ha_;
}

std::shared_ptr<TDFieldManager> create_td_field_manager(const Input_para& input)
{
    // An explicitly supplied electronic time step takes precedence; otherwise
    // derive it from the ionic time step and the electronic-step count.
    const double dt
        = input.td_dt != -1.0 ? input.td_dt / ModuleBase::AU_to_FS : input.mdp.md_dt / input.estep_per_md / ModuleBase::AU_to_FS;
    // Each waveform-specific parameter vector is indexed by occurrences of
    // that waveform, not by the overall position in td_ttype.
    std::vector<std::size_t> occurrences(5, 0);
    std::vector<TDField> fields;
    fields.reserve(input.td_ttype.size());
    const bool periodic = input.td_stype == 3;

    const auto& amplitudes = periodic ? input.td_dipole_moment : input.td_efield_amp;

    // File input supplies A and its derived E, so unused analytic waveform parameters need not be populated.
    const std::size_t field_count = input.init_vecpot ? 0 : input.td_ttype.size();
    for (std::size_t field_index = 0; field_index < field_count; ++field_index)
    {
        const double amplitude = source_amplitude(amplitudes.at(field_index), periodic);
        const int field_type = input.td_ttype[field_index];
        const std::size_t occurrence = occurrences[field_type]++;
        std::unique_ptr<TDFieldProfile> profile;
        int subdivisions = 1;
        if (field_type == 0)
        {
            const double omega = angular_frequency(input.td_gauss_freq.at(occurrence));
            subdivisions = integration_subdivisions(omega, dt, input.td_stype);
            profile.reset(new TDGaussianProfile(omega,
                                                input.td_gauss_phase.at(occurrence),
                                                input.td_gauss_sigma.at(occurrence) / ModuleBase::AU_to_FS,
                                                input.td_gauss_t0.at(occurrence),
                                                amplitude,
                                                dt));
        }
        else if (field_type == 1)
        {
            const double omega = angular_frequency(input.td_trape_freq.at(occurrence));
            subdivisions = integration_subdivisions(omega, dt, input.td_stype);
            profile.reset(new TDTrapezoidProfile(omega,
                                                 input.td_trape_phase.at(occurrence),
                                                 input.td_trape_t1.at(occurrence),
                                                 input.td_trape_t2.at(occurrence),
                                                 input.td_trape_t3.at(occurrence),
                                                 amplitude));
        }
        else if (field_type == 2)
        {
            const double omega1 = angular_frequency(input.td_trigo_freq1.at(occurrence));
            subdivisions = integration_subdivisions(omega1, dt, input.td_stype);
            profile.reset(new TDTrigonometricProfile(omega1,
                                                     angular_frequency(input.td_trigo_freq2.at(occurrence)),
                                                     input.td_trigo_phase1.at(occurrence),
                                                     input.td_trigo_phase2.at(occurrence),
                                                     amplitude));
        }
        else if (field_type == 3)
        {
            subdivisions = (input.td_stype == 0 || periodic) ? 1 : 2;
            profile.reset(new TDHeavisideProfile(input.td_heavi_t0.at(occurrence), amplitude));
        }
        else if (field_type == 4)
        {
            const double omega = angular_frequency(input.td_supsine_freq.at(occurrence));
            subdivisions = integration_subdivisions(omega, dt, input.td_stype);
            profile.reset(new TDSupersineProfile(omega,
                                                 input.td_supsine_phase.at(occurrence),
                                                 input.td_supsine_sigma.at(occurrence),
                                                 input.td_supsine_tstart.at(occurrence),
                                                 input.td_supsine_tend.at(occurrence),
                                                 amplitude,
                                                 dt));
        }

        const int direction = input.td_vext_dire.at(field_index) - 1;
        if (periodic)
        {
            PeriodicDipole dipole{};
            const std::size_t offset = 3 * field_index;
            for (int axis = 0; axis < 3; ++axis)
            {
                dipole.position[axis] = input.td_dipole_position.at(offset + axis);
            }
            dipole.width = input.td_dipole_width.at(field_index);
            fields.emplace_back(direction, std::move(profile), subdivisions, dipole);
        }
        else
        {
            fields.emplace_back(direction, std::move(profile), subdivisions);
        }
    }

    return std::shared_ptr<TDFieldManager>(new TDFieldManager(input.td_vext,
                                                              input.td_stype,
                                                              input.td_tstart,
                                                              input.td_tend,
                                                              dt,
                                                              input.td_lcut1,
                                                              input.td_lcut2,
                                                              std::move(fields)));
}

} // namespace elecstate
