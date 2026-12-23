#include "read_input.h"
#include "read_input_tool.h"
#include "source_base/constants.h"
#include "source_base/tool_quit.h"

#include <array>
#include <cmath>

namespace ModuleIO
{
namespace
{

struct FieldParameterRule
{
    const char* name;
    int field_type;
    std::size_t size;
};

void check_periodic_dipoles(const Input_para& input)
{
    if (input.td_stype != 3)
    {
        if (!input.td_dipole_position.empty() || !input.td_dipole_width.empty())
        {
            ModuleBase::WARNING_QUIT("ReadInput", "Dipole geometry requires td_stype=3.");
        }
        return;
    }
    const std::size_t count = input.td_ttype.size();
    if (input.td_dipole_position.size() != 3 * count || input.td_dipole_width.size() != count)
    {
        ModuleBase::WARNING_QUIT("ReadInput", "Each dipole needs three td_dipole_position values and one td_dipole_width.");
    }
    for (const double width: input.td_dipole_width)
    {
        if (!std::isfinite(width) || width <= 0.0)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_dipole_width values must be finite and positive.");
        }
    }
    for (const double position: input.td_dipole_position)
    {
        if (!std::isfinite(position))
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_dipole_position values must be finite.");
        }
    }
}

void check_waveform_shapes(const Input_para& input, const std::array<std::size_t, 5>& field_counts)
{
    for (std::size_t index = 0; index < field_counts[0]; ++index)
    {
        if (input.td_gauss_sigma[index] == 0.0)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_gauss_sigma must be nonzero.");
        }
    }
    const std::array<const char*, 3> trape_step_names = {{"td_trape_t1", "td_trape_t2", "td_trape_t3"}};
    for (std::size_t index = 0; index < field_counts[1]; ++index)
    {
        const std::array<double, 3> steps = {{input.td_trape_t1[index], input.td_trape_t2[index], input.td_trape_t3[index]}};
        for (std::size_t boundary = 0; boundary < steps.size(); ++boundary)
        {
            if (steps[boundary] < 0.0 || steps[boundary] != std::floor(steps[boundary]))
            {
                ModuleBase::WARNING_QUIT("ReadInput",
                                         std::string(trape_step_names[boundary]) + " for trapezoid field "
                                             + std::to_string(index + 1) + " must be a nonnegative integer value.");
            }
        }
        if (input.td_trape_t1[index] > input.td_trape_t2[index]
            || input.td_trape_t2[index] > input.td_trape_t3[index])
        {
            ModuleBase::WARNING_QUIT(
                "ReadInput",
                "Each trapezoid field must satisfy td_trape_t1 <= td_trape_t2 <= td_trape_t3.");
        }
    }
    for (std::size_t index = 0; index < field_counts[4]; ++index)
    {
        if (input.td_supsine_freq[index] == 0.0)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_supsine_freq must be nonzero.");
        }
        if (input.td_supsine_sigma[index] <= 0.0
            || input.td_supsine_sigma[index] >= ModuleBase::PI / 2.0)
        {
            ModuleBase::WARNING_QUIT("ReadInput",
                                     "td_supsine_sigma must be greater than 0 and less than pi/2.");
        }
        if (input.td_supsine_tstart[index] < input.td_tstart
            || input.td_supsine_tstart[index] >= input.td_supsine_tend[index]
            || input.td_supsine_tend[index] > input.td_tend)
        {
            ModuleBase::WARNING_QUIT(
                "ReadInput",
                "Each supersine pulse must satisfy td_tstart <= td_supsine_tstart < "
                "td_supsine_tend <= td_tend.");
        }
    }
}

void check_td_amplitudes(const Input_para& input)
{
    const bool periodic = input.td_stype == 3;
    const char* label = periodic ? "td_dipole_moment" : "td_efield_amp";
    const std::vector<double>& values = periodic ? input.td_dipole_moment : input.td_efield_amp;
    if (values.empty() || values.size() != input.td_ttype.size())
    {
        ModuleBase::WARNING_QUIT("ReadInput", std::string(label) + " must contain one value per td_ttype entry.");
    }
    for (double value: values)
    {
        if (!std::isfinite(value))
        {
            ModuleBase::WARNING_QUIT("ReadInput", std::string(label) + " must contain finite values.");
        }
    }
}

} // namespace

void check_td_efield_parameters(const Input_para& input)
{
    check_periodic_dipoles(input);
    // File input replaces the analytic waveforms, whose unused parameter arrays may be incomplete.
    if (input.init_vecpot)
    {
        return;
    }
    if (input.td_ttype.size() != input.td_vext_dire.size())
    {
        ModuleBase::WARNING_QUIT("ReadInput",
                                 "td_ttype and td_vext_dire must contain the same number of fields.");
    }
    check_td_amplitudes(input);
    for (const int direction: input.td_vext_dire)
    {
        if (direction < 1 || direction > 3)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_vext_dire must contain values from 1 to 3.");
        }
    }

    std::array<std::size_t, 5> field_counts = {{0, 0, 0, 0, 0}};
    for (const int field_type: input.td_ttype)
    {
        if (field_type < 0 || field_type > 4)
        {
            ModuleBase::WARNING_QUIT("ReadInput", "td_ttype must contain values from 0 to 4.");
        }
        ++field_counts[field_type];
    }

    const std::array<FieldParameterRule, 19> rules = {{
        {"td_gauss_freq", 0, input.td_gauss_freq.size()},
        {"td_gauss_phase", 0, input.td_gauss_phase.size()},
        {"td_gauss_sigma", 0, input.td_gauss_sigma.size()},
        {"td_gauss_t0", 0, input.td_gauss_t0.size()},
        {"td_trape_freq", 1, input.td_trape_freq.size()},
        {"td_trape_phase", 1, input.td_trape_phase.size()},
        {"td_trape_t1", 1, input.td_trape_t1.size()},
        {"td_trape_t2", 1, input.td_trape_t2.size()},
        {"td_trape_t3", 1, input.td_trape_t3.size()},
        {"td_trigo_freq1", 2, input.td_trigo_freq1.size()},
        {"td_trigo_freq2", 2, input.td_trigo_freq2.size()},
        {"td_trigo_phase1", 2, input.td_trigo_phase1.size()},
        {"td_trigo_phase2", 2, input.td_trigo_phase2.size()},
        {"td_heavi_t0", 3, input.td_heavi_t0.size()},
        {"td_supsine_freq", 4, input.td_supsine_freq.size()},
        {"td_supsine_phase", 4, input.td_supsine_phase.size()},
        {"td_supsine_sigma", 4, input.td_supsine_sigma.size()},
        {"td_supsine_tstart", 4, input.td_supsine_tstart.size()},
        {"td_supsine_tend", 4, input.td_supsine_tend.size()},
    }};
    for (const FieldParameterRule& rule: rules)
    {
        const std::size_t field_count = field_counts[rule.field_type];
        if (field_count > 0 && rule.size != field_count)
        {
            ModuleBase::WARNING_QUIT("ReadInput",
                                     std::string(rule.name)
                                         + " must contain exactly one value for each td_ttype "
                                         + std::to_string(rule.field_type) + " occurrence.");
        }
    }

    check_waveform_shapes(input, field_counts);
}

void ReadInput::add_td_real_item(Input_Item& item, std::vector<double> Input_para::*field,
                                 const char* default_value, const char* unit, const char* availability)
{
    item.category = "Real-Time TDDFT (Common)";
    item.type = "Vector of Real";
    item.default_value = default_value;
    item.unit = unit;
    item.set_availability(availability);
    item.read_value = [field](const Input_Item& item, Parameter& para) {
        parse_expression(item.str_values, para.input.*field);
    };
    add_item(item);
}

void ReadInput::item_td_efield()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("td_vg_nl");
        item.annotation = "nonlocal electromagnetic coupling in PW velocity gauge";
        item.category = "Real-Time TDDFT (PW)";
        item.type = "Integer";
        item.domain.set_choices({"0", "1", "2"});
        item.description = R"(Controls the vector-potential coupling of the nonlocal pseudopotential in PW RT-TDDFT, $\hat{V}_{\mathrm{NL}}^{\boldsymbol{A}}(t)=\mathrm{e}^{-\mathrm{i}\boldsymbol{A}(t)\cdot\boldsymbol{r}}\hat{V}_{\mathrm{NL}}\mathrm{e}^{\mathrm{i}\boldsymbol{A}(t)\cdot\boldsymbol{r}}$, which shifts the projector momentum argument by $\boldsymbol{A}(t)$.

* `0`: Omit the shift in both the Hamiltonian and the ionic position force.
* `1`: Include the shift in the Hamiltonian and omit it in the ionic position force.
* `2`: Include the shift in both, giving the complete electromagnetic coupling.)";
        item.default_value = "2";
        item.unit = "";
        item.set_availability("esolver_type==tddft and basis_type==pw and td_stype==1");
        read_sync_int(input.td_vg_nl);
        this->add_item(item);
    }
    {
        Input_Item item("td_vext");
        item.set_availability("esolver_type==tddft and init_vecpot==false");
        item.annotation = "add extern potential or not";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Boolean";
        item.description = R"(Controls the analytic time-dependent electric field or periodic dipole sources. With `init_vecpot=True`, the external field is supplied through the vector-potential file, independently of `td_vext`.
* `True`: Enable the analytic electric field or dipole sources.
* `False`: Disable the analytic electric field or dipole sources.)";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.td_vext);
        this->add_item(item);
    }
    {
        Input_Item item("td_vext_dire");
        item.set_availability("esolver_type==tddft and init_vecpot==false");
        item.annotation = "extern potential direction";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Integer";
        item.description = R"(Specifies the Cartesian electric-field direction for `td_stype=0`, `1`, or `2`, and the source dipole-moment direction for `td_stype=3`, when `td_vext` is enabled. Supply one direction per `td_ttype` entry, in input order. Repeated directions are allowed, and source contributions are added. For example, `td_vext_dire 1 2` assigns the first electric field or dipole moment to Cartesian x and the second to Cartesian y.
* `1`: Cartesian x.
* `2`: Cartesian y.
* `3`: Cartesian z.)";
        item.default_value = "1";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_vext_dire);
        };
        sync_intvec(input.td_vext_dire, para.input.td_vext_dire.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("td_stype");
        item.domain.set_choices({"0", "1", "2", "3"});
        item.domain.add_requirement("esolver_type==tddft and basis_type==pw", "td_stype in [0, 1, 3]");
        item.set_availability("esolver_type==tddft");
        item.annotation = "type of electric field in space domain";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = R"(Spatial coupling of the external field, including the gauge used with a vector-potential file.
* `0`: Length gauge, available for PW and LCAO.
* `1`: Velocity gauge, available for PW and LCAO.
* `2`: Hybrid gauge, available only for LCAO. See J. Chem. Theory Comput. 2025, 21, 3335-3341 for more information.
* `3`: Three-dimensionally periodic Gaussian dipoles, available for PW and LCAO. Supply one Cartesian position triplet and one width per `td_ttype` entry. `td_dipole_moment` supplies the signed moment in e*Bohr for each component along `td_vext_dire`.)";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.td_stype);
        this->add_item(item);
    }
    {
        Input_Item item("td_dipole_position");
        item.annotation = "periodic dipole positions";
        item.description = R"(One Cartesian x y z position triplet in Bohr per entry in the full `td_ttype` list, in input order. Translating a source by a lattice vector gives the same potential.)";
        sync_doublevec(input.td_dipole_position, para.input.td_dipole_position.size(), 0.0);
        add_td_real_item(item, &Input_para::td_dipole_position, "empty", "Bohr", "esolver_type==tddft and td_stype==3");
    }
    {
        Input_Item item("td_dipole_width");
        item.annotation = "periodic dipole widths";
        item.description = R"(One finite, strictly positive Gaussian standard deviation in Bohr per entry in the full `td_ttype` list, in input order.)";
        sync_doublevec(input.td_dipole_width, para.input.td_dipole_width.size(), 0.0);
        add_td_real_item(item, &Input_para::td_dipole_width, "empty", "Bohr", "esolver_type==tddft and td_stype==3");
    }
    {
        Input_Item item("td_efield_amp");
        item.annotation = "electric-field amplitude of each component";
        item.description = "For analytic fields (`init_vecpot=false`), supply one signed electric-field coefficient per entry in the full `td_ttype` list, in input order. "
                           "If omitted, every component uses `0.25` V/Angstrom.";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.inp.td_stype == 3 || para.inp.init_vecpot)
            {
                para.input.td_efield_amp.clear();
            }
            else if (!item.is_read())
            {
                para.input.td_efield_amp.assign(para.inp.td_ttype.size(), 0.25);
            }
        };
        sync_doublevec(input.td_efield_amp, para.input.td_efield_amp.size(), 0.0);
        add_td_real_item(item, &Input_para::td_efield_amp, "0.25", "V/Angstrom",
                         "esolver_type==tddft and init_vecpot==false and td_stype in [0, 1, 2]");
    }
    {
        Input_Item item("td_dipole_moment");
        item.annotation = "source dipole moment of each component";
        item.description = "For `td_stype=3`, supply one signed source dipole-moment coefficient per entry in the full `td_ttype` list, in input order. "
                           "Multiply this coefficient by the dimensionless time waveform to obtain the instantaneous moment.";
        item.reset_value = [](const Input_Item&, Parameter& para) {
            if (para.inp.td_stype != 3)
            {
                para.input.td_dipole_moment.clear();
            }
        };
        sync_doublevec(input.td_dipole_moment, para.input.td_dipole_moment.size(), 0.0);
        add_td_real_item(item, &Input_para::td_dipole_moment, "empty", "e*Bohr", "esolver_type==tddft and td_stype==3");
    }
    {
        Input_Item item("td_ttype");
        item.set_availability("esolver_type==tddft and init_vecpot==false");
        item.annotation = "time waveform of each external source";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of Integer";
        item.description = R"(Select one time waveform per component, in the same order as `td_vext_dire`. Waveform-specific parameters follow the occurrence order of that waveform type. For example, `td_ttype 0 4 0` uses three amplitude coefficients, two Gaussian frequencies, and one supersine frequency.

For component $s$, let $w_s(t)$ be its dimensionless waveform. For `td_stype=0`, `1`, or `2`, the electric field is $E_s(t)=E_{s,0}w_s(t)$, where `td_efield_amp` supplies $E_{s,0}$ in V/Angstrom. For `td_stype=3`, the source dipole moment is $p_s(t)=p_{s,0}w_s(t)$, where `td_dipole_moment` supplies $p_{s,0}$ in e*Bohr along `td_vext_dire`.

The formulas below omit the component index $s$. An ordinary frequency $f$ gives $\omega=2\pi f$; $\Delta t$ is the electronic time step, and a step index $n$ gives the time $n\Delta t$.
* `0`: Gaussian. $w(t)=\cos[\omega(t-t_0)+\varphi]\exp[-(t-t_0)^2/(2\sigma^2)]$, with $t_0=\mathtt{td\_gauss\_t0}\Delta t$.
* `1`: Trapezoid. $w(t)=g(t)\cos(\omega t+\varphi)$, with $t_1,t_2,t_3$ given by `td_trape_t1`, `td_trape_t2`, `td_trape_t3` times $\Delta t$. The envelope is $t/t_1$ for $0\leqslant t\lt t_1$, one for $t_1\leqslant t\lt t_2$, $(t_3-t)/(t_3-t_2)$ for $t_2\leqslant t\lt t_3$, and zero otherwise.
* `2`: Trigonometric. $w(t)=\cos(\omega_1t+\varphi_1)\sin^2(\omega_2t+\varphi_2)$.
* `3`: Heaviside. At electronic step $n$, $w=1$ for $n\lt \mathtt{td\_heavi\_t0}$ and $w=0$ otherwise.
* `4`: Supersine. The pulse boundaries are $t_{\mathrm{s}}=\mathtt{td\_supsine\_tstart}\Delta t$ and $t_{\mathrm{e}}=\mathtt{td\_supsine\_tend}\Delta t$; `default` inherits `td_tstart` and `td_tend`, respectively. Define $u=(t-t_{\mathrm{s}})/(t_{\mathrm{e}}-t_{\mathrm{s}})$ and $\theta=\omega[t-(t_{\mathrm{s}}+t_{\mathrm{e}})/2]+\varphi$. Inside the pulse, $g(t)=[\sin(\pi u)]^{(\pi/\sigma)|u-1/2|}$ and $w(t)=g(t)\cos\theta+\dot g(t)\sin\theta/\omega$, where $\dot g$ is the time derivative of $g$. The waveform is zero at both boundaries and outside the pulse.

For an electric field with supersine shape, the analytic vector potential along the selected direction is $A(t)=-E_0g(t)\sin\theta/\omega$ in Hartree atomic units, with $E=-\partial A/\partial t$.)";
        item.default_value = "0";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.td_ttype);
        };
        sync_intvec(input.td_ttype, para.input.td_ttype.size(), 0);
        item.check_value = [](const Input_Item&, const Parameter& para) { check_td_efield_parameters(para.inp); };
        this->add_item(item);
    }
    {
        Input_Item item("init_vecpot");
        item.domain.add_requirement("init_vecpot==true",
                                    "esolver_type==tddft and td_stype in [1, 2]");
        item.annotation = "read endpoint vector potentials from file";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Boolean";
        item.description = R"(Selects the source of the vector potential $\boldsymbol{A}$. The input file `vector_pot.txt` is read from the calculation working directory. Each non-comment line contains four columns: an integer label followed by $A_x$, $A_y$, and $A_z$ in Hartree atomic units. Rows are read in order; labels are not used for lookup. The first row corresponds to time zero, and subsequent rows are separated by `td_dt`. After the last row, $\boldsymbol{A}$ remains constant.

The file takes precedence over analytic waveforms, independently of `td_vext`, `td_tstart`, and `td_tend`.
* `True`: Read the vector potential from file.
* `False`: Obtain the vector potential from the configured analytic electric field.)";
        item.default_value = "False";
        item.unit = "";
        item.set_availability("esolver_type==tddft");
        read_sync_bool(input.init_vecpot);
        this->add_item(item);
    }
    {
        Input_Item item("ocp");
        item.annotation = "change occupation or not";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Boolean";
        item.description = R"(Controls fixed band occupations. In PW RT-TDDFT and calculations other than LCAO RT-TDDFT, fixed values from `ocp_set` are applied during electronic-state setup. PW real-time propagation preserves these initial occupations. In LCAO RT-TDDFT, the initial ground-state SCF determines occupations normally, and fixed values are applied during the subsequent real-time propagation steps.
* `True`: Use the fixed occupations specified by `ocp_set` at the stage described above.
* `False`: Determine occupations normally; real-time propagation preserves the initial SCF occupations.)";
        item.default_value = "False";
        item.unit = "";
        read_sync_bool(input.ocp);
        this->add_item(item);
    }
    {
        Input_Item item("ocp_set");
        item.set_availability("ocp==true");
        item.annotation = "set occupation";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "String";
        item.description = R"(Fixed occupation weights used when `ocp` is `true`. Values are assigned in band order for each k-point, following k-point order. In PW RT-TDDFT and other calculations outside LCAO RT-TDDFT, this array is applied during electronic-state setup. PW propagation preserves these occupations. In LCAO RT-TDDFT, the initial ground-state SCF uses its normally determined occupations, and this array is applied only during subsequent real-time propagation steps. The repetition syntax `N*x` expands to `N` copies of `x`.
* Example: `1 10*1 0 1` expands to 13 values, with the 12th value equal to `0` and all other values equal to `1`.
* After expansion, provide one block of `nbands` values for each k-point. If `nspin` is `2`, provide all k-point blocks for spin up followed by all k-point blocks for spin down; otherwise, provide one block per k-point.
* The sum of all weights must equal `nelec`; otherwise the calculation terminates with an error.)";
        item.default_value = "None";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            parse_expression(item.str_values, para.input.ocp_kb);
        };
        item.get_final_value = [](Input_Item& item, const Parameter& para) {
            if(item.is_read())
            {
                item.final_value.str(longstring(item.str_values));
            }
        };
        add_doublevec_bcast(input.ocp_kb, para.input.ocp_kb.size(), 0.0);
        this->add_item(item);
    }
}
} // namespace ModuleIO
