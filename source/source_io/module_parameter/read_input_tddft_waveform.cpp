#include "read_input.h"
#include "read_input_tool.h"

namespace ModuleIO
{

void ReadInput::item_td_waveform()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("td_tstart");
        item.set_availability("esolver_type==tddft and init_vecpot==false");
        item.annotation = " number of steps where electric field starts";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = R"(First active electronic-step index of the analytic electric-field or dipole-source waveforms. Index $n$ corresponds to time $n\Delta t$, where $\Delta t=\mathtt{td\_dt}$. The interval from `td_tstart` through `td_tend` includes both endpoints. In velocity and hybrid gauges, each active index $n$ selects the integration interval $[n\Delta t,(n+1)\Delta t]$; its result is used at the next endpoint. Applies when `init_vecpot=False`.)";
        item.default_value = "1";
        item.unit = "";
        read_sync_int(input.td_tstart);
        this->add_item(item);
    }
    {
        Input_Item item("td_tend");
        item.set_availability("esolver_type==tddft and init_vecpot==false");
        item.annotation = "number of steps where electric field ends";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Integer";
        item.description = R"(Last active electronic-step index of the analytic electric-field or dipole-source waveforms, using the time convention defined by `td_tstart`. The interval includes both endpoints. In velocity and hybrid gauges, the last selected integration interval is $[\mathtt{td\_tend}\Delta t,(\mathtt{td\_tend}+1)\Delta t]$. Applies when `init_vecpot=False`.)";
        item.default_value = "1000";
        item.unit = "";
        read_sync_int(input.td_tend);
        this->add_item(item);
    }
    {
        Input_Item item("td_lcut1");
        item.annotation = "cut1 of interval in length gauge";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Real";
        item.description = R"(Lower fractional-coordinate cutoff for the spatial modulation used in the length gauge. The default pair `td_lcut1=0.0`, `td_lcut2=1.0` gives a linear potential throughout the cell, with a jump at the periodic boundary. Let $c_1=\mathtt{td\_lcut1}$, $c_2=\mathtt{td\_lcut2}$, $D=c_2-c_1$, and $G=c_1+1-c_2$. For $G\gt 0$, the field factor is $\eta(x)=1$ when $c_1\leqslant x\lt c_2$ and $\eta(x)=-D/G$ elsewhere.)";
        item.default_value = "0.0";
        item.unit = "";
        read_sync_double(input.td_lcut1);
        this->add_item(item);
    }
    {
        Input_Item item("td_lcut2");
        item.annotation = "cut2 of interval in length gauge";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Real";
        item.description = R"(Upper fractional-coordinate cutoff for the spatial modulation used in the length gauge. See `td_lcut1` for the field profile.)";
        item.default_value = "1.0";
        item.unit = "";
        read_sync_double(input.td_lcut2);
        this->add_item(item);
    }
    {
        Input_Item item("td_gauss_freq");
        item.annotation = "frequency (freq) of Gauss type electric field";
        item.description = R"(Ordinary frequency $f$ in the Gaussian-pulse formula, with $\omega=2\pi f$. Supply exactly one value for each `td_ttype 0` occurrence, in occurrence order.)";
        sync_doublevec(input.td_gauss_freq, para.input.td_gauss_freq.size(), 0.0);
        add_td_real_item(item, &Input_para::td_gauss_freq, "22.13", "1/fs",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 0");
    }
    {
        Input_Item item("td_gauss_phase");
        item.annotation = "phase of Gauss type electric field";
        item.description = R"(Carrier phase $\varphi$ in the Gaussian-pulse formula. Supply exactly one value for each `td_ttype 0` occurrence, in occurrence order.)";
        sync_doublevec(input.td_gauss_phase, para.input.td_gauss_phase.size(), 0.0);
        add_td_real_item(item, &Input_para::td_gauss_phase, "0.0", "rad",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 0");
    }
    {
        Input_Item item("td_gauss_sigma");
        item.annotation = "sigma of Gauss type electric field";
        item.description = R"(Nonzero standard deviation $\sigma$ of the Gaussian envelope. Supply exactly one value for each `td_ttype 0` occurrence, in occurrence order.)";
        sync_doublevec(input.td_gauss_sigma, para.input.td_gauss_sigma.size(), 0.0);
        add_td_real_item(item, &Input_para::td_gauss_sigma, "30.0", "fs",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 0");
    }
    {
        Input_Item item("td_gauss_t0");
        item.annotation = "step number of time center (t0) of Gauss type electric field";
        item.description = R"(Electronic-step position of the Gaussian center, which defines $t_0=\mathtt{td\_gauss\_t0}\Delta t$. Supply exactly one value for each `td_ttype 0` occurrence, in occurrence order.)";
        sync_doublevec(input.td_gauss_t0, para.input.td_gauss_t0.size(), 0.0);
        add_td_real_item(item, &Input_para::td_gauss_t0, "100", "",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 0");
    }
    {
        Input_Item item("td_trape_freq");
        item.annotation = "frequency of Trapezoid type electric field";
        item.description = R"(Ordinary carrier frequency $f$ in the trapezoid-pulse formula, with $\omega=2\pi f$. Supply exactly one value for each `td_ttype 1` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trape_freq, para.input.td_trape_freq.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trape_freq, "1.60", "1/fs",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 1");
    }
    {
        Input_Item item("td_trape_phase");
        item.annotation = "phase of Trapezoid type electric field";
        item.description = R"(Carrier phase $\varphi$ in the trapezoid-pulse formula. Supply exactly one value for each `td_ttype 1` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trape_phase, para.input.td_trape_phase.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trape_phase, "0.0", "rad",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 1");
    }
    {
        Input_Item item("td_trape_t1");
        item.annotation = "t1 of Trapezoid type electric field";
        item.description = R"(Electronic step defining the end of the linear rise, $t_1=\mathtt{td\_trape\_t1}\Delta t$. The value must be a nonnegative integer; integer-valued real inputs such as `2.0` are accepted. Each field must satisfy $\mathtt{td\_trape\_t1}\leqslant\mathtt{td\_trape\_t2}\leqslant\mathtt{td\_trape\_t3}$. Supply exactly one value for each `td_ttype 1` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trape_t1, para.input.td_trape_t1.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trape_t1, "1875", "",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 1");
    }
    {
        Input_Item item("td_trape_t2");
        item.annotation = "t2 of Trapezoid type electric field";
        item.description = R"(Electronic step defining the end of the plateau, $t_2=\mathtt{td\_trape\_t2}\Delta t$. The value must be a nonnegative integer; integer-valued real inputs such as `2.0` are accepted. Each field must satisfy $\mathtt{td\_trape\_t1}\leqslant\mathtt{td\_trape\_t2}\leqslant\mathtt{td\_trape\_t3}$. Supply exactly one value for each `td_ttype 1` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trape_t2, para.input.td_trape_t2.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trape_t2, "5625", "",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 1");
    }
    {
        Input_Item item("td_trape_t3");
        item.annotation = "t3 of Trapezoid type electric field";
        item.description = R"(Electronic step defining the end of the linear fall, $t_3=\mathtt{td\_trape\_t3}\Delta t$. The value must be a nonnegative integer; integer-valued real inputs such as `2.0` are accepted. Each field must satisfy $\mathtt{td\_trape\_t1}\leqslant\mathtt{td\_trape\_t2}\leqslant\mathtt{td\_trape\_t3}$. Supply exactly one value for each `td_ttype 1` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trape_t3, para.input.td_trape_t3.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trape_t3, "7500", "",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 1");
    }
    {
        Input_Item item("td_trigo_freq1");
        item.annotation = "frequency 1 of Trigonometric type electric field";
        item.description = R"(First ordinary frequency $f_1$ in the trigonometric-pulse formula, with $\omega_1=2\pi f_1$. Supply exactly one value for each `td_ttype 2` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trigo_freq1, para.input.td_trigo_freq1.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trigo_freq1, "1.164656", "1/fs",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 2");
    }
    {
        Input_Item item("td_trigo_freq2");
        item.annotation = "frequency 2 of Trigonometric type electric field";
        item.description = R"(Second ordinary frequency $f_2$ in the trigonometric-pulse formula, with $\omega_2=2\pi f_2$. Supply exactly one value for each `td_ttype 2` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trigo_freq2, para.input.td_trigo_freq2.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trigo_freq2, "0.029116", "1/fs",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 2");
    }
    {
        Input_Item item("td_trigo_phase1");
        item.annotation = "phase 1 of Trigonometric type electric field";
        item.description = R"(Carrier phase $\varphi_1$ in the cosine factor of the trigonometric-pulse formula. Supply exactly one value for each `td_ttype 2` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trigo_phase1, para.input.td_trigo_phase1.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trigo_phase1, "0.0", "rad",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 2");
    }
    {
        Input_Item item("td_trigo_phase2");
        item.annotation = "phase 2 of Trigonometric type electric field";
        item.description = R"(Envelope phase $\varphi_2$ in the sine-squared factor of the trigonometric-pulse formula. Supply exactly one value for each `td_ttype 2` occurrence, in occurrence order.)";
        sync_doublevec(input.td_trigo_phase2, para.input.td_trigo_phase2.size(), 0.0);
        add_td_real_item(item, &Input_para::td_trigo_phase2, "0.0", "rad",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 2");
    }
    {
        Input_Item item("td_heavi_t0");
        item.annotation = "t0 of Heaviside type electric field";
        item.description = R"(Electronic switch step $n_0$ in the Heaviside-pulse definition. The dimensionless waveform is $w=1$ for $n\lt n_0$ and $w=0$ for $n\geqslant n_0$. The active interval is bounded by `td_tstart` and `td_tend`. Supply exactly one value for each `td_ttype 3` occurrence, in occurrence order.)";
        sync_doublevec(input.td_heavi_t0, para.input.td_heavi_t0.size(), 0.0);
        add_td_real_item(item, &Input_para::td_heavi_t0, "100", "",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 3");
    }
    {
        Input_Item item("td_supsine_freq");
        item.annotation = "carrier frequency of the supersine pulse";
        item.description = R"(Nonzero ordinary carrier frequency $f$ of each supersine pulse, with $\omega=2\pi f$. Supply exactly one value for each `td_ttype 4` occurrence, in occurrence order.)";
        sync_doublevec(input.td_supsine_freq, para.input.td_supsine_freq.size(), 0.0);
        add_td_real_item(item, &Input_para::td_supsine_freq, "0.18737028625", "1/fs",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 4");
    }
    {
        Input_Item item("td_supsine_phase");
        item.annotation = "carrier phase at the center of the supersine pulse";
        item.description = R"(Waveform carrier phase $\varphi$ at the center of each supersine envelope. A value of `0` places a cosine carrier maximum at the envelope center. Supply exactly one value for each `td_ttype 4` occurrence, in occurrence order.)";
        sync_doublevec(input.td_supsine_phase, para.input.td_supsine_phase.size(), 0.0);
        add_td_real_item(item, &Input_para::td_supsine_phase, "0.0", "rad",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 4");
    }
    {
        Input_Item item("td_supsine_sigma");
        item.annotation = "shape parameter of the supersine envelope";
        item.description = R"(Dimensionless shape parameter $\sigma$ of each supersine envelope. It must satisfy $0\lt\sigma\lt\pi/2$ so that the waveform approaches zero at the pulse boundaries. Supply exactly one value for each `td_ttype 4` occurrence, in occurrence order.)";
        sync_doublevec(input.td_supsine_sigma, para.input.td_supsine_sigma.size(), 0.0);
        add_td_real_item(item, &Input_para::td_supsine_sigma, "0.75", "",
                         "esolver_type==tddft and init_vecpot==false and td_ttype contains 4");
    }
    {
        Input_Item item("td_supsine_tstart");
        item.annotation = "start boundary step of the supersine pulse";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of String";
        item.description = R"(Integer electronic step at the left, exactly zero boundary of each supersine pulse, defining $t_{\mathrm{s}}=\mathtt{td\_supsine\_tstart}\Delta t$. Supply exactly one integer or `default` token for each `td_ttype 4` occurrence, in occurrence order; each `default` token inherits `td_tstart`. The complete pulse support must lie inside the inclusive global `td_tstart` to `td_tend` interval.)";
        item.default_value = "default";
        item.unit = "";
        item.set_availability("esolver_type==tddft and init_vecpot==false and td_ttype contains 4");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            std::vector<std::string> tokens = item.is_read() ? item.str_values : std::vector<std::string>(1, "default");
            const std::string default_token = "default";
            const std::string start_step = std::to_string(para.input.td_tstart);
            std::replace(tokens.begin(), tokens.end(), default_token, start_step);
            parse_expression(tokens, para.input.td_supsine_tstart);
        };
        item.get_final_value = [](Input_Item& item, const Parameter&) {
            item.final_value << (item.is_read() ? longstring(item.str_values) : "default");
        };
        add_intvec_bcast(input.td_supsine_tstart, para.input.td_supsine_tstart.size(), 0);
        this->add_item(item);
    }
    {
        Input_Item item("td_supsine_tend");
        item.annotation = "end boundary step of the supersine pulse";
        item.category = "Real-Time TDDFT (Common)";
        item.type = "Vector of String";
        item.description = R"(Integer electronic step at the right, exactly zero boundary of each supersine pulse, defining $t_{\mathrm{e}}=\mathtt{td\_supsine\_tend}\Delta t$. Supply exactly one integer or `default` token for each `td_ttype 4` occurrence, in occurrence order; each `default` token inherits `td_tend`. The complete pulse support must lie inside the inclusive global `td_tstart` to `td_tend` interval.)";
        item.default_value = "default";
        item.unit = "";
        item.set_availability("esolver_type==tddft and init_vecpot==false and td_ttype contains 4");
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            std::vector<std::string> tokens = item.is_read() ? item.str_values : std::vector<std::string>(1, "default");
            const std::string default_token = "default";
            const std::string end_step = std::to_string(para.input.td_tend);
            std::replace(tokens.begin(), tokens.end(), default_token, end_step);
            parse_expression(tokens, para.input.td_supsine_tend);
        };
        item.get_final_value = [](Input_Item& item, const Parameter&) {
            item.final_value << (item.is_read() ? longstring(item.str_values) : "default");
        };
        add_intvec_bcast(input.td_supsine_tend, para.input.td_supsine_tend.size(), 0);
        this->add_item(item);
    }
}
} // namespace ModuleIO
